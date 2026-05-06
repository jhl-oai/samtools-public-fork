/*  sam_view.c -- SAM<->BAM<->CRAM conversion.

    Copyright (C) 2009-2025 Genome Research Ltd.
    Portions copyright (C) 2009, 2011, 2012 Broad Institute.

    Author: Heng Li <lh3@sanger.ac.uk>

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notices and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
DEALINGS IN THE SOFTWARE.  */

#include <config.h>

#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <stdio.h>
#include <unistd.h>
#include <sys/stat.h>
#include <math.h>
#include <inttypes.h>
#include <getopt.h>
#include "htslib/sam.h"
#include "htslib/bgzf.h"
#include "htslib/faidx.h"
#include "htslib/khash.h"
#include "htslib/kstring.h"
#include "htslib/hfile.h"
#include "htslib/thread_pool.h"
#include "htslib/hts_expr.h"
#include "sam_internal.h"
#include "samtools.h"
#include "sam_opts.h"
#include "bam.h" // for bam_get_library and bam_remove_B
#include "bedidx.h"
#include "region_plan.h"
#include "sam_utils.h"

KHASH_SET_INIT_STR(str)
typedef khash_t(str) *strhash_t;

typedef struct tag_value_plan {
    int has_numeric_values;
    int64_t *numeric_values;
    size_t n_numeric_values;
} tag_value_plan_t;

// This structure contains the settings for a samview run
typedef struct samview_settings {
    strhash_t rghash;
    strhash_t rnhash;
    strhash_t tvhash;
    int min_mapQ;
    int rghash_discard; // 0 keep, 1 discard
    int rnhash_discard; // 0 keep, 1 discard

    // Described here in the same terms as the usage statement.
    // The code however always negates to "reject if"         keep if:
    int flag_on;     // keep   if (FLAG & N) == N             (all on)
    int flag_off;    // keep   if (FLAG & N) == 0             (all off)
    int flag_anyon;  // keep   if (FLAG & N) != 0             (any on)
    int flag_alloff; // reject if (FLAG & N) == N             (any off)

    int min_qlen;
    int remove_B;
    uint32_t subsam_seed;
    int subsam_seed_auto;  // 1 if seed should be derived from input header
    double subsam_frac;
    char* library;
    strhash_t library_rghash;
    void* bed;
    size_t remove_aux_len;
    char** remove_aux;
    int multi_region;
    int multi_region_filter_bed;
    char* tag;
    tag_value_plan_t tag_value_plan;
    hts_filter_t *filter;
    sam_bam_filter_plan_t filter_plan;
    int remove_flag;
    int add_flag;
    int unmap;
    auxhash_t remove_tag;
    auxhash_t keep_tag;
    int *batch_ranges;
    int batch_ranges_m;

    hts_idx_t *hts_idx;
    sam_hdr_t *header;
    samFile *in, *out, *un_out;
    int64_t count;
    int64_t processed;
    int is_count;
    char *fn_in, *fn_idx_in, *fn_out, *fn_fai, *fn_un_out, *fn_out_idx, *fn_un_out_idx;
    char *fn_counts;
    int fetch_pairs, nreglist;
    hts_reglist_t *reglist;
    int sanitize;
    int count_rf; // CRAM_OPT_REQUIRED_FIELDS for view -c
    int exclude_no_rg;
} samview_settings_t;

// Copied from htslib/sam.c.
// TODO: we need a proper interface to find the length of an aux tag,
// or at the very make exportable versions of these in htslib.
static inline int aux_type2size(uint8_t type)
{
    switch (type) {
    case 'A': case 'c': case 'C':
        return 1;
    case 's': case 'S':
        return 2;
    case 'i': case 'I': case 'f':
        return 4;
    case 'd':
        return 8;
    case 'Z': case 'H': case 'B':
        return type;
    default:
        return 0;
    }
}

// Copied from htslib/sam.c.
static inline uint8_t *skip_aux(uint8_t *s, uint8_t *end)
{
    int size;
    uint32_t n;
    if (s >= end) return end;
    size = aux_type2size(*s); ++s; // skip type
    switch (size) {
    case 'Z':
    case 'H':
        while (s < end && *s) ++s;
        return s < end ? s + 1 : NULL;
    case 'B':
        if (end - s < 5) return NULL;
        size = aux_type2size(*s); ++s;
        n = le_to_u32(s);
        s += 4;
        if (size == 0 ||
            (size_t)n > (size_t)(end - s) / (size_t)size) return NULL;
        return s + (size_t)size * n;
    case 0:
        return NULL;
    default:
        if (end - s < size) return NULL;
        return s + size;
    }
}

// Returns 0 to indicate read should be output 1 otherwise,
// and -1 on error.
static int process_aln(const sam_hdr_t *h, bam1_t *b, samview_settings_t* settings)
{
    if (settings->filter) {
        int r = sam_passes_filter(h, b, settings->filter);
        if (r < 0)  // err
            return -1;
        if (r == 0) // filter-out
            return 1;
    }

    if (settings->remove_B) bam_remove_B(b);
    if (settings->min_qlen > 0) {
        int k, qlen = 0;
        uint32_t *cigar = bam_get_cigar(b);
        for (k = 0; k < b->core.n_cigar; ++k)
            if ((bam_cigar_type(bam_cigar_op(cigar[k]))&1) || bam_cigar_op(cigar[k]) == BAM_CHARD_CLIP)
                qlen += bam_cigar_oplen(cigar[k]);
        if (qlen < settings->min_qlen) return 1;
    }
    if (b->core.qual < settings->min_mapQ || ((b->core.flag & settings->flag_on) != settings->flag_on) || (b->core.flag & settings->flag_off))
        return 1;
    if (settings->flag_alloff && ((b->core.flag & settings->flag_alloff) == settings->flag_alloff))
        return 1;
    if (settings->flag_anyon && ((b->core.flag & settings->flag_anyon) == 0))
        return 1;
    if (settings->bed &&
        (!settings->multi_region || settings->multi_region_filter_bed) &&
        (b->core.tid < 0 || !bed_overlap(settings->bed, sam_hdr_tid2name(h, b->core.tid), b->core.pos, bam_endpos(b))))
        return 1;
    if (settings->subsam_frac > 0.) {
        uint32_t k = __ac_Wang_hash(__ac_X31_hash_string(bam_get_qname(b)) ^ settings->subsam_seed);
        if ((double)(k&0xffffff) / 0x1000000 >= settings->subsam_frac) return 1;
    }
    if (settings->rghash || settings->exclude_no_rg) {
        uint8_t *s = bam_aux_get(b, "RG");
        if (s) {
            if (settings->rghash) {
                khint_t k = kh_get(str, settings->rghash, (char*)(s + 1));
                if ((k == kh_end(settings->rghash)) != settings->rghash_discard)
                    return 1;
            }
        } else if (settings->exclude_no_rg) {
            return 1;
        }
    }
    if (settings->tag) {
        uint8_t *s = bam_aux_get(b, settings->tag);
        if (s) {
            if (settings->tvhash) {
                char t[32], *val;
                if (*s == 'i' || *s == 'I' || *s == 's' || *s == 'S' || *s == 'c' || *s == 'C') {
                    int ret = snprintf(t, 32, "%"PRId64, bam_aux2i(s));
                    if (ret > 0) val = t;
                    else return 1;
                } else if (*s == 'A') {
                    t[0] = *(s+1);
                    t[1] = 0;
                    val = t;
                } else {
                    val = (char *)(s+1);
                }
                khint_t k = kh_get(str, settings->tvhash, val);
                if (k == kh_end(settings->tvhash)) return 1;
            }
        } else {
            return 1;
        }
    }
    if (settings->rnhash) {
        const char* rn = bam_get_qname(b);
        strhash_t h = settings->rnhash;
        if (!rn && !settings->rnhash_discard)
            return 1;
        if ((kh_get(str, h, rn) == kh_end(h)) != settings->rnhash_discard)
            return 1;
    }
    if (settings->library) {
        const char *p = bam_get_library((sam_hdr_t*)h, b);
        if (!p || strcmp(p, settings->library) != 0) return 1;
    }
    return 0;
}

static int adjust_tags(const sam_hdr_t *h, bam1_t *b,
                       samview_settings_t* settings) {
    if (settings->keep_tag) {
        uint8_t *s_from, *s_to, *end = b->data + b->l_data;
        auxhash_t h = settings->keep_tag;

        s_from = s_to = bam_get_aux(b);
        while (s_from < end) {
            int x = (int)s_from[0]<<8 | s_from[1];
            uint8_t *s = skip_aux(s_from+2, end);
            if (s == NULL) {
                print_error("view", "malformed aux data for record \"%s\"",
                            bam_get_qname(b));
                return -1;
            }

            if (kh_get(aux_exists, h, x) != kh_end(h) ) {
                if (s_to != s_from) memmove(s_to, s_from, s - s_from);
                s_to += s - s_from;
            }
            s_from = s;
        }
        b->l_data = s_to - b->data;

    } else if (settings->remove_tag) {
        uint8_t *s_from, *s_to, *end = b->data + b->l_data;
        auxhash_t h = settings->remove_tag;

        s_from = s_to = bam_get_aux(b);
        while (s_from < end) {
            int x = (int)s_from[0]<<8 | s_from[1];
            uint8_t *s = skip_aux(s_from+2, end);
            if (s == NULL) {
                print_error("view", "malformed aux data for record \"%s\"",
                            bam_get_qname(b));
                return -1;
            }

            if (kh_get(aux_exists, h, x) == kh_end(h) ) {
                if (s_to != s_from) memmove(s_to, s_from, s - s_from);
                s_to += s - s_from;
            }
            s_from = s;
        }
        b->l_data = s_to - b->data;
    }

    return 0;
}

static int usage(FILE *fp, int exit_status, int is_long_help);

static int populate_lookup_from_file(const char *subcmd, strhash_t lookup, char *fn)
{
    FILE *fp;
    char buf[1024];
    int ret = 0;
    fp = fopen(fn, "r");
    if (fp == NULL) {
        print_error_errno(subcmd, "failed to open \"%s\" for reading", fn);
        return -1;
    }

    while (ret != -1 && !feof(fp) && fscanf(fp, "%1023s", buf) > 0) {
        char *d = strdup(buf);
        if (d != NULL) {
            kh_put(str, lookup, d, &ret);
            if (ret == 0) free(d); /* Duplicate */
        } else {
            ret = -1;
        }
    }
    if (ferror(fp)) ret = -1;
    if (ret == -1) {
        print_error_errno(subcmd, "failed to read \"%s\"", fn);
    }
    fclose(fp);
    return (ret != -1) ? 0 : -1;
}

static int add_read_group_single(const char *subcmd, samview_settings_t *settings, char *name)
{
    char *d = strdup(name);
    int ret = 0;

    if (d == NULL) goto err;

    if (settings->rghash == NULL) {
        settings->rghash = kh_init(str);
        if (settings->rghash == NULL) goto err;
    } else if (settings->rghash_discard == 1) {
        print_error("view", "cannot mix include and exclude read-group files in the same command line");
        free(d);
        return -1;
    }
    settings->rghash_discard = 0;

    kh_put(str, settings->rghash, d, &ret);
    if (ret == -1) goto err;
    if (ret ==  0) free(d); /* Duplicate */
    return 0;

 err:
    print_error(subcmd, "Couldn't add \"%s\" to read group list: memory exhausted?", name);
    free(d);
    return -1;
}

static int add_read_names_file(const char *subcmd, samview_settings_t *settings, char *fn)
{
    if (settings->rnhash == NULL) {
        settings->rnhash = kh_init(str);
        if (settings->rnhash == NULL) {
            perror(NULL);
            return -1;
        }
    } else if ((settings->rnhash_discard == 0 && *fn == '^') ||
        (settings->rnhash_discard == 1 && *fn != '^')) {
        print_error("view", "cannot mix include and exclude read-name files in the same command line");
        return -1;
    }
    settings->rnhash_discard = (*fn == '^');
    return populate_lookup_from_file(subcmd, settings->rnhash,
                                     fn + (*fn == '^'));
}

static int add_read_groups_file(const char *subcmd, samview_settings_t *settings, char *fn)
{
    if (settings->rghash == NULL) {
        settings->rghash = kh_init(str);
        if (settings->rghash == NULL) {
            perror(NULL);
            return -1;
        }
    } else if ((settings->rghash_discard == 0 && *fn == '^') ||
        (settings->rghash_discard == 1 && *fn != '^')) {
        print_error("view", "cannot mix include and exclude read-group files in the same command line");
        return -1;
    }
    settings->rghash_discard = (*fn == '^');
    return populate_lookup_from_file(subcmd, settings->rghash,
                                     fn + (*fn == '^'));
}

static int add_tag_value_single(const char *subcmd, samview_settings_t *settings, char *name)
{
    char *d = strdup(name);
    int ret = 0;

    if (d == NULL) goto err;

    if (settings->tvhash == NULL) {
        settings->tvhash = kh_init(str);
        if (settings->tvhash == NULL) goto err;
    }

    kh_put(str, settings->tvhash, d, &ret);
    if (ret == -1) goto err;
    if (ret ==  0) free(d); /* Duplicate */
    return 0;

 err:
    print_error(subcmd, "Couldn't add \"%s\" to tag values list: memory exhausted?", name);
    free(d);
    return -1;
}

static int add_tag_values_file(const char *subcmd, samview_settings_t *settings, char *fn)
{
    if (settings->tvhash == NULL) {
        settings->tvhash = kh_init(str);
        if (settings->tvhash == NULL) {
            perror(NULL);
            return -1;
        }
    }
    return populate_lookup_from_file(subcmd, settings->tvhash, fn);
}

static int tag_value_i64_cmp(const void *a, const void *b)
{
    int64_t va = *(const int64_t *)a;
    int64_t vb = *(const int64_t *)b;

    return (va > vb) - (va < vb);
}

static int tag_value_parse_canonical_i64(const char *s, int64_t *value)
{
    char *end = NULL;
    char buf[32];
    long long parsed;
    int n;

    if (!s || !*s)
        return 0;
    errno = 0;
    parsed = strtoll(s, &end, 10);
    if (errno || end == s || *end)
        return 0;
    n = snprintf(buf, sizeof(buf), "%lld", parsed);
    if (n <= 0 || (size_t)n >= sizeof(buf) || strcmp(buf, s) != 0)
        return 0;
    *value = (int64_t)parsed;
    return 1;
}

static int tag_value_plan_build(tag_value_plan_t *plan, strhash_t values)
{
    khint_t k;

    memset(plan, 0, sizeof(*plan));
    if (!values)
        return 0;
    if (kh_size(values) == 0)
        return 0;

    plan->numeric_values = malloc(kh_size(values) * sizeof(*plan->numeric_values));
    if (!plan->numeric_values)
        return -1;

    for (k = 0; k < kh_end(values); k++) {
        int64_t value;

        if (!kh_exist(values, k))
            continue;
        if (tag_value_parse_canonical_i64(kh_key(values, k), &value))
            plan->numeric_values[plan->n_numeric_values++] = value;
    }

    if (plan->n_numeric_values > 0) {
        qsort(plan->numeric_values, plan->n_numeric_values,
              sizeof(*plan->numeric_values), tag_value_i64_cmp);
        plan->has_numeric_values = 1;
    } else {
        free(plan->numeric_values);
        plan->numeric_values = NULL;
    }
    return 0;
}

static void tag_value_plan_destroy(tag_value_plan_t *plan)
{
    if (!plan)
        return;
    free(plan->numeric_values);
    memset(plan, 0, sizeof(*plan));
}

static inline int tag_value_plan_contains_i64(const tag_value_plan_t *plan,
                                              int64_t value)
{
    size_t i;

    if (!plan->has_numeric_values)
        return 0;
    if (plan->n_numeric_values == 1)
        return plan->numeric_values[0] == value;
    if (plan->n_numeric_values <= 8) {
        for (i = 0; i < plan->n_numeric_values; i++)
            if (plan->numeric_values[i] == value)
                return 1;
        return 0;
    }
    return plan->has_numeric_values &&
           bsearch(&value, plan->numeric_values, plan->n_numeric_values,
                   sizeof(*plan->numeric_values), tag_value_i64_cmp) != NULL;
}

static inline int64_t batch_aux_int_value(const uint8_t *s)
{
    switch (*s) {
    case 'c': return le_to_i8(s + 1);
    case 'C': return le_to_u8(s + 1);
    case 's': return le_to_i16(s + 1);
    case 'S': return le_to_u16(s + 1);
    case 'i': return le_to_i32(s + 1);
    case 'I': return le_to_u32(s + 1);
    default:  return 0;
    }
}

static void strhash_destroy_free_keys(strhash_t hash)
{
    khint_t k;

    if (!hash)
        return;
    for (k = 0; k < kh_end(hash); ++k)
        if (kh_exist(hash, k))
            free((char *)kh_key(hash, k));
    kh_destroy(str, hash);
}

static int library_name_matches_legacy(const kstring_t *lib,
                                       const char *library)
{
    size_t len, query_len;

    if (!lib || !lib->s || !library)
        return 0;
    len = lib->l < 1023 ? lib->l : 1023;
    query_len = strlen(library);
    return query_len == len && strncmp(lib->s, library, len) == 0;
}

static inline int check_sam_write1(samFile *fp, const sam_hdr_t *h, const bam1_t *b, const char *fname, int *retp)
{
    int r = sam_write1(fp, h, b);
    if (r >= 0) return r;

    if (fname) print_error_errno("view", "writing to \"%s\" failed", fname);
    else print_error_errno("view", "writing to standard output failed");

    *retp = EXIT_FAILURE;
    return r;
}

static inline void change_flag(bam1_t *b, samview_settings_t *settings)
{
    if (settings->add_flag)
        b->core.flag |= settings->add_flag;

    if (settings->remove_flag)
        b->core.flag &= ~settings->remove_flag;
}

static int cmp_reglist_intervals(const void *aptr, const void *bptr)
{
    hts_pair_pos_t *a = (hts_pair_pos_t*)aptr;
    hts_pair_pos_t *b = (hts_pair_pos_t*)bptr;
    if ( a->beg < b->beg ) return -1;
    if ( a->beg > b->beg ) return 1;
    if ( a->end < b->end ) return -1;
    if ( a->end > b->end ) return 1;
    return 0;
}
static int cmp_reglist_tids(const void *aptr, const void *bptr)
{
    hts_reglist_t *a = (hts_reglist_t*)aptr;
    hts_reglist_t *b = (hts_reglist_t*)bptr;
    if ( b->tid==HTS_IDX_NOCOOR || a->tid < b->tid ) return -1;
    if ( a->tid==HTS_IDX_NOCOOR || a->tid > b->tid ) return 1;
    return 0;
}

static hts_reglist_t *_reglist_dup(sam_hdr_t *hdr, hts_reglist_t *src, int nsrc)
{
    int i,j;
    hts_reglist_t *dst = (hts_reglist_t*)calloc(nsrc,sizeof(hts_reglist_t));
    if ( !dst ) {
        print_error_errno("view", "[%s:%d] could not allocate region list"
                          ,__FILE__ ,__LINE__);
        return NULL;
    }
    for (i=0; i<nsrc; i++)
    {
        // Assume tid is not set correctly, reg is informative but may not point to a long-lived memory
        dst[i].tid = sam_hdr_name2tid(hdr,src[i].reg);
        dst[i].min_beg = src[i].min_beg;
        dst[i].max_end = src[i].max_end;
        dst[i].count = src[i].count;
        dst[i].intervals = (hts_pair_pos_t*)malloc(sizeof(hts_pair_pos_t)*dst[i].count);
        if ( !dst[i].intervals ) {
            print_error_errno("view", "[%s:%d] could not allocate region list",
                              __FILE__, __LINE__);
            goto fail;
        }
        for (j=0; j<dst[i].count; j++)
            dst[i].intervals[j] = src[i].intervals[j];
    }
    qsort(dst,nsrc,sizeof(*dst),cmp_reglist_tids);
    return dst;

 fail:
    for (j = 0; j < i; j++)
        free(dst[j].intervals);
    free(dst);
    return NULL;
}
static inline int _reglist_find_tid(hts_reglist_t *reg, int nreg, int tid) // binary search
{
    int i = -1, imin = 0, imax = nreg - 1;
    while ( imin <= imax )
    {
        i = (imin+imax)/2;
        if ( tid==HTS_IDX_NOCOOR || reg[i].tid < tid ) imin = i + 1;
        else if ( reg[i].tid==HTS_IDX_NOCOOR || reg[i].tid > tid ) imax = i - 1;
        else break;
    }
    if ( i<0 || reg[i].tid < tid ) i++;    // not found, i will be the index of the inserted element
    return i;
}
static int _reglist_push(hts_reglist_t **_reg, int *_nreg, int tid, hts_pos_t beg, hts_pos_t end)
{
    hts_reglist_t *reg = *_reg;
    int nreg = *_nreg;
    int i = _reglist_find_tid(reg,nreg,tid);
    if ( i>=nreg || reg[i].tid!=tid ) {
        nreg++;
        reg = (hts_reglist_t*)realloc(reg,sizeof(hts_reglist_t)*nreg);
        if ( !reg ) {
            print_error_errno("view", "[%s:%d] could not extend region list",
                              __FILE__, __LINE__);
            return -1;
        }
        if ( i+1 < nreg )
            memmove(reg + i + 1, reg + i, sizeof(hts_reglist_t)*(nreg - i - 1));
        reg[i].reg = NULL;
        reg[i].tid = tid;
        reg[i].min_beg = beg;
        reg[i].max_end = end;
        reg[i].intervals = NULL;
        reg[i].count = 0;
    }
    *_reg = reg;
    *_nreg = nreg;
    if ( reg[i].count > 0
         && reg[i].intervals[reg[i].count - 1].beg==beg
         && reg[i].intervals[reg[i].count - 1].end==end ) {
        return 0;
    }
    hts_pair_pos_t *new_intervals = realloc(reg[i].intervals, sizeof(hts_pair_pos_t)*(reg[i].count + 1));
    if (!new_intervals) {
        print_error_errno("view", "[%s:%d] could not extend region list",
                          __FILE__, __LINE__);
        return -1;
    }
    reg[i].intervals = new_intervals;
    reg[i].intervals[reg[i].count].beg = beg;
    reg[i].intervals[reg[i].count].end = end;
    reg[i].count++;
    return 0;
}

static void _reglist_merge(hts_reglist_t *reg, int nreg)
{
    int i,j;
    for (i=0; i<nreg; i++)
    {
        qsort(reg[i].intervals,reg[i].count,sizeof(*reg[i].intervals),cmp_reglist_intervals);
        int k = 1;
        for (j=1; j<reg[i].count; j++)
        {
            if ( reg[i].intervals[k-1].end < reg[i].intervals[j].beg )
            {
                if ( k < j ) reg[i].intervals[k] = reg[i].intervals[j];
                k++;
                continue;
            }
            if ( reg[i].intervals[k-1].end < reg[i].intervals[j].end ) reg[i].intervals[k-1].end = reg[i].intervals[j].end;
        }
        reg[i].count = k;
        reg[i].max_end = reg[i].intervals[k-1].end;
    }
}
hts_itr_multi_t *multi_region_init(samview_settings_t *conf, char **regs, int nregs)
{
    hts_itr_multi_t *iter = NULL;
    int filter_state = ALL;
    if ( nregs ) {
        int filter_op = 0;
        void *bed = bed_hash_regions(conf->bed, regs, 0, nregs, &filter_op); // insert(1) or filter out(0) the regions from the command line in the same hash table as the bed file
        if (!bed) {
            print_error_errno("view", "Couldn't %s region list",
                              filter_op ? "build" : "filter");
            return NULL;
        }
        conf->bed = bed;
        if ( !filter_op )
            filter_state = FILTERED;
    }
    else if (!conf->multi_region_filter_bed)
        bed_unify(conf->bed);

    // This check is probably redundant, but left just in case
    if ( !conf->bed) { // index is unavailable or no regions have been specified
        print_error("view", "No regions or BED file have been provided. Aborting.");
        return NULL;
    }

    int regcount = 0;
    hts_reglist_t *reglist = NULL;
    samtools_region_plan_t region_plan;
    unsigned region_flags = 0;

    if (conf->multi_region_filter_bed && !nregs)
        region_flags = REGION_PLAN_MERGE_QUERY | REGION_PLAN_EXACT_BED_FILTER;
    samtools_region_plan_init(&region_plan, conf->bed, filter_state,
                              region_flags);
    if (samtools_region_plan_build_reglist(&region_plan, &reglist,
                                           &regcount) < 0) {
        print_error("view", "Region list is empty or could not be created. Aborting.");
        return NULL;
    }

    if ( conf->fetch_pairs ) {
        conf->reglist  = _reglist_dup(conf->header,reglist,regcount);
        if (!conf->reglist)
            return NULL;
        conf->nreglist = regcount;
    }

    iter = sam_itr_regions(conf->hts_idx, conf->header, reglist, regcount);
    if ( !iter ) {
        print_error("view", "Iterator could not be created. Aborting.");
        return NULL;
    }
    return iter;
}

static int view_bed_region_overlap(void *data, sam_hdr_t *header, int tid,
                                   hts_pos_t beg, hts_pos_t end)
{
    const char *ref;

    if (!data || !header || tid < 0)
        return 0;
    ref = sam_hdr_tid2name(header, tid);
    return ref ? bed_overlap(data, ref, beg, end) : 0;
}

KHASH_SET_INIT_STR(names)

static int batch_raw_write_eligible(const samview_settings_t *conf);
static int batch_raw_run_write_eligible(const samview_settings_t *conf);
static int batch_sam_run_write_eligible(const samview_settings_t *conf);
static int batch_sam_all_pass_eligible(const samview_settings_t *conf);
static int batch_raw_aux_filter_eligible(const samview_settings_t *conf);
static int batch_materialize_record(const bam_batch_record_t *rec, bam1_t *b);
static int batch_raw_output_eligible(const samFile *fp);
static int batch_raw_record_declined_requires_materialize(
        bam_batch_record_t *rec, const char *fname, int *retp);
static int batch_raw_batch_declined_requires_materialize(
        bam_batch_t *batch, const char *fname, int *retp);
static int batch_process_aln(bam_batch_record_t *rec,
                             const samview_settings_t *conf,
                             bam1_t *scratch, int *materialized);
static inline int check_sam_batch_write1(samFile *fp, const sam_hdr_t *h,
                                         bam_batch_record_t *rec,
                                         const char *fname, int *retp);
static inline int check_sam_batch_write1_aux_filtered(
        samFile *fp, const sam_hdr_t *h, bam_batch_record_t *rec,
        samview_settings_t *settings, const char *fname, int *retp);
static inline int check_sam_batch_write_sam_ranges(
        samFile *fp, const sam_hdr_t *h, const bam_batch_t *batch,
        const int *ranges, int n_ranges, const char *fname, int *retp);
static inline int check_sam_batch_write_sam_ranges_steal(
        samFile *fp, const sam_hdr_t *h, bam_batch_t *batch,
        const int *ranges, int n_ranges, const char *fname, int *retp);

static int fetch_pairs_store_mate_name(kh_names_t *mate_names,
                                       const char *qname, int nmates)
{
    khint_t k = kh_get(names, mate_names, qname);

    if (k == kh_end(mate_names)) {
        int ret = 0;
        char *name_copy = strdup(qname);
        if (!name_copy) {
            print_error_errno("view", "[%s:%d] could not store sample name, %d elements",
                              __FILE__, __LINE__, nmates);
            return -1;
        }
        kh_put(names, mate_names, name_copy, &ret);
        if (ret < 0) {
            print_error_errno("view", "[%s:%d] could not store sample name, %d elements",
                              __FILE__, __LINE__, nmates);
            free(name_copy);
            return -1;
        }
    }
    return 0;
}

static int fetch_pairs_collect_one_mate(samview_settings_t *conf,
                                        kh_names_t *mate_names, bam1_t *rec,
                                        int *nunmap, int *nmates)
{
    if ((rec->core.flag & BAM_FPAIRED) == 0)
        return 0;
    if (rec->core.mtid >= 0 &&
        bed_overlap(conf->bed, sam_hdr_tid2name(conf->header, rec->core.mtid),
                    rec->core.mpos, rec->core.mpos))
        return 0;
    int p = process_aln(conf->header, rec, conf);
    if (p < 0)
        return -1;
    if (p == 1)
        return 0;

    (*nmates)++;

    if (fetch_pairs_store_mate_name(mate_names, bam_get_qname(rec),
                                    *nmates) < 0)
        return -1;

    if (rec->core.mtid < 0) {
        *nunmap = 1;
    } else if (_reglist_push(&conf->reglist, &conf->nreglist,
                             rec->core.mtid, rec->core.mpos,
                             rec->core.mpos + 1) != 0) {
        return -1;
    }
    return 0;
}

static int fetch_pairs_collect_one_mate_batch(samview_settings_t *conf,
                                              kh_names_t *mate_names,
                                              bam_batch_record_t *rec,
                                              bam1_t *scratch,
                                              int *nunmap, int *nmates)
{
    sam_bam_record_view_t view;
    const char *qname;
    int materialized = 0;
    int p;

    if ((rec->core.flag & BAM_FPAIRED) == 0)
        return 0;
    if (rec->core.mtid >= 0 &&
        bed_overlap(conf->bed, sam_hdr_tid2name(conf->header, rec->core.mtid),
                    rec->core.mpos, rec->core.mpos))
        return 0;

    p = batch_process_aln(rec, conf, scratch, &materialized);
    if (p < 0)
        return -1;
    if (p == 1)
        return 0;

    (*nmates)++;
    if (materialized) {
        qname = bam_get_qname(scratch);
    } else {
        sam_bam_record_view_from_batch(&view, rec);
        qname = (const char *)sam_bam_record_view_qname(&view);
    }
    if (fetch_pairs_store_mate_name(mate_names, qname, *nmates) < 0)
        return -1;

    if (rec->core.mtid < 0) {
        *nunmap = 1;
    } else if (_reglist_push(&conf->reglist, &conf->nreglist,
                             rec->core.mtid, rec->core.mpos,
                             rec->core.mpos + 1) != 0) {
        return -1;
    }
    return 0;
}

static int fetch_pairs_emit_one(samview_settings_t *conf, kh_names_t *mate_names,
                                bam1_t *rec, int *write_error)
{
    khint_t k;
    int drop = 1, p = 0;

    if (rec->core.tid >= 0 &&
        bed_overlap(conf->bed, sam_hdr_tid2name(conf->header, rec->core.tid),
                    rec->core.pos, bam_endpos(rec)))
        drop = 0;
    if (drop) {
        k = kh_get(names, mate_names, bam_get_qname(rec));
        if (k != kh_end(mate_names))
            drop = 0;
    }
    if (drop)
        return 0;

    conf->processed++;
    if ((p = process_aln(conf->header, rec, conf)) == 0) {
        change_flag(rec, conf);
        if (adjust_tags(conf->header, rec, conf) != 0)
            return -1;
        if (check_sam_write1(conf->out, conf->header, rec, conf->fn_out,
                             write_error) < 0)
            return -1;
        conf->count++;
    } else if (p > 0 && conf->unmap) {
        rec->core.flag |= BAM_FUNMAP;
        rec->core.qual = 0;
        rec->core.isize = 0;

        if (rec->core.n_cigar) {
            memmove(bam_get_cigar(rec), bam_get_seq(rec),
                    rec->data + rec->l_data - bam_get_seq(rec));
            rec->l_data -= 4 * rec->core.n_cigar;
            rec->core.n_cigar = 0;
        }

        if (check_sam_write1(conf->out, conf->header, rec, conf->fn_out,
                             write_error) < 0)
            return -1;
    } else if (p > 0 && conf->un_out) {
        if (check_sam_write1(conf->un_out, conf->header, rec, conf->fn_un_out,
                             write_error) < 0)
            return -1;
    }
    return p < 0 ? -1 : 0;
}

static int fetch_pairs_write_batch_selected(samview_settings_t *conf,
                                            bam_batch_record_t *rec,
                                            bam1_t *scratch,
                                            int materialized,
                                            int *write_error)
{
    if (!materialized && !conf->add_flag && !conf->remove_flag &&
        batch_raw_run_write_eligible(conf)) {
        int r = check_sam_batch_write1(conf->out, conf->header, rec,
                                       conf->fn_out, write_error);
        if (r >= 0)
            return 0;
        if (r != -2)
            return -1;
        if (batch_raw_record_declined_requires_materialize(
                rec, conf->fn_out, write_error) < 0)
            return -1;
    }
    if (!materialized && batch_raw_aux_filter_eligible(conf)) {
        int r = check_sam_batch_write1_aux_filtered(conf->out, conf->header,
                                                    rec, conf, conf->fn_out,
                                                    write_error);
        if (r >= 0)
            return 0;
        if (r != -2)
            return -1;
        if (batch_raw_record_declined_requires_materialize(
                rec, conf->fn_out, write_error) < 0)
            return -1;
    }
    if (!materialized && batch_materialize_record(rec, scratch) < 0)
        return -1;
    change_flag(scratch, conf);
    if (adjust_tags(conf->header, scratch, conf) != 0)
        return -1;
    if (check_sam_write1(conf->out, conf->header, scratch, conf->fn_out,
                         write_error) < 0)
        return -1;
    return 0;
}

static int fetch_pairs_write_batch_rejected(samview_settings_t *conf,
                                            bam_batch_record_t *rec,
                                            bam1_t *scratch,
                                            int materialized,
                                            int *write_error)
{
    if (conf->unmap) {
        if (!materialized && batch_materialize_record(rec, scratch) < 0)
            return -1;
        scratch->core.flag |= BAM_FUNMAP;
        scratch->core.qual = 0;
        scratch->core.isize = 0;

        if (scratch->core.n_cigar) {
            memmove(bam_get_cigar(scratch), bam_get_seq(scratch),
                    scratch->data + scratch->l_data - bam_get_seq(scratch));
            scratch->l_data -= 4 * scratch->core.n_cigar;
            scratch->core.n_cigar = 0;
        }

        if (check_sam_write1(conf->out, conf->header, scratch,
                             conf->fn_out, write_error) < 0)
            return -1;
    } else if (conf->un_out) {
        if (!materialized && batch_raw_output_eligible(conf->un_out)) {
            int r = check_sam_batch_write1(conf->un_out, conf->header,
                                           rec, conf->fn_un_out,
                                           write_error);
            if (r >= 0)
                return 0;
            if (r != -2)
                return -1;
            if (batch_raw_record_declined_requires_materialize(
                    rec, conf->fn_un_out, write_error) < 0)
                return -1;
        }
        if (!materialized && batch_materialize_record(rec, scratch) < 0)
            return -1;
        if (check_sam_write1(conf->un_out, conf->header, scratch,
                             conf->fn_un_out, write_error) < 0)
            return -1;
    }
    return 0;
}

static int fetch_pairs_emit_one_batch(samview_settings_t *conf,
                                      kh_names_t *mate_names,
                                      bam_batch_record_t *rec,
                                      bam1_t *scratch, int *write_error)
{
    sam_bam_record_view_t view;
    const char *qname;
    khint_t k;
    hts_pos_t endpos;
    int drop = 1, p = 0, materialized = 0;

    if (sam_bam_batch_record_validate_decode(rec, scratch,
                                             &materialized) < 0)
        return -1;

    if (rec->core.tid >= 0) {
        if (sam_bam_batch_record_endpos(rec, scratch, &endpos) < 0)
            return -1;
        if (bed_overlap(conf->bed, sam_hdr_tid2name(conf->header, rec->core.tid),
                        rec->core.pos, endpos))
            drop = 0;
    }
    if (drop) {
        if (materialized) {
            qname = bam_get_qname(scratch);
        } else {
            sam_bam_record_view_from_batch(&view, rec);
            qname = (const char *)sam_bam_record_view_qname(&view);
        }
        k = kh_get(names, mate_names, qname);
        if (k != kh_end(mate_names))
            drop = 0;
    }
    if (drop)
        return 0;

    conf->processed++;
    p = batch_process_aln(rec, conf, scratch, &materialized);
    if (p < 0)
        return -1;
    if (p == 0) {
        if (fetch_pairs_write_batch_selected(conf, rec, scratch,
                                             materialized, write_error) < 0)
            return -1;
        conf->count++;
    } else if (fetch_pairs_write_batch_rejected(conf, rec, scratch,
                                                materialized, write_error) < 0) {
        return -1;
    }
    return 0;
}

static void print_fetch_pairs_read_error(const samview_settings_t *conf, int r)
{
    if (r == -2 && conf->in && conf->in->format.format == bam) {
        print_error("view", "BAM batch iterator failed for file \"%s\"",
                    conf->fn_in);
    } else {
        print_error_errno("view", "error reading file \"%s\"", conf->fn_in);
    }
}

static int fetch_pairs_collect_mates(samview_settings_t *conf, hts_itr_multi_t *iter)
{
    khint_t k;
    int nunmap = 0, r = 0, nmates = 0, write_error = 0, retval = EXIT_FAILURE;
    kh_names_t *mate_names = kh_init(names);
    bam1_t *rec = NULL;

    if (!mate_names) {
        print_error_errno("view", "could not allocate mate names table");
        goto out;
    }
    if (conf->in && conf->in->format.format == bam) {
        bam_batch_t batch = {0};
        bam1_t *scratch = bam_init1();
        int i;

        if (!scratch) {
            print_error_errno("view", "could not allocate bam record");
            goto out;
        }
        while ((r = sam_bam_itr_next_batch(conf->in, iter, conf->header,
                                           &batch)) >= 0) {
            for (i = 0; i < batch.n_records; i++) {
                if (fetch_pairs_collect_one_mate_batch(conf, mate_names,
                                                       &batch.records[i],
                                                       scratch, &nunmap,
                                                       &nmates) < 0) {
                    sam_bam_batch_destroy(&batch);
                    bam_destroy1(scratch);
                    goto out;
                }
            }
            sam_bam_batch_destroy(&batch);
        }
        sam_bam_batch_destroy(&batch);
        bam_destroy1(scratch);
    } else {
        rec = bam_init1();
        if (!rec) {
            print_error_errno("view", "could not allocate bam record");
            goto out;
        }
        while ((r = sam_itr_multi_next(conf->in, iter, rec)) >= 0) {
            if (fetch_pairs_collect_one_mate(conf, mate_names, rec, &nunmap,
                                             &nmates) < 0)
                goto out;
        }
    }

    if (r < -1) {
        print_fetch_pairs_read_error(conf, r);
        goto out;
    }

    _reglist_merge(conf->reglist, conf->nreglist);
    if ( nunmap ) {
        if (_reglist_push(&conf->reglist,&conf->nreglist,HTS_IDX_NOCOOR,0,HTS_POS_MAX) != 0)
            goto out;
    }
    hts_itr_multi_destroy(iter);
    iter = sam_itr_regions(conf->hts_idx, conf->header, conf->reglist, conf->nreglist);
    if ( !iter ) {
        print_error_errno("view", "[%s:%d] iterator could not be created",__FILE__,__LINE__);
        goto out;
    }
    if (conf->in && conf->in->format.format == bam) {
        bam_batch_t batch = {0};
        bam1_t *scratch = bam_init1();
        int i;

        if (!scratch) {
            print_error_errno("view", "could not allocate bam record");
            goto out;
        }
        while ((r = sam_bam_itr_next_batch(conf->in, iter, conf->header,
                                           &batch)) >= 0) {
            for (i = 0; i < batch.n_records; i++) {
                if (fetch_pairs_emit_one_batch(conf, mate_names,
                                               &batch.records[i], scratch,
                                               &write_error) < 0) {
                    sam_bam_batch_destroy(&batch);
                    bam_destroy1(scratch);
                    goto out;
                }
            }
            sam_bam_batch_destroy(&batch);
        }
        sam_bam_batch_destroy(&batch);
        bam_destroy1(scratch);
    } else {
        while ((r = sam_itr_multi_next(conf->in, iter, rec)) >= 0) {
            if (fetch_pairs_emit_one(conf, mate_names, rec, &write_error) < 0)
                goto out;
        }
    }

    if (r < -1) {
        print_fetch_pairs_read_error(conf, r);
        goto out;
    }

    retval = EXIT_SUCCESS;

 out:
    hts_itr_multi_destroy(iter);
    hts_idx_destroy(conf->hts_idx); // destroy the BAM index
    conf->hts_idx = NULL;
    if (mate_names) {
        // free khash keys
        for (k = 0; k < kh_end(mate_names); ++k)
            if ( kh_exist(mate_names,k) ) free((char*)kh_key(mate_names, k));
        kh_destroy(names,mate_names);
    }
    bam_destroy1(rec);
    return retval;
}

// Common code for processing and writing a record
static inline int process_one_record(samview_settings_t *conf, bam1_t *b,
                                     int *write_error) {
    conf->processed++;
    if (conf->sanitize)
        if (bam_sanitize(conf->header, b, conf->sanitize) < 0)
            return -1;

    int p;
    if ((p = process_aln(conf->header, b, conf)) < 0) {
        // error
        return -1;
    } else if (p == 0) {
        // emit read
        if (!conf->is_count) {
            change_flag(b, conf);
            if (adjust_tags(conf->header, b, conf) != 0)
                return -1;
            if (check_sam_write1(conf->out, conf->header,
                                 b, conf->fn_out, write_error) < 0) {
                return -1;
            }
        }
        conf->count++;
    } else if (conf->unmap) {
        b->core.flag |= BAM_FUNMAP;
        b->core.qual = 0;
        b->core.isize = 0;

        // remove CIGAR
        if (b->core.n_cigar) {
            memmove(bam_get_cigar(b), bam_get_seq(b),
                    b->data + b->l_data - bam_get_seq(b));
            b->l_data -= 4*b->core.n_cigar;
            b->core.n_cigar = 0;
        }

        if (check_sam_write1(conf->out, conf->header,
                             b, conf->fn_out, write_error) < 0) {
            return -1;
        }
    } else {
        if (conf->un_out) {
            if (check_sam_write1(conf->un_out, conf->header,
                                 b, conf->fn_un_out, write_error) < 0) {
                return -1;
            }
        }
    }
    return 0;
}

static hts_pos_t batch_record_endpos(const bam_batch_record_t *rec,
                                     bam1_t *scratch)
{
    hts_pos_t endpos;

    return sam_bam_batch_record_endpos(rec, scratch, &endpos) < 0
           ? -1 : endpos;
}

static int batch_materialize_record(const bam_batch_record_t *rec, bam1_t *b)
{
    if (sam_bam_batch_record_to_bam1(rec, b) < 0) {
        errno = EINVAL;
        return -1;
    }
    return 0;
}

static int batch_raw_output_eligible(const samFile *fp)
{
    return fp && fp->format.format == bam;
}

static int batch_raw_write_declined_error(const char *fname, int *retp)
{
    if (errno) {
        if (fname)
            print_error_errno("view", "BAM batch raw writer failed for \"%s\"",
                              fname);
        else
            print_error_errno("view",
                              "BAM batch raw writer failed for standard output");
    } else {
        if (fname)
            print_error("view", "BAM batch raw writer declined \"%s\"", fname);
        else
            print_error("view",
                        "BAM batch raw writer declined standard output");
    }
    *retp = EXIT_FAILURE;
    return -1;
}

static int batch_raw_record_declined_requires_materialize(
        bam_batch_record_t *rec, const char *fname, int *retp)
{
    int status = sam_bam_batch_record_raw_write_status(rec);

    if (status > 0)
        return 1;
    if (status < 0) {
        if (fname)
            print_error_errno("view",
                              "invalid BAM batch record while writing to \"%s\"",
                              fname);
        else
            print_error_errno("view",
                              "invalid BAM batch record while writing to standard output");
        *retp = EXIT_FAILURE;
        return -1;
    }
    return batch_raw_write_declined_error(fname, retp);
}

static int batch_raw_batch_declined_requires_materialize(
        bam_batch_t *batch, const char *fname, int *retp)
{
    int i, materialize = 0;

    if (!batch || batch->n_records < 0 ||
        (batch->n_records > 0 && !batch->records)) {
        errno = EINVAL;
        return batch_raw_write_declined_error(fname, retp);
    }
    for (i = 0; i < batch->n_records; i++) {
        int status = sam_bam_batch_record_raw_write_status(&batch->records[i]);

        if (status > 0) {
            materialize = 1;
        } else if (status < 0) {
            if (fname)
                print_error_errno("view",
                                  "invalid BAM batch record while writing to \"%s\"",
                                  fname);
            else
                print_error_errno("view",
                                  "invalid BAM batch record while writing to standard output");
            *retp = EXIT_FAILURE;
            return -1;
        }
    }
    return materialize ? 1 : batch_raw_write_declined_error(fname, retp);
}

static int batch_raw_base_eligible(const samview_settings_t *conf)
{
    return !conf->is_count && conf->out && conf->out->format.format == bam &&
           !conf->sanitize && !conf->remove_B && !conf->unmap;
}

static int batch_raw_write_eligible(const samview_settings_t *conf)
{
    return batch_raw_base_eligible(conf) &&
           !conf->remove_tag && !conf->keep_tag &&
           !(conf->out->idx && (conf->add_flag || conf->remove_flag));
}

static int batch_raw_run_write_eligible(const samview_settings_t *conf)
{
    BGZF *bgzf;

    if (!batch_raw_write_eligible(conf))
        return 0;
    if (!conf->out->is_bgzf || !conf->out->fp.bgzf)
        return 0;
    bgzf = conf->out->fp.bgzf;
    if (bgzf->compress_level != 0 && !conf->add_flag &&
        !conf->remove_flag && !conf->min_mapQ && !conf->min_qlen &&
        !conf->bed && !conf->library && !conf->tag && !conf->rghash &&
        !conf->rnhash && conf->subsam_frac <= 0. &&
        !sam_bam_filter_plan_is_usable(&conf->filter_plan)) {
        // Dense high-pass compressed flag filters benchmark faster through
        // ordinary bam1_t writes than through many raw range writes.
        return 0;
    }
    return 1;
}

static int batch_sam_run_write_eligible(const samview_settings_t *conf)
{
    return !conf->is_count && conf->out &&
           (conf->out->format.format == sam ||
            conf->out->format.format == text_format) &&
           !conf->out->idx &&
           !conf->sanitize && !conf->remove_B &&
           !conf->unmap && !conf->un_out &&
           !conf->add_flag && !conf->remove_flag &&
           !conf->remove_tag && !conf->keep_tag;
}

static int batch_sam_all_pass_eligible(const samview_settings_t *conf)
{
    return batch_sam_run_write_eligible(conf) && !conf->multi_region &&
           !conf->filter && !conf->library && !conf->bed &&
           conf->min_qlen <= 0 && conf->min_mapQ <= 0 &&
           conf->flag_on == 0 && conf->flag_off == 0 &&
           conf->flag_alloff == 0 && conf->flag_anyon == 0 &&
           conf->subsam_frac <= 0. && !conf->rghash &&
           !conf->exclude_no_rg && !conf->tag && !conf->rnhash;
}

static int batch_raw_aux_filter_eligible(const samview_settings_t *conf)
{
    return batch_raw_base_eligible(conf) &&
           !conf->out->idx &&
           !conf->add_flag && !conf->remove_flag &&
           (conf->remove_tag || conf->keep_tag);
}

static int batch_raw_all_pass_eligible(const samview_settings_t *conf)
{
    return batch_raw_write_eligible(conf) && !conf->multi_region &&
           !conf->add_flag && !conf->remove_flag &&
           !conf->filter && !conf->library && !conf->bed &&
           conf->min_qlen <= 0 && conf->min_mapQ <= 0 &&
           conf->flag_on == 0 && conf->flag_off == 0 &&
           conf->flag_alloff == 0 && conf->flag_anyon == 0 &&
           conf->subsam_frac <= 0. && !conf->rghash &&
           !conf->exclude_no_rg && !conf->tag && !conf->rnhash;
}

static int raw_block_copy_eligible(const samview_settings_t *conf,
                                   const sam_global_args *ga,
                                   int argc, int optind, int has_index_file)
{
    BGZF *out_bgzf;
    struct stat st;

    if (!batch_raw_all_pass_eligible(conf) || !conf->in || !conf->out)
        return 0;
    if (conf->in->format.format != bam || conf->out->format.format != bam)
        return 0;
    if (has_index_file || conf->fetch_pairs || conf->fn_counts ||
        (ga && ga->write_index))
        return 0;
    if (!(optind == argc || optind + 1 == argc))
        return 0;
    if (!conf->fn_in || strcmp(conf->fn_in, "-") == 0 ||
        stat(conf->fn_in, &st) != 0 || !S_ISREG(st.st_mode))
        return 0;
    if (!conf->out->is_bgzf || !conf->out->fp.bgzf)
        return 0;

    out_bgzf = conf->out->fp.bgzf;
    return out_bgzf->is_compressed && !out_bgzf->is_gzip &&
           out_bgzf->compress_level == -1 && !out_bgzf->mt;
}

static int validate_then_raw_block_copy(samview_settings_t *conf,
                                        int64_t start_voff)
{
    bam_batch_t first_batch = {0};
    uint64_t first_record_voff;
    int64_t processed0 = conf->processed, count0 = conf->count;
    int n_records;
    int r;

    if (!conf->in || !conf->in->is_bgzf || !conf->in->fp.bgzf) {
        errno = EINVAL;
        return -1;
    }
    if (start_voff < 0)
        return -1;

    errno = 0;
    while ((r = sam_bam_read_batch_count(conf->in, conf->header,
                                         &n_records)) >= 0) {
        conf->processed += n_records;
        conf->count += n_records;
    }
    if (r != -1)
        return -1;

    if (sam_bam_batch_seek(conf->in, (uint64_t)start_voff) < 0)
        return -1;
    r = sam_bam_read_batch_voff(conf->in, conf->header, &first_batch);
    if (r == -1)
        return 0;
    if (r < 0 || first_batch.n_records <= 0 || !first_batch.records) {
        sam_bam_batch_destroy(&first_batch);
        return -1;
    }
    first_record_voff = first_batch.records[0].voff_beg;
    sam_bam_batch_destroy(&first_batch);
    if (first_record_voff == 0) {
        conf->processed = processed0;
        conf->count = count0;
        if (sam_bam_batch_seek(conf->in, (uint64_t)start_voff) < 0)
            return -1;
        return -2;
    }

    if (sam_bam_batch_seek(conf->in, first_record_voff) < 0)
        return -1;
    return sam_bam_raw_copy_blocks(conf->in, conf->out);
}

static inline int check_sam_batch_write1(
        samFile *fp, const sam_hdr_t *h, bam_batch_record_t *rec,
        const char *fname, int *retp)
{
    int r;

    errno = 0;
    r = sam_bam_batch_record_write1(fp, h, rec);
    if (r >= 0)
        return r;
    if (r == -2)
        return r;

    if (fname) print_error_errno("view", "writing to \"%s\" failed", fname);
    else print_error_errno("view", "writing to standard output failed");

    *retp = EXIT_FAILURE;
    return r;
}

static inline int check_sam_batch_write_sam_ranges(
        samFile *fp, const sam_hdr_t *h, const bam_batch_t *batch,
        const int *ranges, int n_ranges, const char *fname, int *retp)
{
    int r;

    errno = 0;
    r = sam_bam_batch_write_sam_ranges(fp, h, batch, ranges, n_ranges);
    if (r >= 0)
        return r;
    if (r == -2)
        return r;

    if (fname) print_error_errno("view", "writing to \"%s\" failed", fname);
    else print_error_errno("view", "writing to standard output failed");

    *retp = EXIT_FAILURE;
    return r;
}

static inline int check_sam_batch_write_sam_ranges_steal(
        samFile *fp, const sam_hdr_t *h, bam_batch_t *batch,
        const int *ranges, int n_ranges, const char *fname, int *retp)
{
    int r;

    errno = 0;
    r = sam_bam_batch_write_sam_ranges_steal(fp, h, batch, ranges, n_ranges);
    if (r >= 0)
        return r;
    if (r == -2)
        return r;

    if (fname) print_error_errno("view", "writing to \"%s\" failed", fname);
    else print_error_errno("view", "writing to standard output failed");

    *retp = EXIT_FAILURE;
    return r;
}

static int batch_aux_filter(const char tag[2], const uint8_t *value, void *data)
{
    const samview_settings_t *settings = (const samview_settings_t *)data;
    int x = (int)(unsigned char)tag[0] << 8 | (unsigned char)tag[1];

    (void)value;
    if (settings->keep_tag)
        return kh_get(aux_exists, settings->keep_tag, x)
               != kh_end(settings->keep_tag);
    if (settings->remove_tag)
        return kh_get(aux_exists, settings->remove_tag, x)
               == kh_end(settings->remove_tag);
    return 1;
}

static int build_library_rg_hash(samview_settings_t *settings)
{
    kstring_t lib = KS_INITIALIZE;
    strhash_t seen = NULL;
    int nrg, i;

    if (!settings->library)
        return 0;
    settings->library_rghash = kh_init(str);
    if (!settings->library_rghash)
        return -1;
    seen = kh_init(str);
    if (!seen)
        goto fail;

    nrg = sam_hdr_count_lines(settings->header, "RG");
    if (nrg < 0)
        goto fail;
    for (i = 0; i < nrg; i++) {
        const char *rg_id;
        char *owned_id, *seen_id;
        khint_t k;
        int ret, res;

        rg_id = sam_hdr_line_name(settings->header, "RG", i);
        if (!rg_id)
            continue;
        seen_id = strdup(rg_id);
        if (!seen_id)
            goto fail;
        k = kh_put(str, seen, seen_id, &ret);
        if (ret < 0) {
            free(seen_id);
            goto fail;
        }
        if (ret == 0) {
            free(seen_id);
            continue;
        }

        ks_clear(&lib);
        res = sam_hdr_find_tag_id(settings->header, "RG", "ID", rg_id,
                                  "LB", &lib);
        if (res < 0 || !library_name_matches_legacy(&lib, settings->library))
            continue;

        owned_id = strdup(rg_id);
        if (!owned_id)
            goto fail;
        k = kh_put(str, settings->library_rghash, owned_id, &ret);
        if (ret < 0) {
            free(owned_id);
            goto fail;
        }
        if (ret == 0)
            free(owned_id);
        (void)k;
    }

    free(lib.s);
    strhash_destroy_free_keys(seen);
    return 0;

fail:
    free(lib.s);
    strhash_destroy_free_keys(seen);
    strhash_destroy_free_keys(settings->library_rghash);
    settings->library_rghash = NULL;
    return -1;
}

static int batch_library_filter(const samview_settings_t *conf,
                                const sam_bam_record_view_t *view,
                                const char *library)
{
    const uint8_t *rg = sam_bam_record_view_aux_get(view, "RG");
    kstring_t lib = KS_INITIALIZE;
    int accept = 0;

    if (!rg)
        return 0;
    if (*rg != 'Z' && *rg != 'H')
        return 0;
    if (conf->library_rghash)
        return kh_get(str, conf->library_rghash, (const char *)rg + 1)
               != kh_end(conf->library_rghash);
    if (sam_hdr_find_tag_id(conf->header, "RG", "ID",
                            (const char *)rg + 1, "LB", &lib) >= 0)
        accept = library_name_matches_legacy(&lib, library);
    free(lib.s);
    return accept;
}

static int batch_tag_value_filter(const samview_settings_t *conf,
                                  const sam_bam_record_view_t *view)
{
    const uint8_t *s;
    int aux_status = 0;

    if (!conf->tag)
        return 1;
    s = sam_bam_record_view_aux_get_status(view, conf->tag, &aux_status);
    if (!s) {
        if (aux_status == EINVAL)
            return -2;
        return 0;
    }
    if (!conf->tvhash)
        return 1;

    switch (*s) {
    case 'i': case 'I': case 's': case 'S': case 'c': case 'C':
        return tag_value_plan_contains_i64(&conf->tag_value_plan,
                                           batch_aux_int_value(s));
    case 'A': {
        char t[2];

        t[0] = (char)*(s + 1);
        t[1] = '\0';
        return kh_get(str, conf->tvhash, t) != kh_end(conf->tvhash);
    }
    case 'Z':
    case 'H':
        return kh_get(str, conf->tvhash, (const char *)s + 1)
               != kh_end(conf->tvhash);
    default:
        return -2;
    }
}

static inline int check_sam_batch_write1_aux_filtered(
        samFile *fp, const sam_hdr_t *h, bam_batch_record_t *rec,
        samview_settings_t *settings, const char *fname, int *retp)
{
    int r;

    errno = 0;
    r = sam_bam_batch_record_write1_aux_filtered(
        fp, h, rec, batch_aux_filter, settings);
    if (r >= 0)
        return r;
    if (r == -2)
        return r;

    if (fname) print_error_errno("view", "writing to \"%s\" failed", fname);
    else print_error_errno("view", "writing to standard output failed");

    *retp = EXIT_FAILURE;
    return r;
}

static inline int check_sam_batch_write_all(
        samFile *fp, const sam_hdr_t *h, const bam_batch_t *batch,
        const char *fname, int *retp)
{
    int r;

    errno = 0;
    r = sam_bam_batch_write1(fp, h, batch);
    if (r >= 0)
        return r;
    if (r == -2)
        return r;

    if (fname) print_error_errno("view", "writing to \"%s\" failed", fname);
    else print_error_errno("view", "writing to standard output failed");

    *retp = EXIT_FAILURE;
    return r;
}

static inline int check_sam_batch_write_range(
        samFile *fp, const sam_hdr_t *h, const bam_batch_t *batch,
        int beg, int end, const char *fname, int *retp)
{
    int r;

    errno = 0;
    r = sam_bam_batch_write1_range(fp, h, batch, beg, end);
    if (r >= 0)
        return r;
    if (r == -2)
        return r;

    if (fname) print_error_errno("view", "writing to \"%s\" failed", fname);
    else print_error_errno("view", "writing to standard output failed");

    *retp = EXIT_FAILURE;
    return r;
}

static inline int check_sam_batch_write_ranges(
        samFile *fp, const sam_hdr_t *h, const bam_batch_t *batch,
        const int *ranges, int n_ranges, const char *fname, int *retp)
{
    int r;

    errno = 0;
    r = sam_bam_batch_write1_ranges(fp, h, batch, ranges, n_ranges);
    if (r >= 0)
        return r;
    if (r == -2)
        return r;

    if (fname) print_error_errno("view", "writing to \"%s\" failed", fname);
    else print_error_errno("view", "writing to standard output failed");

    *retp = EXIT_FAILURE;
    return r;
}

static inline int check_sam_batch_write_range_flags(
        samFile *fp, const sam_hdr_t *h, const bam_batch_t *batch,
        int beg, int end, uint16_t set_flags, uint16_t clear_flags,
        const char *fname, int *retp)
{
    int r;

    errno = 0;
    r = sam_bam_batch_write1_range_flags(fp, h, batch, beg, end,
                                         set_flags, clear_flags);
    if (r >= 0)
        return r;
    if (r == -2)
        return r;

    if (fname) print_error_errno("view", "writing to \"%s\" failed", fname);
    else print_error_errno("view", "writing to standard output failed");

    *retp = EXIT_FAILURE;
    return r;
}

static int batch_process_aln(
        bam_batch_record_t *rec, const samview_settings_t *conf,
        bam1_t *scratch, int *materialized)
{
    sam_bam_record_view_t view;
    int need_view;

    if (!*materialized &&
        sam_bam_batch_record_validate_decode(rec, scratch, materialized) < 0)
        return -1;
    if (*materialized)
        return process_aln(conf->header, scratch, (samview_settings_t *)conf);

    if (conf->filter) {
        int pass = -2;

        if (sam_bam_filter_plan_is_usable(&conf->filter_plan))
            pass = sam_bam_batch_record_passes_filter_plan(
                conf->header, rec, scratch, &conf->filter_plan,
                materialized);
        if (pass == -2)
            pass = sam_bam_batch_record_passes_filter(
                conf->header, rec, scratch, conf->filter, materialized);
        if (pass < 0)
            return -1;
        if (!pass)
            return 1;
        if (*materialized)
            return process_aln(conf->header, scratch,
                               (samview_settings_t *)conf);
    }

    if (conf->remove_B) {
        if (!*materialized &&
            batch_materialize_record(rec, scratch) < 0)
            return -1;
        *materialized = 1;
        return process_aln(conf->header, scratch, (samview_settings_t *)conf);
    }

    if (conf->min_qlen > 0) {
        hts_pos_t qlen;
        if (sam_bam_batch_record_query_len(rec, scratch, 1, &qlen) < 0) {
            errno = EINVAL;
            return -1;
        }
        if (qlen < conf->min_qlen)
            return 1;
    } else if (sam_bam_batch_record_cg_candidate(rec) &&
               sam_bam_batch_record_query_len(rec, scratch, 1, NULL) < 0) {
        errno = EINVAL;
        return -1;
    }

    if (rec->core.qual < conf->min_mapQ)
        return 1;
    if ((rec->core.flag & conf->flag_on) != conf->flag_on)
        return 1;
    if (rec->core.flag & conf->flag_off)
        return 1;
    if (conf->flag_alloff &&
        ((rec->core.flag & conf->flag_alloff) == conf->flag_alloff))
        return 1;
    if (conf->flag_anyon && ((rec->core.flag & conf->flag_anyon) == 0))
        return 1;
    if (conf->bed &&
        (!conf->multi_region || conf->multi_region_filter_bed)) {
        hts_pos_t endpos;

        if (rec->core.tid < 0)
            return 1;
        endpos = batch_record_endpos(rec, scratch);
        if (endpos < 0) {
            errno = EINVAL;
            return -1;
        }
        if (!bed_overlap(conf->bed, sam_hdr_tid2name(conf->header, rec->core.tid),
                         rec->core.pos, endpos))
            return 1;
    }

    need_view = conf->subsam_frac > 0. || conf->rghash ||
                conf->exclude_no_rg || conf->tag || conf->rnhash ||
                conf->library;
    if (need_view)
        sam_bam_record_view_from_batch(&view, rec);

    if (conf->subsam_frac > 0.) {
        uint32_t k = __ac_Wang_hash(
            __ac_X31_hash_string((const char *)sam_bam_record_view_qname(&view)) ^
            conf->subsam_seed);
        if ((double)(k&0xffffff) / 0x1000000 >= conf->subsam_frac)
            return 1;
    }
    if (conf->rghash || conf->exclude_no_rg) {
        const uint8_t *s = sam_bam_record_view_aux_get(&view, "RG");
        if (s) {
            if (conf->rghash) {
                khint_t k = kh_get(str, conf->rghash, (const char *)(s + 1));
                if ((k == kh_end(conf->rghash)) != conf->rghash_discard)
                    return 1;
            }
        } else if (conf->exclude_no_rg) {
            return 1;
        }
    }
    if (conf->tag) {
        int pass = batch_tag_value_filter(conf, &view);

        if (pass == -2) {
            if (!*materialized &&
                batch_materialize_record(rec, scratch) < 0)
                return -1;
            *materialized = 1;
            return process_aln(conf->header, scratch,
                               (samview_settings_t *)conf);
        }
        if (pass < 0)
            return -1;
        if (!pass)
            return 1;
    }
    if (conf->rnhash) {
        const char *rn = (const char *)sam_bam_record_view_qname(&view);
        strhash_t h = conf->rnhash;
        if (!rn && !conf->rnhash_discard)
            return 1;
        if ((kh_get(str, h, rn) == kh_end(h)) != conf->rnhash_discard)
            return 1;
    }
    if (conf->library) {
        int pass = batch_library_filter(conf, &view, conf->library);
        if (pass < 0)
            return -1;
        if (!pass)
            return 1;
    }
    return 0;
}

static int flush_batch_raw_run(samview_settings_t *conf,
                               const bam_batch_t *batch,
                               int run_start, int run_end,
                               int *write_error)
{
    int r;

    if (run_start < 0 || run_start == run_end)
        return 0;
    if (conf->add_flag || conf->remove_flag) {
        r = check_sam_batch_write_range_flags(
            conf->out, conf->header, batch, run_start, run_end,
            (uint16_t)conf->add_flag, (uint16_t)conf->remove_flag,
            conf->fn_out, write_error);
        return r >= 0 ? 0 : -1;
    }
    r = check_sam_batch_write_range(conf->out, conf->header, batch,
                                    run_start, run_end, conf->fn_out,
                                    write_error);
    return r >= 0 ? 0 : -1;
}

static int ensure_batch_ranges(samview_settings_t *conf, int n_records)
{
    int *new_ranges;

    if (n_records <= conf->batch_ranges_m)
        return 0;
    if (n_records > INT_MAX / 2) {
        errno = EOVERFLOW;
        return -1;
    }
    new_ranges = realloc(conf->batch_ranges,
                         (size_t)n_records * 2 * sizeof(*new_ranges));
    if (!new_ranges)
        return -1;
    conf->batch_ranges = new_ranges;
    conf->batch_ranges_m = n_records;
    return 0;
}

static int process_batch_records_raw_runs(samview_settings_t *conf,
                                          const bam_batch_t *batch,
                                          bam1_t *scratch, int *write_error)
{
    int *ranges = conf->batch_ranges;
    int i, run_start = -1, n_ranges = 0, ret = -1;

    if (conf->add_flag || conf->remove_flag) {
        for (i = 0; i < batch->n_records; i++) {
            bam_batch_record_t *rec = &batch->records[i];
            int p, materialized = 0;

            conf->processed++;
            p = batch_process_aln(rec, conf, scratch, &materialized);
            if (p < 0) {
                if (flush_batch_raw_run(conf, batch, run_start, i,
                                        write_error) < 0)
                    return -1;
                return -1;
            }
            if (p == 0) {
                if (!materialized) {
                    if (run_start < 0)
                        run_start = i;
                    conf->count++;
                    continue;
                }
                if (flush_batch_raw_run(conf, batch, run_start, i,
                                        write_error) < 0)
                    return -1;
                run_start = -1;
                change_flag(scratch, conf);
                if (adjust_tags(conf->header, scratch, conf) != 0)
                    return -1;
                if (check_sam_write1(conf->out, conf->header, scratch,
                                     conf->fn_out, write_error) < 0)
                    return -1;
                conf->count++;
            } else if (flush_batch_raw_run(conf, batch, run_start, i,
                                           write_error) < 0) {
                return -1;
            } else {
                run_start = -1;
            }
        }

        return flush_batch_raw_run(conf, batch, run_start, batch->n_records,
                                   write_error);
    }

    if (ensure_batch_ranges(conf, batch->n_records) < 0) {
        print_error_errno("view", "could not allocate BAM batch run list");
        return -1;
    }
    ranges = conf->batch_ranges;

    for (i = 0; i < batch->n_records; i++) {
        bam_batch_record_t *rec = &batch->records[i];
        int p, materialized = 0;

        conf->processed++;
        p = batch_process_aln(rec, conf, scratch, &materialized);
        if (p < 0) {
            if (run_start >= 0) {
                ranges[n_ranges * 2] = run_start;
                ranges[n_ranges * 2 + 1] = i;
                n_ranges++;
                run_start = -1;
            }
            if (check_sam_batch_write_ranges(conf->out, conf->header, batch,
                                             ranges, n_ranges, conf->fn_out,
                                             write_error) < 0)
                goto cleanup;
            goto cleanup;
        }
        if (p == 0) {
            if (!materialized) {
                if (run_start < 0)
                    run_start = i;
                conf->count++;
                continue;
            }
            if (run_start >= 0) {
                ranges[n_ranges * 2] = run_start;
                ranges[n_ranges * 2 + 1] = i;
                n_ranges++;
                run_start = -1;
            }
            if (check_sam_batch_write_ranges(conf->out, conf->header, batch,
                                             ranges, n_ranges, conf->fn_out,
                                             write_error) < 0)
                goto cleanup;
            n_ranges = 0;
            run_start = -1;
            change_flag(scratch, conf);
            if (adjust_tags(conf->header, scratch, conf) != 0)
                goto cleanup;
            if (check_sam_write1(conf->out, conf->header, scratch,
                                 conf->fn_out, write_error) < 0)
                goto cleanup;
            conf->count++;
        } else {
            if (run_start >= 0) {
                ranges[n_ranges * 2] = run_start;
                ranges[n_ranges * 2 + 1] = i;
                n_ranges++;
                run_start = -1;
            }
        }
    }

    if (run_start >= 0) {
        ranges[n_ranges * 2] = run_start;
        ranges[n_ranges * 2 + 1] = batch->n_records;
        n_ranges++;
    }
    if (check_sam_batch_write_ranges(conf->out, conf->header, batch,
                                     ranges, n_ranges, conf->fn_out,
                                     write_error) < 0)
        goto cleanup;
    ret = 0;

cleanup:
    return ret;
}

static int flush_batch_sam_run(samview_settings_t *conf,
                               const bam_batch_t *batch,
                               bam1_t *scratch,
                               int run_start, int run_end,
                               int *write_error)
{
    int range[2], r, i;

    if (run_start < 0 || run_start == run_end)
        return 0;

    range[0] = run_start;
    range[1] = run_end;
    r = check_sam_batch_write_sam_ranges(conf->out, conf->header, batch,
                                         range, 1, conf->fn_out,
                                         write_error);
    if (r >= 0)
        return 0;
    if (r != -2)
        return -1;

    for (i = run_start; i < run_end; i++) {
        bam_batch_record_t *rec = &batch->records[i];

        if (batch_materialize_record(rec, scratch) < 0)
            return -1;
        if (check_sam_write1(conf->out, conf->header, scratch,
                             conf->fn_out, write_error) < 0)
            return -1;
    }
    return 0;
}

static int process_batch_records_sam_runs(samview_settings_t *conf,
                                          const bam_batch_t *batch,
                                          bam1_t *scratch, int *write_error)
{
    int i, run_start = -1;

    for (i = 0; i < batch->n_records; i++) {
        bam_batch_record_t *rec = &batch->records[i];
        int p, materialized = 0;

        conf->processed++;
        p = batch_process_aln(rec, conf, scratch, &materialized);
        if (p < 0) {
            if (flush_batch_sam_run(conf, batch, scratch, run_start, i,
                                    write_error) < 0)
                return -1;
            return -1;
        }
        if (p == 0) {
            if (!materialized) {
                if (run_start < 0)
                    run_start = i;
                conf->count++;
                continue;
            }
            if (flush_batch_sam_run(conf, batch, scratch, run_start, i,
                                    write_error) < 0)
                return -1;
            run_start = -1;
            if (check_sam_write1(conf->out, conf->header, scratch,
                                 conf->fn_out, write_error) < 0)
                return -1;
            conf->count++;
        } else if (flush_batch_sam_run(conf, batch, scratch, run_start, i,
                                       write_error) < 0) {
            return -1;
        } else {
            run_start = -1;
        }
    }

    return flush_batch_sam_run(conf, batch, scratch, run_start,
                               batch->n_records, write_error);
}

static int process_one_batch_record(samview_settings_t *conf,
                                    bam_batch_record_t *rec,
                                    bam1_t *scratch, int *write_error)
{
    int p, materialized = 0;

    conf->processed++;

    if (conf->sanitize) {
        if (batch_materialize_record(rec, scratch) < 0)
            return -1;
        materialized = 1;
        if (bam_sanitize(conf->header, scratch, conf->sanitize) < 0)
            return -1;
    }

    if (conf->sanitize)
        p = process_aln(conf->header, scratch, conf);
    else
        p = batch_process_aln(rec, conf, scratch, &materialized);
    if (p < 0)
        return -1;
    if (p == 0) {
        if (!conf->is_count) {
            if (!materialized && batch_raw_run_write_eligible(conf)) {
                int r;
                if (conf->add_flag || conf->remove_flag) {
                    bam_batch_t single = {0};

                    single.n_records = 1;
                    single.records = rec;
                    r = check_sam_batch_write_range_flags(
                        conf->out, conf->header, &single, 0, 1,
                        (uint16_t)conf->add_flag,
                        (uint16_t)conf->remove_flag,
                        conf->fn_out, write_error);
                } else {
                    r = check_sam_batch_write1(conf->out, conf->header,
                                               rec, conf->fn_out,
                                               write_error);
                }
                if (r >= 0) {
                    conf->count++;
                    return 0;
                }
                if (r != -2)
                    return -1;
                if (batch_raw_record_declined_requires_materialize(
                        rec, conf->fn_out, write_error) < 0)
                    return -1;
            }
            if (!materialized && batch_raw_aux_filter_eligible(conf)) {
                int r = check_sam_batch_write1_aux_filtered(
                    conf->out, conf->header, rec, conf, conf->fn_out,
                    write_error);
                if (r >= 0) {
                    conf->count++;
                    return 0;
                }
                if (r != -2)
                    return -1;
                if (batch_raw_record_declined_requires_materialize(
                        rec, conf->fn_out, write_error) < 0)
                    return -1;
            }
            if (!materialized &&
                batch_materialize_record(rec, scratch) < 0)
                return -1;
            materialized = 1;
            change_flag(scratch, conf);
            if (adjust_tags(conf->header, scratch, conf) != 0)
                return -1;
            if (check_sam_write1(conf->out, conf->header, scratch,
                                 conf->fn_out, write_error) < 0)
                return -1;
        }
        conf->count++;
    } else if (conf->unmap) {
        if (!materialized &&
            batch_materialize_record(rec, scratch) < 0)
            return -1;
        materialized = 1;
        scratch->core.flag |= BAM_FUNMAP;
        scratch->core.qual = 0;
        scratch->core.isize = 0;

        if (scratch->core.n_cigar) {
            memmove(bam_get_cigar(scratch), bam_get_seq(scratch),
                    scratch->data + scratch->l_data - bam_get_seq(scratch));
            scratch->l_data -= 4*scratch->core.n_cigar;
            scratch->core.n_cigar = 0;
        }

        if (check_sam_write1(conf->out, conf->header, scratch,
                             conf->fn_out, write_error) < 0)
            return -1;
    } else if (conf->un_out) {
        if (!materialized && batch_raw_output_eligible(conf->un_out)) {
            int r = check_sam_batch_write1(conf->un_out, conf->header,
                                           rec, conf->fn_un_out,
                                           write_error);
            if (r >= 0)
                return 0;
            if (r != -2)
                return -1;
            if (batch_raw_record_declined_requires_materialize(
                    rec, conf->fn_un_out, write_error) < 0)
                return -1;
        }
        if (!materialized &&
            batch_materialize_record(rec, scratch) < 0)
            return -1;
        materialized = 1;
        if (check_sam_write1(conf->un_out, conf->header, scratch,
                             conf->fn_un_out, write_error) < 0)
            return -1;
    }
    return 0;
}

static int batch_count_fast_eligible(const samview_settings_t *conf)
{
    return conf->is_count && !conf->remove_B &&
           !conf->sanitize && !conf->unmap &&
           !conf->un_out;
}

static int batch_count_all_pass_eligible(const samview_settings_t *conf)
{
    return batch_count_fast_eligible(conf) && !conf->multi_region &&
           !conf->filter && !conf->library && !conf->bed &&
           conf->min_qlen <= 0 && conf->min_mapQ <= 0 &&
           conf->flag_on == 0 && conf->flag_off == 0 &&
           conf->flag_alloff == 0 && conf->flag_anyon == 0 &&
           conf->subsam_frac <= 0. && !conf->rghash &&
           !conf->exclude_no_rg && !conf->tag && !conf->rnhash;
}

static int batch_count_tag_value_only_eligible(const samview_settings_t *conf)
{
    return batch_count_fast_eligible(conf) && !conf->multi_region &&
           !conf->filter && !conf->library && !conf->bed &&
           conf->min_qlen <= 0 && conf->min_mapQ <= 0 &&
           conf->flag_on == 0 && conf->flag_off == 0 &&
           conf->flag_alloff == 0 && conf->flag_anyon == 0 &&
           conf->subsam_frac <= 0. && !conf->rghash &&
           !conf->exclude_no_rg && conf->tag && !conf->rnhash;
}

static int batch_count_record(bam_batch_record_t *rec,
                              const samview_settings_t *conf,
                              bam1_t *scratch, int *accepted)
{
    sam_bam_record_view_t view;
    int materialized = 0;

    *accepted = 0;
    if (sam_bam_batch_record_validate_decode(rec, scratch,
                                             &materialized) < 0)
        return -1;
    if (materialized) {
        int p;

        p = process_aln(conf->header, scratch, (samview_settings_t *)conf);
        if (p < 0)
            return -1;
        *accepted = p == 0;
        return 0;
    }

    sam_bam_record_view_from_batch(&view, rec);

    if (conf->filter) {
        int pass = -2;

        if (sam_bam_filter_plan_is_usable(&conf->filter_plan))
            pass = sam_bam_batch_record_passes_filter_plan(
                conf->header, rec, scratch, &conf->filter_plan,
                &materialized);
        if (pass == -2)
            pass = sam_bam_batch_record_passes_filter(
                conf->header, rec, scratch, conf->filter, &materialized);
        if (pass < 0)
            return -1;
        if (!pass)
            return 0;
        if (materialized) {
            int p = process_aln(conf->header, scratch,
                                (samview_settings_t *)conf);
            if (p < 0)
                return -1;
            *accepted = p == 0;
            return 0;
        }
    }

    if (conf->min_qlen > 0) {
        hts_pos_t qlen;
        if (sam_bam_batch_record_query_len(rec, scratch, 1, &qlen) < 0) {
            errno = EINVAL;
            return -1;
        }
        if (qlen < conf->min_qlen)
            return 0;
    }

    if (rec->core.qual < conf->min_mapQ)
        return 0;
    if ((rec->core.flag & conf->flag_on) != conf->flag_on)
        return 0;
    if (rec->core.flag & conf->flag_off)
        return 0;
    if (conf->flag_alloff &&
        ((rec->core.flag & conf->flag_alloff) == conf->flag_alloff))
        return 0;
    if (conf->flag_anyon && ((rec->core.flag & conf->flag_anyon) == 0))
        return 0;
    if (conf->bed &&
        (!conf->multi_region || conf->multi_region_filter_bed)) {
        hts_pos_t endpos;

        if (rec->core.tid < 0)
            return 0;
        endpos = batch_record_endpos(rec, scratch);
        if (endpos < 0) {
            errno = EINVAL;
            return -1;
        }
        if (!bed_overlap(conf->bed, sam_hdr_tid2name(conf->header, rec->core.tid),
                         rec->core.pos, endpos))
            return 0;
    }
    if (conf->subsam_frac > 0.) {
        uint32_t k = __ac_Wang_hash(
            __ac_X31_hash_string((const char *)sam_bam_record_view_qname(&view)) ^
            conf->subsam_seed);
        if ((double)(k&0xffffff) / 0x1000000 >= conf->subsam_frac)
            return 0;
    }
    if (conf->rghash || conf->exclude_no_rg) {
        const uint8_t *s = sam_bam_record_view_aux_get(&view, "RG");
        if (s) {
            if (conf->rghash) {
                khint_t k = kh_get(str, conf->rghash, (const char *)(s + 1));
                if ((k == kh_end(conf->rghash)) != conf->rghash_discard)
                    return 0;
            }
        } else if (conf->exclude_no_rg) {
            return 0;
        }
    }
    if (conf->tag) {
        int pass = batch_tag_value_filter(conf, &view);

        if (pass == -2) {
            int p;

            if (batch_materialize_record(rec, scratch) < 0)
                return -1;
            p = process_aln(conf->header, scratch,
                            (samview_settings_t *)conf);
            if (p < 0)
                return -1;
            *accepted = p == 0;
            return 0;
        }
        if (pass < 0)
            return -1;
        if (!pass)
            return 0;
    }
    if (conf->rnhash) {
        const char *rn = (const char *)sam_bam_record_view_qname(&view);
        strhash_t h = conf->rnhash;
        if (!rn && !conf->rnhash_discard)
            return 0;
        if ((kh_get(str, h, rn) == kh_end(h)) != conf->rnhash_discard)
            return 0;
    }
    if (conf->library) {
        int pass = batch_library_filter(conf, &view, conf->library);
        if (pass < 0)
            return -1;
        if (!pass)
            return 0;
    }
    *accepted = 1;
    return 0;
}

static int batch_count_tag_value_records(samview_settings_t *conf,
                                         const bam_batch_t *batch,
                                         bam1_t *scratch)
{
    int i;

    for (i = 0; i < batch->n_records; i++) {
        bam_batch_record_t *rec = &batch->records[i];
        sam_bam_record_view_t view;
        int materialized = 0, pass;

        conf->processed++;
        if (!(rec->flags & BAM_BATCH_RECORD_F_RAW_WRITE_SAFE) &&
            sam_bam_batch_record_validate_decode(rec, scratch,
                                                 &materialized) < 0)
            return -1;
        if (materialized) {
            int p = process_aln(conf->header, scratch, conf);
            if (p < 0)
                return -1;
            if (p == 0)
                conf->count++;
            continue;
        }

        sam_bam_record_view_from_batch(&view, rec);
        pass = batch_tag_value_filter(conf, &view);
        if (pass == -2) {
            int p;

            if (batch_materialize_record(rec, scratch) < 0)
                return -1;
            p = process_aln(conf->header, scratch, conf);
            if (p < 0)
                return -1;
            if (p == 0)
                conf->count++;
        } else if (pass < 0) {
            return -1;
        } else if (pass) {
            conf->count++;
        }
    }
    return 0;
}

static int batch_count_records(samview_settings_t *conf,
                               const bam_batch_t *batch, bam1_t *scratch)
{
    int i;

    for (i = 0; i < batch->n_records; i++) {
        int accepted;

        conf->processed++;
        if (batch_count_record(&batch->records[i], conf, scratch,
                               &accepted) < 0)
            return -1;
        if (accepted)
            conf->count++;
    }
    return 0;
}

static int stream_view_batch(samview_settings_t *conf)
{
    bam_batch_t batch = {0};
    bam1_t *scratch = NULL;
    int count_all, count_fast, count_tag_only, raw_all, sam_all;
    int r, i, write_error = 0, err = 0;

    if (!conf->in || conf->in->format.format != bam)
        return -2;

    count_all = batch_count_all_pass_eligible(conf);
    count_fast = batch_count_fast_eligible(conf);
    count_tag_only = batch_count_tag_value_only_eligible(conf);
    raw_all = batch_raw_all_pass_eligible(conf);
    sam_all = batch_sam_all_pass_eligible(conf);

    if (count_all) {
        int n_records;

        errno = 0;
        // Preserve legacy all-pass count semantics: sam_read1() validates
        // BAM core TID fields against the decoded header when one is present.
        while ((r = sam_bam_read_batch_count(conf->in, conf->header,
                                             &n_records)) >= 0) {
            conf->processed += n_records;
            conf->count += n_records;
        }
        if (r == -1)
            return 0;
        if (r == -2)
            print_error("view", "BAM batch count reader failed for file \"%s\"",
                        conf->fn_in);
        else
            print_error_errno("view", "error reading file \"%s\"", conf->fn_in);
        return 1;
    }

    scratch = bam_init1();
    if (!scratch) {
        print_error_errno("view", "could not allocate bam record");
        return 1;
    }

    errno = 0;
    while ((r = sam_bam_read_batch(conf->in, conf->header, &batch)) >= 0) {
        if (sam_all) {
            int n_records = batch.n_records;
            int range[2] = { 0, n_records };
            int wr = check_sam_batch_write_sam_ranges_steal(
                conf->out, conf->header, &batch, range, 1,
                conf->fn_out, &write_error);

            if (wr >= 0) {
                conf->processed += n_records;
                conf->count += n_records;
            } else if (wr == -2) {
                sam_all = 0;
            } else {
                err = 1;
            }
        }
        if (!sam_all && raw_all) {
            int wr = check_sam_batch_write_all(conf->out, conf->header,
                                               &batch, conf->fn_out,
                                               &write_error);
            if (wr >= 0) {
                conf->processed += batch.n_records;
                conf->count += batch.n_records;
            } else if (wr == -2) {
                int materialize = batch_raw_batch_declined_requires_materialize(
                    &batch, conf->fn_out, &write_error);
                if (materialize < 0)
                    err = 1;
                else
                    raw_all = 0;
            } else {
                err = 1;
            }
        }
        if (!sam_all && !raw_all && !err && !conf->is_count && !conf->un_out &&
            batch_raw_run_write_eligible(conf)) {
            if (process_batch_records_raw_runs(conf, &batch, scratch,
                                               &write_error) < 0)
                err = 1;
        } else if (!sam_all && !raw_all && !err &&
                   batch_sam_run_write_eligible(conf)) {
            if (process_batch_records_sam_runs(conf, &batch, scratch,
                                               &write_error) < 0)
                err = 1;
        } else if (!sam_all && !raw_all && !err && count_tag_only) {
            if (batch_count_tag_value_records(conf, &batch, scratch) < 0)
                err = 1;
        } else if (!sam_all && !raw_all && !err && count_fast) {
            if (batch_count_records(conf, &batch, scratch) < 0)
                err = 1;
        } else if (!sam_all && !raw_all && !err) {
            for (i = 0; i < batch.n_records; i++) {
                if (process_one_batch_record(conf, &batch.records[i], scratch,
                                             &write_error) < 0) {
                    err = 1;
                    break;
                }
            }
        }
        sam_bam_batch_destroy(&batch);
        if (err)
            break;
    }
    sam_bam_batch_destroy(&batch);
    bam_destroy1(scratch);

    if (err) {
        print_error("view", "error reading file \"%s\"", conf->fn_in);
        return 1;
    }

    if (r == -1)
        return write_error;
    if (r == -2)
        print_error("view", "BAM batch reader failed for file \"%s\"", conf->fn_in);
    else
        print_error_errno("view", "error reading file \"%s\"", conf->fn_in);
    return 1;
}

static int multi_region_view_batch(samview_settings_t *conf,
                                   hts_itr_multi_t *iter)
{
    bam_batch_t batch = {0};
    bam1_t *scratch = NULL;
    int count_fast, write_error = 0, result, i, process_error = 0;
    int exact_bed_filter = conf->multi_region_filter_bed;

    count_fast = batch_count_fast_eligible(conf);
    scratch = bam_init1();
    if (!scratch) {
        print_error_errno("view", "could not allocate bam record");
        hts_itr_multi_destroy(iter);
        return 1;
    }

    if (exact_bed_filter)
        conf->multi_region_filter_bed = 0;
    while ((result = exact_bed_filter
                    ? sam_bam_itr_next_batch_filtered(
                          conf->in, iter, conf->header, &batch,
                          view_bed_region_overlap, conf->bed, scratch)
                    : sam_bam_itr_next_batch(conf->in, iter, conf->header,
                                             &batch)) >= 0) {
        if (count_fast) {
            if (batch_count_records(conf, &batch, scratch) < 0)
                process_error = 1;
        } else if (batch_raw_run_write_eligible(conf)) {
            if (process_batch_records_raw_runs(conf, &batch, scratch,
                                               &write_error) < 0)
                process_error = 1;
        } else if (batch_sam_run_write_eligible(conf)) {
            if (process_batch_records_sam_runs(conf, &batch, scratch,
                                               &write_error) < 0)
                process_error = 1;
        } else {
            for (i = 0; i < batch.n_records; i++) {
                if (process_one_batch_record(conf, &batch.records[i], scratch,
                                             &write_error) < 0) {
                    process_error = 1;
                    break;
                }
            }
        }
        sam_bam_batch_destroy(&batch);
        if (process_error)
            break;
    }
    sam_bam_batch_destroy(&batch);
    bam_destroy1(scratch);
    if (exact_bed_filter)
        conf->multi_region_filter_bed = exact_bed_filter;

    if (process_error) {
        print_error("view", "error processing records from file \"%s\"",
                    conf->fn_in);
        write_error = 1;
    } else if (result < -1) {
        if (result == -2)
            print_error("view", "BAM batch iterator failed for region #%d",
                        iter->curr_tid);
        else
            print_error_errno("view", "retrieval of region #%d failed",
                              iter->curr_tid);
        write_error = 1;
    }
    hts_itr_multi_destroy(iter);
    return write_error;
}

static int stream_view(samview_settings_t *conf) {
    if (conf->in && conf->in->format.format == bam) {
        int batch_ret = stream_view_batch(conf);
        if (batch_ret == -2)
            print_error("view", "BAM batch reader is unavailable for file \"%s\"", conf->fn_in);
        return batch_ret == -2 ? 1 : batch_ret;
    }

    bam1_t *b = bam_init1();
    int write_error = 0, r, p = 0;
    if (!b) {
        print_error_errno("view", "could not allocate bam record");
        return 1;
    }
    errno = 0; // prevent false error messages.
    while ((r = sam_read1(conf->in, conf->header, b)) >= 0) {
        if ((p = process_one_record(conf, b, &write_error)) < 0) break;
    }
    bam_destroy1(b);
    if (r < -1 || p < 0) {
        print_error_errno("view", "error reading file \"%s\"", conf->fn_in);
        return 1;
    }
    return write_error;
}

static int multi_region_view(samview_settings_t *conf, hts_itr_multi_t *iter)
{
    if (conf->in && conf->in->format.format == bam)
        return multi_region_view_batch(conf, iter);

    bam1_t *b = bam_init1();
    int write_error = 0, result;
    int exact_bed_filter = conf->multi_region_filter_bed;
    if (!b) {
        print_error_errno("view", "could not allocate bam record");
        return 1;
    }
    // fetch alignments
    if (exact_bed_filter)
        conf->multi_region_filter_bed = 0;
    while ((result = exact_bed_filter
                    ? sam_itr_next_filtered(conf->in, iter, conf->header, b,
                                            view_bed_region_overlap, conf->bed)
                    : sam_itr_multi_next(conf->in, iter, b)) >= 0) {
        if (process_one_record(conf, b, &write_error) < 0) break;
    }
    bam_destroy1(b);
    if (exact_bed_filter)
        conf->multi_region_filter_bed = exact_bed_filter;

    if (result < -1) {
        print_error("view", "retrieval of region #%d failed", iter->curr_tid);
        write_error = 1;
    }
    hts_itr_multi_destroy(iter);
    return write_error;
}

// Make mnemonic distinct values for longoption-only options
#define LONGOPT(c)  ((c) + 128)

// Check for ".sam" filenames as sam_open_mode cannot distinguish between
// foo.sam and foo.unknown, both getting mode "".
static int is_sam(const char *fn) {
    if (!fn)
        return 0;
    size_t l = strlen(fn);
    return (l >= 4 && strcasecmp(fn + l-4, ".sam") == 0);
}

static void aux_list_free(samview_settings_t *settings) {
    if (settings->keep_tag)
        kh_destroy(aux_exists, settings->keep_tag);
    if (settings->remove_tag)
        kh_destroy(aux_exists, settings->remove_tag);
}

static int write_counts_to_file(samview_settings_t *settings) {
    kstring_t text = KS_INITIALIZE;
    hFILE *outfile = NULL;
    int ret = -1;
    int r = ksprintf(&text,
                     "{\n"
                     "    \"records_processed\" : %"PRId64",\n"
                     "    \"records_filter_accepted\" : %"PRId64",\n"
                     "    \"records_filter_rejected\" : %"PRId64"\n"
                     "}\n",
                     settings->processed, settings->count,
                     settings->processed - settings->count);
    if (r < 0) {
        print_error_errno("view", "failed to make read counts text");
        goto out;
    }
    outfile = hopen(settings->fn_counts, "w");
    if (!outfile) {
        print_error_errno("view", "failed to open \"%s\"", settings->fn_counts);
        goto out;
    }
    if (hwrite(outfile, ks_c_str(&text), ks_len(&text)) != ks_len(&text)) {
        print_error_errno("view", "failed to write to \"%s\"",
                          settings->fn_counts);
        goto out;
    }
    r = hclose(outfile);
    outfile = NULL;
    if (r < 0) {
        print_error_errno("view", "error on closing \"%s\"",
                          settings->fn_counts);
        goto out;
    }
    ret = 0;

 out:
    ks_free(&text);
    if (outfile)
        hclose_abruptly(outfile);
    return ret;
}

int main_samview(int argc, char *argv[])
{
    samview_settings_t settings;
    int c, is_header = 0, is_header_only = 0, ret = 0, compress_level = -1, has_index_file = 0, no_pg = 0;
    int64_t input_start_voff = -1;
    FILE *fp_out = NULL;
    char out_mode[6] = {0}, out_un_mode[6] = {0};
    char *out_format = "";
    char *arg_list = NULL;
    sam_global_args ga = SAM_GLOBAL_ARGS_INIT;
    htsThreadPool p = {NULL, 0};

    memset(&settings,0,sizeof(settings));
    settings.subsam_frac = -1.0;
    settings.subsam_seed_auto = 1;  // default: derive seed from input header
    settings.count_rf = SAM_FLAG; // don't want 0, and this is quick

    static const struct option lopts[] = {
        SAM_OPT_GLOBAL_OPTIONS('-', 0, 'O', 0, 'T', '@'),
        {"add-flags", required_argument, NULL, LONGOPT('a')},
        {"bam", no_argument, NULL, 'b'},
        {"count", no_argument, NULL, 'c'},
        {"cram", no_argument, NULL, 'C'},
        {"customised-index", no_argument, NULL, 'X'},
        {"customized-index", no_argument, NULL, 'X'},
        {"excl-flags", required_argument, NULL, 'F'},
        {"exclude-flags", required_argument, NULL, 'F'},
        {"excl-no-read-group", no_argument, NULL, 'n'},
        {"excl-no-readgroup", no_argument, NULL, 'n'},
        {"exclude-no-read-group", no_argument, NULL, 'n'},
        {"exclude-no-readgroup", no_argument, NULL, 'n'},
        {"expr", required_argument, NULL, 'e'},
        {"expression", required_argument, NULL, 'e'},
        {"fai-reference", required_argument, NULL, 't'},
        {"fast", no_argument, NULL, '1'},
        {"fetch-pairs", no_argument, NULL, 'P'},
        {"header-only", no_argument, NULL, 'H'},
        {"help", no_argument, NULL, LONGOPT('?')},
        {"incl-flags", required_argument, NULL, LONGOPT('g')},
        {"include-flags", required_argument, NULL, LONGOPT('g')},
        {"rf", required_argument, NULL, LONGOPT('g')}, // aka incl-flags
        {"keep-tag", required_argument, NULL, LONGOPT('x') },
        {"library", required_argument, NULL, 'l'},
        {"min-mapq", required_argument, NULL, 'q'},
        {"min-MQ", required_argument, NULL, 'q'},
        {"min-mq", required_argument, NULL, 'q'},
        {"min-qlen", required_argument, NULL, 'm'},
        {"no-header", no_argument, NULL, LONGOPT('H')},
        {"no-PG", no_argument, NULL, LONGOPT('P')},
        {"output", required_argument, NULL, 'o'},
        {"output-unselected", required_argument, NULL, 'U'},
        {"QNAME-file", required_argument, NULL, 'N'},
        {"qname-file", required_argument, NULL, 'N'},
        {"read-group", required_argument, NULL, 'r'},
        {"read-group-file", required_argument, NULL, 'R'},
        {"readgroup", required_argument, NULL, 'r'},
        {"readgroup-file", required_argument, NULL, 'R'},
        {"region-file", required_argument, NULL, LONGOPT('L')},
        {"regions-file", required_argument, NULL, LONGOPT('L')},
        {"remove-B", no_argument, NULL, 'B'},
        {"remove-flags", required_argument, NULL, LONGOPT('r')},
        {"remove-tag", required_argument, NULL, 'x'},
        {"require-flags", required_argument, NULL, 'f'},
        {"save-counts", required_argument, NULL, LONGOPT('c')},
        {"subsample", required_argument, NULL, LONGOPT('s')},
        {"subsample-seed", required_argument, NULL, LONGOPT('S')},
        {"tag", required_argument, NULL, 'd'},
        {"tag-file", required_argument, NULL, 'D'},
        {"target-file", required_argument, NULL, 'L'},
        {"targets-file", required_argument, NULL, 'L'},
        {"uncompressed", no_argument, NULL, 'u'},
        {"unmap", no_argument, NULL, 'p'},
        {"unoutput", required_argument, NULL, 'U'},
        {"use-index", no_argument, NULL, 'M'},
        {"with-header", no_argument, NULL, 'h'},
        {"sanitize", required_argument, NULL, 'z'},
        {NULL, 0, NULL, 0}
    };

    /* parse command-line options */
    strcpy(out_mode, "w");
    strcpy(out_un_mode, "w");
    if (argc == 1 && isatty(STDIN_FILENO))
        return usage(stdout, EXIT_SUCCESS, 0);

    // Suppress complaints about '?' being an unrecognised option.  Without
    // this we have to put '?' in the options list, which makes it hard to
    // tell a bad long option from the use of '-?' (both return '?' and
    // set optopt to '\0').
    opterr = 0;

    char *tmp;
    int tmp_flag;
    long temp_value;

    while ((c = getopt_long(argc, argv,
                            "SbBcCt:h1Ho:O:q:f:F:G:ul:r:T:R:N:d:D:L:s:@:m:x:U:MXe:pPz:n",
                            lopts, NULL)) >= 0) {
        switch (c) {
        case 's':
            if (strncasecmp(optarg, "auto", 4) == 0 && optarg[4] == '.') {
                // "auto.FRAC" -- derive the seed from the input header
                settings.subsam_seed = 0;
                settings.subsam_seed_auto = 1;
                settings.subsam_frac = strtod(optarg + 4, &tmp);
                if (*tmp) ret = 1;
            } else {
                settings.subsam_seed = strtol(optarg, &tmp, 10);
                if (tmp && *tmp == '.') {
                    settings.subsam_frac = strtod(tmp, &tmp);
                    if (*tmp) ret = 1;
                } else {
                    ret = 1;
                }
                if (!ret) settings.subsam_seed_auto = 0;
            }

            if (ret == 1) {
                print_error("view", "Incorrect sampling argument \"%s\"", optarg);
                goto view_end;
            }
            settings.count_rf |= SAM_QNAME;
            break;
        case LONGOPT('s'):
            settings.subsam_frac = strtod(optarg, &tmp);
            if (*tmp || settings.subsam_frac < 0.0 || settings.subsam_frac > 1.0) {
                print_error("view", "Incorrect sampling argument \"%s\"", optarg);
                goto view_end;
            }
            settings.count_rf |= SAM_QNAME;
            break;
        case LONGOPT('S'):
            if (strcasecmp(optarg, "auto") == 0) {
                settings.subsam_seed = 0;
                settings.subsam_seed_auto = 1;
            } else {
                if (!parse_long_value(optarg, &temp_value, 0)) {
                    print_error("view", "Incorrect seed argument \"%s\"", optarg);
                    goto view_end;
                }
                settings.subsam_seed = temp_value;
                settings.subsam_seed_auto = 0;
            }
            break;
        case 'm':
            if (!parse_int_value(optarg, &settings.min_qlen)) {
                print_error("view", "Incorrect min_qlen \"%s\"", optarg);
                goto view_end;
            }
            settings.count_rf |= SAM_SEQ;
            break;
        case 'c': settings.is_count = 1; break;
        case LONGOPT('c'): settings.fn_counts = optarg; break;
        case 'S': break;
        case 'b': out_format = "b"; break;
        case 'C': out_format = "c"; break;
        case 't': settings.fn_fai = strdup(optarg); break;
        case 'h': is_header = 1; break;
        case 'H': is_header_only = 1; break;
        case LONGOPT('H'): is_header = is_header_only = 0; break;
        case 'o': settings.fn_out = strdup(optarg); break;
        case 'U': settings.fn_un_out = strdup(optarg); break;
        case 'X': has_index_file = 1; break;
        case 'f':
            tmp_flag = bam_str2flag(optarg);

            if (tmp_flag < 0) {
                print_error("view", "Unknown flag '%s'", optarg);
                return 1;
            }

            settings.flag_on |= tmp_flag;
            settings.count_rf |= SAM_FLAG | SAM_RNEXT;
            break;
        case 'F':
            tmp_flag = bam_str2flag(optarg);

            if (tmp_flag < 0) {
                print_error("view", "Unknown flag '%s'", optarg);
                return 1;
            }

            settings.flag_off |= tmp_flag;
            settings.count_rf |= SAM_FLAG | SAM_RNEXT;
            break;
        case LONGOPT('g'):
            tmp_flag = bam_str2flag(optarg);

            if (tmp_flag < 0) {
                print_error("view", "Unknown flag '%s'", optarg);
                return 1;
            }

            settings.flag_anyon |= tmp_flag;
            settings.count_rf |= SAM_FLAG | SAM_RNEXT;
            break;
        case 'G':
            tmp_flag = bam_str2flag(optarg);

            if (tmp_flag < 0) {
                print_error("view", "Unknown flag '%s'", optarg);
                return 1;
            }

            settings.flag_alloff |= tmp_flag;
            settings.count_rf |= SAM_FLAG | SAM_RNEXT;
            break;
        case 'q':
            if (!parse_int_value(optarg, &settings.min_mapQ)) {
                print_error("view", "Incorrect min_mapQ \"%s\"", optarg);
                goto view_end;
            }
            settings.count_rf |= SAM_MAPQ;
            break;
        case 'u': compress_level = 0; break;
        case '1': compress_level = 1; break;
        case 'l':
            settings.library = strdup(optarg);
            settings.count_rf |= SAM_RGAUX;
            break;
        case 'p': settings.unmap = 1; break;
        case 'P': settings.fetch_pairs = 1; settings.multi_region = 1; break;
        case 'z':
            if ((settings.sanitize = bam_sanitize_options(optarg)) < 0) {
                ret = 1;
                goto view_end;
            }
            break;
        case LONGOPT('L'):
            settings.multi_region = 1;
            // fall through
        case 'L':
            if ((settings.bed = bed_read(optarg)) == NULL) {
                print_error_errno("view", "Could not read file \"%s\"", optarg);
                ret = 1;
                goto view_end;
            }
            settings.count_rf |= SAM_POS | SAM_RNAME | SAM_CIGAR;
            break;
        case 'r':
            if (add_read_group_single("view", &settings, optarg) != 0) {
                ret = 1;
                goto view_end;
            }
            settings.count_rf |= SAM_RGAUX;
            break;
        case 'R':
            if (add_read_groups_file("view", &settings, optarg) != 0) {
                ret = 1;
                goto view_end;
            }
            settings.count_rf |= SAM_RGAUX;
            break;
        case 'n': settings.exclude_no_rg = 1; break;
        case 'N':
            if (add_read_names_file("view", &settings, optarg) != 0) {
                ret = 1;
                goto view_end;
            }
            settings.count_rf |= SAM_QNAME;
            break;

        case 'd':
            if (strlen(optarg) < 2 || (strlen(optarg) > 2 && optarg[2] != ':')) {
                print_error("view", "Invalid \"tag:value\" option: \"%s\"", optarg);
                ret = 1;
                goto view_end;
            }

            if (settings.tag) {
                if (settings.tag[0] != optarg[0] || settings.tag[1] != optarg[1]) {
                    print_error("view", "Different tag \"%s\" was specified before: \"%s\"", settings.tag, optarg);
                    ret = 1;
                    goto view_end;
                }
            } else {
                if (!(settings.tag = calloc(3, 1))) {
                    print_error("view", "Could not allocate memory for tag: \"%s\"", optarg);
                    ret = 1;
                    goto view_end;
                }
                memcpy(settings.tag, optarg, 2);
            }

            if (strlen(optarg) > 3 && add_tag_value_single("view", &settings, optarg+3) != 0) {
                print_error("view", "Could not add tag:value \"%s\"", optarg);
                ret = 1;
                goto view_end;
            }
            // Some tag filtering affects other fields
            if (memcmp(settings.tag, "NM", 2) == 0 ||
                memcmp(settings.tag, "MD", 2) == 0)
                settings.count_rf |= SAM_AUX | SAM_SEQ;
            else if (memcmp(settings.tag, "RG", 2) == 0)
                settings.count_rf |= SAM_RGAUX;
            else
                settings.count_rf |= SAM_AUX;
            break;

        case 'D':
            // Allow ";" as delimiter besides ":" to support MinGW CLI POSIX
            // path translation as described at:
            // http://www.mingw.org/wiki/Posix_path_conversion
            if (strlen(optarg) < 4 || (optarg[2] != ':' && optarg[2] != ';')) {
                print_error("view", "Invalid \"tag:file\" option: \"%s\"", optarg);
                ret = 1;
                goto view_end;
            }

            if (settings.tag) {
                if (settings.tag[0] != optarg[0] || settings.tag[1] != optarg[1]) {
                    print_error("view", "Different tag \"%s\" was specified before: \"%s\"", settings.tag, optarg);
                    ret = 1;
                    goto view_end;
                }
            } else {
                if (!(settings.tag = calloc(3, 1))) {
                    print_error("view", "Could not allocate memory for tag: \"%s\"", optarg);
                    ret = 1;
                    goto view_end;
                }
                memcpy(settings.tag, optarg, 2);
            }

            if (add_tag_values_file("view", &settings, optarg+3) != 0) {
                ret = 1;
                goto view_end;
            }
            // Some tag filtering affects other fields
            if (memcmp(settings.tag, "NM", 2) == 0 ||
                memcmp(settings.tag, "MD", 2) == 0)
                settings.count_rf |= SAM_AUX | SAM_SEQ;
            else if (memcmp(settings.tag, "RG", 2) == 0)
                settings.count_rf |= SAM_RGAUX;
            else
                settings.count_rf |= SAM_AUX;
            break;

        case LONGOPT('?'):
            return usage(stdout, EXIT_SUCCESS, 1);
        case '?':
            if (optopt == '?') {  // '-?' appeared on command line
                return usage(stdout, EXIT_SUCCESS, 1);
            } else {
                if (optopt) { // Bad short option
                    print_error("view", "invalid option -- '%c'", optopt);
                } else { // Bad long option
                    // Do our best.  There is no good solution to finding
                    // out what the bad option was.
                    // See, e.g. https://stackoverflow.com/questions/2723888/where-does-getopt-long-store-an-unrecognized-option
                    if (optind > 0 && strncmp(argv[optind - 1], "--", 2) == 0) {
                        print_error("view", "unrecognised option '%s'",
                                    argv[optind - 1]);
                    }
                }
                return usage(stderr, EXIT_FAILURE, 0);
            }
        case 'B': settings.remove_B = 1; break;

        case 'M': settings.multi_region = 1; break;
        case LONGOPT('P'): no_pg = 1; break;
        case 'e':
            if (!(settings.filter = hts_filter_init(optarg))) {
                print_error("main_samview", "Couldn't initialise filter");
                return 1;
            }
            if (sam_bam_filter_plan_init(&settings.filter_plan, optarg) < 0) {
                print_error_errno("main_samview",
                                  "Couldn't initialise batch filter plan");
                return 1;
            }
            settings.count_rf = INT_MAX; // no way to know what we need
            break;
        case LONGOPT('r'):
            tmp_flag = bam_str2flag(optarg);

            if (tmp_flag < 0) {
                print_error("view", "Unknown flag '%s'", optarg);
                return 1;
            }

            settings.remove_flag |= tmp_flag;
            break;

        case LONGOPT('a'):
            tmp_flag = bam_str2flag(optarg);

            if (tmp_flag < 0) {
                print_error("view", "Unknown flag '%s'", optarg);
                return 1;
            }

            settings.add_flag |= tmp_flag;
            break;

        case 'x':
            if (*optarg == '^') {
                if (parse_aux_list(&settings.keep_tag, optarg+1, "main_samview")) {
                    aux_list_free(&settings);
                    return usage(stderr, EXIT_FAILURE, 0);
                }
            } else {
                if (parse_aux_list(&settings.remove_tag, optarg, "main_samview")) {
                    aux_list_free(&settings);
                    return usage(stderr, EXIT_FAILURE, 0);
                }
            }
            break;

        case LONGOPT('x'):
            if (parse_aux_list(&settings.keep_tag, optarg, "main_samview")) {
                aux_list_free(&settings);
                return usage(stderr, EXIT_FAILURE, 0);
            }
            break;

        default:
            if (parse_sam_global_opt(c, optarg, lopts, &ga) != 0)
                return usage(stderr, EXIT_FAILURE, 0);
            break;
        }
    }
    if (settings.is_count && settings.fetch_pairs)
    {
        print_error("view","The options -P and -c cannot be combined\n");
        return 1;
    }
    if (settings.fn_fai == 0 && ga.reference) settings.fn_fai = fai_path(ga.reference);
    if (is_header_only) is_header = 1;
    // File format auto-detection first
    if (settings.fn_out)    sam_open_mode(out_mode+1,    settings.fn_out,    NULL);
    if (settings.fn_un_out) sam_open_mode(out_un_mode+1, settings.fn_un_out, NULL);

    // -1 or -u without an explicit format (-b, -C) => check fn extensions
    if (!*out_format && compress_level >= 0) {
        if (compress_level == 0 &&
            (out_mode[strlen(out_mode)-1] == 'z' ||
             out_un_mode[strlen(out_un_mode)-1] == 'z'))
            // z, fz, Fz sanity check
            fprintf(stderr, "[view] Warning option -u ignored due to"
                    " filename suffix\n");

        // If known extension, use it, otherwise BAM
        if (!(out_mode[1] || is_sam(settings.fn_out)))
            out_mode[1] = 'b';

        if (!(out_un_mode[1] || is_sam(settings.fn_un_out)))
            out_un_mode[1] = 'b';
    } else if (*out_format) {
        out_mode[1] = out_un_mode[1] = *out_format;
    }

    if (compress_level >= 0) {
        char tmp[2];
        tmp[0] = compress_level + '0'; tmp[1] = '\0';
        strcat(out_mode, tmp);
        strcat(out_un_mode, tmp);
    }
    if (argc == optind && isatty(STDIN_FILENO)) {
        print_error("view", "No input provided or missing option argument.");
        return usage(stderr, EXIT_FAILURE, 0); // potential memory leak...
    }
    if (tag_value_plan_build(&settings.tag_value_plan, settings.tvhash) < 0) {
        print_error_errno("view", "failed to build tag-value filter plan");
        ret = 1;
        goto view_end;
    }

    if (settings.unmap && settings.fn_un_out) {
        print_error("view", "Options --unoutput and --unmap are mutually exclusive.");
        ret = 1;
        goto view_end;
    }

    settings.fn_in = (optind < argc)? argv[optind] : "-";
    if ((settings.in = sam_open_format(settings.fn_in, "r", &ga.in)) == 0) {
        print_error_errno("view", "failed to open \"%s\" for reading", settings.fn_in);
        ret = 1;
        goto view_end;
    }

    if (settings.fn_fai) {
        if (hts_set_fai_filename(settings.in, settings.fn_fai) != 0) {
            fprintf(stderr, "[main_samview] failed to use reference \"%s\".\n", settings.fn_fai);
            ret = 1;
            goto view_end;
        }
    }
    if ((settings.header = sam_hdr_read(settings.in)) == 0) {
        fprintf(stderr, "[main_samview] fail to read the header from \"%s\".\n", settings.fn_in);
        ret = 1;
        goto view_end;
    }
    if (settings.in->format.format == bam && settings.in->is_bgzf &&
        settings.in->fp.bgzf)
        input_start_voff = bgzf_tell(settings.in->fp.bgzf);
    if (!is_header_only && settings.in->format.format == bam &&
        sam_bam_prepare_batch_reader(settings.in) < 0) {
        print_error("view", "BAM batch reader is unavailable for file \"%s\"",
                    settings.fn_in);
        ret = 1;
        goto view_end;
    }
    if (build_library_rg_hash(&settings) < 0) {
        print_error("view", "failed to build library read-group lookup");
        ret = 1;
        goto view_end;
    }
    if (settings.rghash) {
        sam_hdr_remove_lines(settings.header, "RG", "ID", settings.rghash);
    }

    // Compute the subsampling seed and record the parameters in a @CO
    // header line.  In "auto" mode (the default), the seed is derived
    // from a hash of the input header so identical inputs produce the
    // same subsample, but serial re-subsampling of a file uses a
    // different seed at each step because the added @CO line (and
    // @PG line, if not suppressed) changes the header.
    if (settings.subsam_frac > 0.) {
        if (settings.subsam_seed_auto) {
            const char *header_text = sam_hdr_str(settings.header);
            if (header_text)
                settings.subsam_seed = __ac_FNV1a_hash_string(header_text);
        }

        kstring_t co = KS_INITIALIZE;
        if (ksprintf(&co, "Sub-sampled fraction=%g seed=%" PRIu32,
                     settings.subsam_frac, settings.subsam_seed) < 0
            || sam_hdr_add_line(settings.header, "CO", co.s, NULL) < 0) {
            print_error("view", "failed to add subsample @CO header line");
            ks_free(&co);
            ret = 1;
            goto view_end;
        }
        ks_free(&co);
    }
    if (settings.subsam_seed != 0) {
        // Scramble likely small user input (1, 2, ...) to a pseudo-random
        // value with more entropy and more bits set.
        srand(settings.subsam_seed);
        settings.subsam_seed = rand();
    }

    if (!settings.is_count) {
        if ((settings.out = sam_open_format(settings.fn_out? settings.fn_out : "-", out_mode, &ga.out)) == 0) {
            print_error_errno("view", "failed to open \"%s\" for writing", settings.fn_out? settings.fn_out : "standard output");
            ret = 1;
            goto view_end;
        }
        if (settings.fn_fai) {
            if (hts_set_fai_filename(settings.out, settings.fn_fai) != 0) {
                fprintf(stderr, "[main_samview] failed to use reference \"%s\".\n", settings.fn_fai);
                ret = 1;
                goto view_end;
            }
        }
        autoflush_if_stdout(settings.out, settings.fn_out);

        if (!no_pg) {
            if (!(arg_list = stringify_argv(argc+1, argv-1))) {
                print_error("view", "failed to create arg_list");
                ret = 1;
                goto view_end;
            }
            if (sam_hdr_add_pg(settings.header, "samtools",
                                         "VN", samtools_version(),
                                         arg_list ? "CL": NULL,
                                         arg_list ? arg_list : NULL,
                                         NULL)) {
                print_error("view", "failed to add PG line to the header");
                ret = 1;
                goto view_end;
            }
        }

        if (ga.write_index || is_header ||
            out_mode[1] == 'b' || out_mode[1] == 'c' ||
            (ga.out.format != sam && ga.out.format != unknown_format))  {
            if (sam_hdr_write(settings.out, settings.header) != 0) {
                fprintf(stderr, "[main_samview] failed to write the SAM header\n");
                ret = 1;
                goto view_end;
            }
        }
        if (ga.write_index) {
            if (!(settings.fn_out_idx = auto_index(settings.out, settings.fn_out, settings.header))) {
                ret = 1;
                goto view_end;
            }
        }

        if (settings.fn_un_out) {
            if ((settings.un_out = sam_open_format(settings.fn_un_out, out_un_mode, &ga.out)) == 0) {
                print_error_errno("view", "failed to open \"%s\" for writing", settings.fn_un_out);
                ret = 1;
                goto view_end;
            }
            if (settings.fn_fai) {
                if (hts_set_fai_filename(settings.un_out, settings.fn_fai) != 0) {
                    fprintf(stderr, "[main_samview] failed to use reference \"%s\".\n", settings.fn_fai);
                    ret = 1;
                    goto view_end;
                }
            }
            autoflush_if_stdout(settings.un_out, settings.fn_un_out);
            if (ga.write_index || is_header ||
                out_un_mode[1] == 'b' || out_un_mode[1] == 'c' ||
                (ga.out.format != sam && ga.out.format != unknown_format))  {
                if (sam_hdr_write(settings.un_out, settings.header) != 0) {
                    fprintf(stderr, "[main_samview] failed to write the SAM header\n");
                    ret = 1;
                    goto view_end;
                }
            }
            if (ga.write_index) {
                if (!(settings.fn_un_out_idx = auto_index(settings.un_out, settings.fn_un_out, settings.header))) {
                    ret = 1;
                    goto view_end;
                }
            }
        }
    }
    else {
        if (settings.fn_out) {
            fp_out = fopen(settings.fn_out, "w");
            if (fp_out == NULL) {
                print_error_errno("view", "can't create \"%s\"", settings.fn_out);
                ret = EXIT_FAILURE;
                goto view_end;
            }
        }
        settings.unmap = 0;  // Not valid in counting mode
    }

    if (ga.nthreads > 0) {
        if (!(p.pool = hts_tpool_init(ga.nthreads))) {
            fprintf(stderr, "Error creating thread pool\n");
            ret = 1;
            goto view_end;
        }
        // The BAM batch reader must see -@ through HTSlib's deferred-thread
        // path.  Preparing above installs that marker; setting the pool here
        // converts it into the batch reader's threaded input configuration.
        hts_set_opt(settings.in,  HTS_OPT_THREAD_POOL, &p);
    }

    // The all-pass raw BGZF block copier requires plain, non-threaded output
    // state.  Keep this before installing the output thread pool; general
    // batch streaming below still gets threaded output.
    if (!is_header_only && input_start_voff > 0 &&
        raw_block_copy_eligible(&settings, &ga, argc, optind,
                                has_index_file)) {
        int raw_copy_ret =
            validate_then_raw_block_copy(&settings, input_start_voff);
        if (raw_copy_ret == 0)
            goto view_end;
        if (raw_copy_ret != -2) {
            print_error_errno("view", "raw BAM block copy failed for \"%s\"",
                              settings.fn_in);
            ret = 1;
            goto view_end;
        }
    }

    if (p.pool && settings.out)
        hts_set_opt(settings.out, HTS_OPT_THREAD_POOL, &p);
    if (is_header_only) goto view_end; // no need to print alignments


    // Initialize BAM/CRAM index
    char **regs = NULL;
    int nregs = 0;
    if ( has_index_file && optind <= argc - 2 ) {
        regs = optind < argc-2 ? &argv[optind+2] : NULL;
        nregs = argc - optind - 2;
        settings.fn_idx_in = argv[optind+1];
    } else if (!has_index_file && optind < argc - 1 ) {
        regs = &argv[optind+1];
        nregs = argc - optind - 1;
    } else if ( has_index_file && argc-optind < 2) {
        print_error("view", "Incorrect number of arguments for -X option. Aborting.");
        return 1;
    }
    if (regs)
        settings.count_rf |= SAM_POS | SAM_RNAME | SAM_CIGAR;

    if (settings.bed && !settings.multi_region && !settings.fetch_pairs &&
        !settings.fn_idx_in && nregs == 0) {
        int auto_index_filter_bed = 0;
        int auto_index_status = samtools_region_plan_try_bed_auto_index(
            settings.in, settings.out, settings.header, settings.bed,
            settings.fn_in, settings.is_count && !settings.fn_counts,
            settings.un_out != NULL, settings.unmap, &settings.hts_idx,
            &auto_index_filter_bed);

        if (auto_index_status < 0) {
            print_error("view", "could not prepare BED region plan");
            ret = 1;
            goto view_end;
        }
        if (settings.hts_idx) {
            settings.multi_region = 1;
            settings.multi_region_filter_bed = auto_index_filter_bed;
        }
    }

    if ( settings.fn_idx_in || nregs || settings.multi_region )
    {
        if (!settings.hts_idx)
            settings.hts_idx = settings.fn_idx_in ? sam_index_load2(settings.in, settings.fn_in, settings.fn_idx_in) : sam_index_load(settings.in, settings.fn_in);
        if ( !settings.hts_idx )
        {
            print_error("view", "Random alignment retrieval only works for indexed SAM.gz, BAM or CRAM files.");
            return 1;
        }
    }

    if (settings.is_count)
        // Won't fail, but also wouldn't matter if it did
        hts_set_opt(settings.in, CRAM_OPT_REQUIRED_FIELDS, settings.count_rf);

    if ( settings.fetch_pairs )
    {
        hts_itr_multi_t *iter = multi_region_init(&settings, regs, nregs);
        ret = iter ? fetch_pairs_collect_mates(&settings, iter) : 1;
        if (ret) goto view_end;
    }
    else if ( settings.multi_region )
    {
        hts_itr_multi_t *iter = multi_region_init(&settings, regs, nregs);
        ret = iter ? multi_region_view(&settings, iter) : 1;
        if (ret) goto view_end;
    }
    else if ( !settings.hts_idx || optind+1 >= argc-has_index_file ) {
        // stream through the entire file
        ret = stream_view(&settings);
        if (ret) goto view_end;
    } else {   // retrieve alignments in specified regions
        int i;
        for (i = (has_index_file)? optind+2 : optind+1; i < argc; ++i) {
            hts_itr_t *iter = sam_itr_querys(settings.hts_idx, settings.header, argv[i]); // parse a region in the format like `chr2:100-200'
            if (iter == NULL) { // region invalid or reference name not found
                fprintf(stderr, "[main_samview] region \"%s\" specifies an invalid region or unknown reference. Continue anyway.\n", argv[i]);
                continue;
            }
            // fetch alignments
            ret = multi_region_view(&settings, iter);
            if (ret) goto view_end;
        }
    }

    if (ga.write_index) {
        if (sam_idx_save(settings.out) < 0) {
            print_error_errno("view", "writing index failed");
            ret = 1;
        }
        if (settings.un_out && sam_idx_save(settings.un_out) < 0) {
            print_error_errno("view", "writing index failed");
            ret = 1;
        }
    }

view_end:
    if ( settings.hts_idx ) hts_idx_destroy(settings.hts_idx);

    if (settings.is_count && ret == 0) {
        if (fprintf(settings.fn_out? fp_out : stdout, "%" PRId64 "\n", settings.count) < 0) {
            if (settings.fn_out) print_error_errno("view", "writing to \"%s\" failed", settings.fn_out);
            else print_error_errno("view", "writing to standard output failed");
            ret = EXIT_FAILURE;
        }
    }

    if (settings.fn_counts && ret == 0) {
        if (write_counts_to_file(&settings) < 0)
            ret = EXIT_FAILURE;
    }

    // close files, free and return
    if (settings.in) check_sam_close("view", settings.in, settings.fn_in, "standard input", &ret);
    if (settings.out) check_sam_close("view", settings.out, settings.fn_out, "standard output", &ret);
    if (settings.un_out) check_sam_close("view", settings.un_out, settings.fn_un_out, "file", &ret);
    if (fp_out) fclose(fp_out);

    free(settings.fn_fai); free(settings.fn_out); free(settings.library);  free(settings.fn_un_out);
    sam_global_args_free(&ga);
    if ( settings.header ) sam_hdr_destroy(settings.header);
    if (settings.bed) bed_destroy(settings.bed);
    strhash_destroy_free_keys(settings.rghash);
    strhash_destroy_free_keys(settings.rnhash);
    strhash_destroy_free_keys(settings.tvhash);
    strhash_destroy_free_keys(settings.library_rghash);
    free(settings.batch_ranges);

    if (settings.remove_aux_len) {
        free(settings.remove_aux);
    }
    if (settings.tag) {
        free(settings.tag);
    }
    tag_value_plan_destroy(&settings.tag_value_plan);
    if (settings.filter)
        hts_filter_free(settings.filter);
    sam_bam_filter_plan_destroy(&settings.filter_plan);

    if (p.pool)
        hts_tpool_destroy(p.pool);

    if (settings.fn_out_idx)
        free(settings.fn_out_idx);
    if (settings.fn_un_out_idx)
        free(settings.fn_un_out_idx);
    free(arg_list);

    aux_list_free(&settings);

    return ret;
}

static int usage(FILE *fp, int exit_status, int is_long_help)
{
    fprintf(fp,
"\n"
"Usage: samtools view [options] <in.bam>|<in.sam>|<in.cram> [region ...]\n"
"\n"

"Output options:\n"
"  -b, --bam                  Output BAM\n"
"  -C, --cram                 Output CRAM (requires -T)\n"
"  -1, --fast                 Use fast BAM compression (and default to --bam)\n"
"  -u, --uncompressed         Uncompressed BAM output (and default to --bam)\n"
"  -h, --with-header          Include header in SAM output\n"
"  -H, --header-only          Print SAM header only (no alignments)\n"
"      --no-header            Print SAM alignment records only [default]\n"
"  -c, --count                Print only the count of matching records\n"
"      --save-counts FILE     Write counts of passed/failed records to FILE\n"
"  -o, --output FILE          Write output to FILE [standard output]\n"
"  -U, --unoutput FILE, --output-unselected FILE\n"
"                             Output reads not selected by filters to FILE\n"
"  -p, --unmap                Set flag to UNMAP on reads not selected\n"
"                             then write to output file.\n"
"  -P, --fetch-pairs          Retrieve complete pairs even when outside of region\n"
"\n"
"Input options:\n"
"  -t, --fai-reference FILE   FILE listing reference names and lengths\n"
"  -M, --use-index            Use index and multi-region iterator for regions\n"
"      --region[s]-file FILE  Use index to include only reads overlapping FILE\n"
"  -X, --customized-index     Expect extra index file argument after <in.bam>\n"
"\n"
"Filtering options (Only include in output reads that...):\n"
"  -L, --target[s]-file FILE  ...overlap (BED) regions in FILE\n"
"  -N, --qname-file [^]FILE   ...whose read name is listed in FILE (\"^\" negates)\n"
"  -r, --read-group STR       ...are in read group STR or in no read group\n"
"  -R, --read-group-file [^]FILE\n"
"                             ...are in a read group listed in FILE or in none\n"
"  -n, --exclude-no-read_group\n"
"                             ...have a read group, exclude those that have not\n"
"  -d, --tag STR1[:STR2]      ...have a tag STR1 (with associated value STR2)\n"
"  -D, --tag-file STR:FILE    ...have a tag STR whose value is listed in FILE\n"
"  -q, --min-MQ INT           ...have mapping quality >= INT\n"
"  -l, --library STR          ...are in library STR\n"
"  -m, --min-qlen INT         ...cover >= INT query bases (as measured via CIGAR)\n"
"  -e, --expr STR             ...match the filter expression STR\n"
"  -f, --require-flags FLAG   ...have all of the FLAGs present\n"             //   F&x == x
"  -F, --excl[ude]-flags FLAG ...have none of the FLAGs present\n"            //   F&x == 0
"      --rf, --incl-flags, --include-flags FLAG\n"
"                             ...have some of the FLAGs present\n"
"  -G FLAG                    EXCLUDE reads with all of the FLAGs present\n"  // !(F&x == x)  TODO long option
"      --subsample FLOAT      Keep only FLOAT fraction of templates/read pairs\n"
"      --subsample-seed INT|auto\n"
"                             Seed used to influence WHICH reads are kept in\n"
"                             subsampling.  \"auto\" derives the seed from a\n"
"                             hash of the input header [auto]\n"
"  -s INT.FRAC                Same as --subsample 0.FRAC --subsample-seed INT\n"
"                             (INT may be \"auto\")\n"
"\n"
"Processing options:\n"
"      --add-flags FLAG       Add FLAGs to reads\n"
"      --remove-flags FLAG    Remove FLAGs from reads\n"
"  -x, --remove-tag STR\n"
"               Comma-separated read tags to strip (repeatable) [null]\n"
"      --keep-tag STR\n"
"               Comma-separated read tags to preserve (repeatable) [null].\n"
"               Equivalent to \"-x ^STR\"\n"
"  -B, --remove-B             Collapse the backward CIGAR operation\n"
"  -z, --sanitize FLAGS       Perform sanitity checking and fixing on records.\n"
"                             FLAGS is comma separated (see manual). [off]\n"
"\n"
"General options:\n"
"  -?, --help   Print long help, including note about region specification\n"
"  -S           Ignored (input format is auto-detected)\n"
"      --no-PG  Do not add a PG line\n");

    sam_global_opt_help(fp, "-.O.T@..");
    fprintf(fp, "\n");

    if (is_long_help)
        fprintf(fp,
"Notes:\n"
"\n"
"1. This command now auto-detects the input format (BAM/CRAM/SAM).\n"
"   Further control over the CRAM format can be specified by using the\n"
"   --output-fmt-option, e.g. to specify the number of sequences per slice\n"
"   and to use avoid reference based compression:\n"
"\n"
"\tsamtools view -C --output-fmt-option seqs_per_slice=5000 \\\n"
"\t   --output-fmt-option no_ref -o out.cram in.bam\n"
"\n"
"   Options can also be specified as a comma separated list within the\n"
"   --output-fmt value too.  For example this is equivalent to the above\n"
"\n"
"\tsamtools view --output-fmt cram,seqs_per_slice=5000,no_ref \\\n"
"\t   -o out.cram in.bam\n"
"\n"
"2. The file supplied with `-t' is SPACE/TAB delimited with the first\n"
"   two fields of each line consisting of the reference name and the\n"
"   corresponding sequence length. The `.fai' file generated by \n"
"   `samtools faidx' is suitable for use as this file. This may be an\n"
"   empty file if reads are unaligned.\n"
"\n"
"3. SAM->BAM conversion:  samtools view -bT ref.fa in.sam.gz\n"
"\n"
"4. BAM->SAM conversion:  samtools view -h in.bam\n"
"\n"
"5. A region should be presented in one of the following formats:\n"
"   `chr1', `chr2:1,000' and `chr3:1000-2,000'. When a region is\n"
"   specified, the input alignment file must be a sorted and indexed\n"
"   alignment (BAM/CRAM) file.\n"
"\n"
"6. Option `-u' is preferred over `-b' when the output is piped to\n"
"   another samtools command.\n"
"\n"
"7. Option `-M`/`--use-index` causes overlaps with `-L` BED file regions and\n"
"   command-line region arguments to be computed using the multi-region iterator\n"
"   and an index. This increases speed, omits duplicates, and outputs the reads\n"
"   as they are ordered in the input SAM/BAM/CRAM file.\n"
"\n"
"8. Options `-L`/`--target[s]-file` and `--region[s]-file` may not be used\n"
"   together. `--region[s]-file FILE` is simply equivalent to `-M -L FILE`,\n"
"   so using both causes one of the specified BED files to be ignored.\n"
"\n");

    return exit_status;
}

static int head_usage(FILE *fp, int exit_status)
{
    fprintf(fp,
"Usage: samtools head [OPTION]... [FILE]\n"
"Options:\n"
"  -h, --headers INT   Display INT header lines [all]\n"
"  -n, --records INT   Display INT alignment record lines [none]\n"
);
    sam_global_opt_help(fp, "-.--T@-.");
    return exit_status;
}

int main_head(int argc, char *argv[])
{
    static const struct option lopts[] = {
        SAM_OPT_GLOBAL_OPTIONS('-', 0, '-', '-', 'T', '@'),
        { "headers", required_argument, NULL, 'h' },
        { "records", required_argument, NULL, 'n' },
        { NULL, 0, NULL, 0 }
    };
    sam_global_args ga = SAM_GLOBAL_ARGS_INIT;

    int all_headers = 1;
    uint64_t nheaders = 0;
    uint64_t nrecords = 0;

    int c, nargs;
    while ((c = getopt_long(argc, argv, "h:n:T:@:", lopts, NULL)) >= 0)
        switch (c) {
        case 'h': all_headers = 0; nheaders = strtoull(optarg, NULL, 0); break;
        case 'n': nrecords = strtoull(optarg, NULL, 0); break;
        default:
            if (parse_sam_global_opt(c, optarg, lopts, &ga) == 0) break;
            /* else fall-through */
        case '?':
            return head_usage(stderr, EXIT_FAILURE);
        }

    nargs = argc - optind;
    if (nargs == 0 && isatty(STDIN_FILENO))
        return head_usage(stdout, EXIT_SUCCESS);
    else if (nargs > 1)
        return head_usage(stderr, EXIT_FAILURE);

    samFile *fp = NULL;
    sam_hdr_t *hdr = NULL;
    kstring_t str = KS_INITIALIZE;
    bam1_t *b = NULL;

    const char *fname = (nargs == 1)? argv[optind] : "-";
    fp = sam_open_format(fname, "r", &ga.in);
    if (fp == NULL) {
        if (strcmp(fname, "-") != 0)
            print_error_errno("head", "failed to open \"%s\" for reading", fname);
        else
            print_error_errno("head", "failed to open standard input for reading");
        goto err;
    }

    if (ga.nthreads > 0) hts_set_threads(fp, ga.nthreads);

    hdr = sam_hdr_read(fp);
    if (hdr == NULL) {
        if (strcmp(fname, "-") != 0)
            print_error("head", "failed to read the header from \"%s\"", fname);
        else
            print_error("head", "failed to read the header");
        goto err;
    }

    if (all_headers) {
        fputs(sam_hdr_str(hdr), stdout);
    }
    else if (nheaders > 0) {
        const char *text = sam_hdr_str(hdr);
        const char *lim = text;
        uint64_t n;
        for (n = 0; n < nheaders; n++) {
            lim = strchr(lim, '\n');
            if (lim) lim++;
            else break;
        }
        if (lim) fwrite(text, lim - text, 1, stdout);
        else fputs(text, stdout);
    }

    if (nrecords > 0) {
        b = bam_init1();
        uint64_t n;
        int r = 0;
        for (n = 0; n < nrecords && (r = sam_read1(fp, hdr, b)) >= 0; n++) {
            if (sam_format1(hdr, b, &str) < 0) {
                print_error_errno("head", "couldn't format record");
                goto err;
            }
            puts(ks_str(&str));
        }
        if (r < -1) {
            print_error("head", "\"%s\" is truncated", fname);
            goto err;
        }
        bam_destroy1(b);
        ks_free(&str);
    }

    sam_hdr_destroy(hdr);
    sam_close(fp);
    sam_global_args_free(&ga);

    return EXIT_SUCCESS;

err:
    if (fp) sam_close(fp);
    sam_hdr_destroy(hdr);
    bam_destroy1(b);
    ks_free(&str);
    sam_global_args_free(&ga);
    return EXIT_FAILURE;
}
