/*  region_plan.c -- private normalized region query helpers.

    Copyright (C) 2026 Genome Research Ltd.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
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
#include <sys/stat.h>

#include "htslib/kstring.h"

#include "bedidx.h"
#include "region_plan.h"
#include "sam_internal.h"

void samtools_region_plan_init(samtools_region_plan_t *plan, void *bed,
                               int filter_state, unsigned flags)
{
    plan->bed = bed;
    plan->filter_state = filter_state;
    plan->flags = flags;
}

int samtools_region_plan_build_reglist(const samtools_region_plan_t *plan,
                                       hts_reglist_t **reglist, int *n_reg)
{
    hts_reglist_t *base = NULL;

    if (!plan || !reglist || !n_reg)
        return -1;

    base = bed_reglist(plan->bed, plan->filter_state, n_reg);
    if (!base)
        return -1;

    if (plan->flags & REGION_PLAN_MERGE_QUERY) {
        hts_reglist_t *merged;
        int merged_count = 0;

        merged = sam_reglist_dup_merged(base, *n_reg, &merged_count);
        hts_reglist_free(base, *n_reg);
        if (!merged)
            return -1;
        *reglist = merged;
        *n_reg = merged_count;
        return 0;
    }

    *reglist = base;
    return 0;
}

int samtools_region_plan_header_is_coordinate(sam_hdr_t *h)
{
    kstring_t so = KS_INITIALIZE;
    int is_coordinate = sam_hdr_find_tag_hd(h, "SO", &so) == 0 &&
                        so.s && strcmp(so.s, "coordinate") == 0;

    free(so.s);
    return is_coordinate;
}

int samtools_region_plan_try_bed_auto_index(samFile *in, samFile *out,
                                            sam_hdr_t *header, void *bed,
                                            const char *fn_in,
                                            int count_only,
                                            int has_unselected_out,
                                            int unmap,
                                            hts_idx_t **idx_out,
                                            int *exact_bed_filter)
{
    struct stat st;
    int use_index = 0;

    if (!idx_out || !exact_bed_filter)
        return -1;
    *idx_out = NULL;
    *exact_bed_filter = 0;

    if (!bed || !in || in->format.format != bam ||
        !fn_in || strcmp(fn_in, "-") == 0)
        return 0;

    if (bed_is_empty(bed) || bed_has_special_ref_names(bed))
        return 0;

    if (count_only) {
        use_index = 1;
        *exact_bed_filter = 1;
    } else if (out && out->format.format == bam &&
        !has_unselected_out && !unmap &&
        samtools_region_plan_header_is_coordinate(header)) {
        use_index = 1;
        *exact_bed_filter = 1;
    }
    if (!use_index)
        return 0;

    if (stat(fn_in, &st) != 0 || !S_ISREG(st.st_mode))
        return 0;

    *idx_out = sam_index_load3(in, fn_in, NULL, HTS_IDX_SILENT_FAIL);
    return *idx_out ? 1 : 0;
}
