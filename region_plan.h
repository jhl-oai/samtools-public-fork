/*  region_plan.h -- private normalized region query helpers.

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

#ifndef REGION_PLAN_H
#define REGION_PLAN_H

#include "htslib/sam.h"

#define REGION_PLAN_MERGE_QUERY        1u
#define REGION_PLAN_EXACT_BED_FILTER   2u

typedef struct samtools_region_plan_t {
    void *bed;
    int filter_state;
    unsigned flags;
} samtools_region_plan_t;

void samtools_region_plan_init(samtools_region_plan_t *plan, void *bed,
                               int filter_state, unsigned flags);
int samtools_region_plan_build_reglist(const samtools_region_plan_t *plan,
                                       hts_reglist_t **reglist, int *n_reg);
int samtools_region_plan_header_is_coordinate(sam_hdr_t *h);

int samtools_region_plan_try_bed_auto_index(samFile *in, samFile *out,
                                            sam_hdr_t *header, void *bed,
                                            const char *fn_in,
                                            int count_only,
                                            int has_unselected_out,
                                            int unmap,
                                            hts_idx_t **idx_out,
                                            int *exact_bed_filter);

#endif
