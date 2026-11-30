/*
 * Minimal self-contained htslib test helper for Rovaca regression & benchmark tests.
 * Subcommands:
 *   hts_helper faidx <ref.fa>
 *   hts_helper sam2bam <in_sorted.sam> <out.bam> [--csi]
 *   hts_helper sam2cram <in_sorted.sam> <out.cram> <ref.fa>
 *   hts_helper vcf2bgz <in.vcf> <out.vcf.gz>
 *   hts_helper query <in.vcf.gz> <region>
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "htslib/sam.h"
#include "htslib/vcf.h"
#include "htslib/faidx.h"
#include "htslib/tbx.h"
#include "htslib/bgzf.h"
#include "htslib/kstring.h"

static int cmd_faidx(const char *fa) {
    if (fai_build(fa) != 0) {
        fprintf(stderr, "fai_build failed for %s\n", fa);
        return 1;
    }
    return 0;
}

static int cmd_sam2bam(const char *in_sam, const char *out_bam, int use_csi) {
    samFile *in = sam_open(in_sam, "r");
    if (!in) { fprintf(stderr, "cannot open %s\n", in_sam); return 1; }
    sam_hdr_t *hdr = sam_hdr_read(in);
    if (!hdr) { fprintf(stderr, "cannot read header %s\n", in_sam); return 1; }
    samFile *out = sam_open(out_bam, "wb");
    if (!out) { fprintf(stderr, "cannot open %s\n", out_bam); return 1; }
    if (sam_hdr_write(out, hdr) < 0) { fprintf(stderr, "sam_hdr_write failed\n"); return 1; }
    bam1_t *b = bam_init1();
    int r;
    while ((r = sam_read1(in, hdr, b)) >= 0) {
        if (sam_write1(out, hdr, b) < 0) { fprintf(stderr, "sam_write1 failed\n"); return 1; }
    }
    bam_destroy1(b);
    sam_hdr_destroy(hdr);
    sam_close(in);
    if (sam_close(out) != 0) { fprintf(stderr, "sam_close failed\n"); return 1; }
    if (sam_index_build(out_bam, use_csi ? 14 : 0) != 0) {
        fprintf(stderr, "sam_index_build failed for %s\n", out_bam);
        return 1;
    }
    return 0;
}

static int cmd_sam2cram(const char *in_sam, const char *out_cram, const char *ref_fa) {
    samFile *in = sam_open(in_sam, "r");
    if (!in) { fprintf(stderr, "cannot open %s\n", in_sam); return 1; }
    sam_hdr_t *hdr = sam_hdr_read(in);
    if (!hdr) { fprintf(stderr, "cannot read header %s\n", in_sam); return 1; }
    samFile *out = sam_open(out_cram, "wc");
    if (!out) { fprintf(stderr, "cannot open %s\n", out_cram); return 1; }
    if (hts_set_fai_filename(out, ref_fa) != 0) { fprintf(stderr, "hts_set_fai_filename failed\n"); return 1; }
    if (sam_hdr_write(out, hdr) < 0) { fprintf(stderr, "sam_hdr_write failed\n"); return 1; }
    bam1_t *b = bam_init1();
    int r;
    while ((r = sam_read1(in, hdr, b)) >= 0) {
        if (sam_write1(out, hdr, b) < 0) { fprintf(stderr, "sam_write1 failed\n"); return 1; }
    }
    bam_destroy1(b);
    sam_hdr_destroy(hdr);
    sam_close(in);
    if (sam_close(out) != 0) { fprintf(stderr, "sam_close failed\n"); return 1; }
    if (sam_index_build(out_cram, 0) != 0) {
        fprintf(stderr, "sam_index_build failed for %s\n", out_cram);
        return 1;
    }
    return 0;
}

static int cmd_vcf2bgz(const char *in_vcf, const char *out_gz) {
    FILE *fp = fopen(in_vcf, "rb");
    if (!fp) { fprintf(stderr, "cannot open %s\n", in_vcf); return 1; }
    BGZF *bgz = bgzf_open(out_gz, "w");
    if (!bgz) { fclose(fp); fprintf(stderr, "cannot open %s\n", out_gz); return 1; }
    char buf[65536];
    size_t n;
    while ((n = fread(buf, 1, sizeof(buf), fp)) > 0) {
        if (bgzf_write(bgz, buf, n) < 0) { fprintf(stderr, "bgzf_write failed\n"); return 1; }
    }
    fclose(fp);
    if (bgzf_close(bgz) != 0) { fprintf(stderr, "bgzf_close failed\n"); return 1; }
    if (tbx_index_build(out_gz, 0, &tbx_conf_vcf) != 0) {
        fprintf(stderr, "tbx_index_build failed for %s\n", out_gz);
        return 1;
    }
    return 0;
}

static int cmd_query(const char *vcf_gz, const char *region) {
    htsFile *fp = hts_open(vcf_gz, "r");
    if (!fp) { fprintf(stderr, "cannot open %s\n", vcf_gz); return 1; }
    tbx_t *tbx = tbx_index_load3(vcf_gz, NULL, 0);
    if (!tbx) { fprintf(stderr, "tbx_index_load3 failed for %s\n", vcf_gz); hts_close(fp); return 1; }
    hts_itr_t *itr = tbx_itr_querys(tbx, region);
    if (!itr) { fprintf(stderr, "tbx_itr_querys failed for %s\n", region); tbx_destroy(tbx); hts_close(fp); return 1; }
    kstring_t s = {0, 0, NULL};
    while (tbx_itr_next(fp, tbx, itr, &s) >= 0) {
        fwrite(s.s, 1, s.l, stdout);
        fputc('\n', stdout);
    }
    free(s.s);
    hts_itr_destroy(itr);
    tbx_destroy(tbx);
    hts_close(fp);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <faidx|sam2bam|sam2cram|vcf2bgz|query> ...\n", argv[0]);
        return 1;
    }
    if (strcmp(argv[1], "faidx") == 0) {
        return cmd_faidx(argv[2]);
    } else if (strcmp(argv[1], "sam2bam") == 0 && argc >= 4) {
        int csi = (argc >= 5 && strcmp(argv[4], "--csi") == 0);
        return cmd_sam2bam(argv[2], argv[3], csi);
    } else if (strcmp(argv[1], "sam2cram") == 0 && argc >= 5) {
        return cmd_sam2cram(argv[2], argv[3], argv[4]);
    } else if (strcmp(argv[1], "vcf2bgz") == 0 && argc >= 4) {
        return cmd_vcf2bgz(argv[2], argv[3]);
    } else if (strcmp(argv[1], "query") == 0 && argc >= 4) {
        return cmd_query(argv[2], argv[3]);
    }
    fprintf(stderr, "Invalid arguments\n");
    return 1;
}
