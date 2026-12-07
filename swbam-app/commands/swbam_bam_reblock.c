#include "swbam_bam_reblock.h"

#include <htslib/bgzf.h>
#include <htslib/hfile.h>
#include <htslib/sam.h>

#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

int swbam_reblock_bam(const char *input, const char *output)
{
    BGZF *in = NULL, *out = NULL;
    sam_hdr_t *header = NULL;
    bam1_t *record = NULL;
    char *tmp = NULL;
    int tmp_created = 0, result = 1;
    uint64_t count = 0;
    struct stat st;

    if (!input || !output || !*input || !*output || strcmp(input, "-") == 0 ||
        strcmp(output, "-") == 0) {
        fprintf(stderr, "Reblocking requires an input file and a new output file.\n");
        return 1;
    }
    if (lstat(output, &st) == 0) {
        fprintf(stderr, "Output already exists: %s\n", output);
        return 1;
    }
    if (errno != ENOENT) {
        perror(output);
        return 1;
    }
    if (stat(input, &st) < 0) {
        perror(input);
        return 1;
    }
    if (!S_ISREG(st.st_mode)) {
        fprintf(stderr, "Input must be a regular BAM file: %s\n", input);
        return 1;
    }
    in = bgzf_open(input, "r");
    if (!in) {
        perror(input);
        goto cleanup;
    }
    if (!in->is_compressed || in->is_gzip || bgzf_check_EOF(in) != 1) {
        fprintf(stderr, "Input must be a BGZF BAM with a complete EOF marker: %s\n", input);
        goto cleanup;
    }
    header = bam_hdr_read(in);
    record = bam_init1();
    if (!header || !record) {
        fprintf(stderr, "Cannot read BAM header or allocate a record: %s\n", input);
        goto cleanup;
    }

    const char suffix[] = ".reblock.XXXXXX";
    const size_t prefix_len = strlen(output);
    tmp = malloc(prefix_len + sizeof suffix);
    if (!tmp) {
        perror("Allocating temporary output path");
        goto cleanup;
    }
    memcpy(tmp, output, prefix_len);
    memcpy(tmp + prefix_len, suffix, sizeof suffix);
    int fd = mkstemp(tmp);
    if (fd < 0) {
        perror(tmp);
        goto cleanup;
    }
    tmp_created = 1;
    hFILE *tmp_file = hdopen(fd, "w");
    if (!tmp_file) {
        perror(tmp);
        close(fd);
        goto cleanup;
    }
    out = bgzf_hopen(tmp_file, "w1");
    if (!out) {
        perror(tmp);
        hclose_abruptly(tmp_file);
        goto cleanup;
    }
    if (bam_hdr_write(out, header) < 0) {
        fprintf(stderr, "Cannot write BAM header: %s\n", output);
        goto cleanup;
    }

    int nread;
    while ((nread = bam_read1(in, record)) >= 0) {
        // bam_write1() flushes before a record, but can split an oversized record.
        const int64_t packed_size = 36 + (int64_t)record->l_data - record->core.l_extranul
                                  + (record->core.n_cigar > UINT16_MAX ? 16 : 0);
        if (packed_size > BGZF_BLOCK_SIZE) {
            fprintf(stderr, "Record %" PRIu64 " (%s) needs %" PRId64
                    " bytes; the SWBAM BGZF payload limit is %d bytes.\n",
                    count + 1, bam_get_qname(record), packed_size, BGZF_BLOCK_SIZE);
            goto cleanup;
        }
        if (bam_write1(out, record) < 0) {
            fprintf(stderr, "Cannot write BAM record %" PRIu64 ": %s\n", count + 1, output);
            goto cleanup;
        }
        ++count;
    }
    if (nread != -1 || in->errcode) {
        fprintf(stderr, "Cannot read BAM record %" PRIu64 " (invalid or truncated input): %s\n",
                count + 1, input);
        goto cleanup;
    }
    int close_status = bgzf_close(in);
    in = NULL;
    if (close_status < 0) {
        fprintf(stderr, "Cannot close BAM input: %s\n", input);
        goto cleanup;
    }
    close_status = bgzf_close(out);
    out = NULL;
    if (close_status < 0) {
        fprintf(stderr, "Cannot finish BAM output: %s\n", output);
        goto cleanup;
    }
    // Publish the completed file without replacing any existing path.
    if (link(tmp, output) < 0) {
        perror(output);
        goto cleanup;
    }
    fprintf(stderr, "Reblocked %" PRIu64 " BAM records: %s\n", count, output);
    result = 0;

cleanup:
    if (out) bgzf_close(out);
    if (in) bgzf_close(in);
    bam_destroy1(record);
    sam_hdr_destroy(header);
    if (tmp_created && unlink(tmp) < 0) perror(tmp);
    free(tmp);
    return result;
}
