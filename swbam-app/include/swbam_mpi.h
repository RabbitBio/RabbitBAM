#ifndef SWBAM_MPI_H
#define SWBAM_MPI_H

#include "algorithm_types.h"
#include "CmdInfo.h"
#ifdef SWBAM_ENABLE_RAM_STORAGE
#include "storage.h"
#else
#include "storage-native.h"
#endif

#include <algorithm>
#include <functional>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include "swbam/io.h"
#include "swbam/operators/bam_transform.h"
#include "swbam/operators/bam_to_sam.h"
#include "swbam/operators/sam_to_bam.h"

#include <cstddef>
#include <string>
#include <vector>

#define ENABLE_MASKING

struct MpiMemoryBam {
    char *data;
    size_t size;

    MpiMemoryBam() : data(nullptr), size(0) {}
};

typedef swbam::operators::BamTransformMetrics MpiBamToBamStats;

typedef swbam::operators::BamToSamMetrics MpiBamToSamStats;

typedef swbam::operators::SamToBamMetrics MpiSamToBamStats;

struct MpiSortStats {
    long long sort_mode;
    long long input_blocks;
    long long local_records;
    long long received_records;
    long long sample_records;
    long long bgzf_blocks;
    long long external_runs;
    long long external_segments;
    long long resident_run_records;
    long long resident_run_raw_bytes;
    long long bucket_self_records;
    long long bucket_remote_records;
    long long bucket_self_raw_bytes;
    long long bucket_remote_raw_bytes;
    long long temp_read_bytes;
    long long temp_write_bytes;
    long long tracked_peak_bytes;
    long long run_arena_bytes;
    long long merge_fan_in;
    long long consolidation_passes;
    double t_setup;
    double t_extract;
    double t_extract_read;
    double t_extract_read_unhidden;
    double t_extract_prepare;
    double t_extract_merge;
    double t_extract_alloc;
    double t_extract_inflate;
    double t_extract_crc;
    double t_extract_parse;
    double t_extract_other;
    double t_local_sort;
    double t_sample;
    double t_partition;
    double t_bucket_count;
    double t_bucket_pack;
    double t_exchange;
    double t_mpi_exchange;
    double t_offset_fix;
    double t_final_sort;
    double t_temp_write_actual;
    double t_temp_read_actual;
    double t_temp_open_actual;
    double t_run_sort;
    double t_run_bucket;
    double t_run_exchange;
    double t_run_merge;
    double t_merge_unhidden;
    double t_compress;
    double t_compress_pack;
    double t_compress_alloc;
    double t_compress_deflate;
    double t_compress_footer;
    double t_compress_other;
    double t_write;
    double t_status_check;
    double t_cleanup;
    double t_optimized_total;
    double t_optimized_actual;
};

struct MpiCollateStats {
    long long mode;
    long long input_blocks;
    long long total_records;
    long long received_records;
    long long qname_groups;
    long long hash_collision_groups;
    long long bgzf_blocks;
    long long runs;
    long long segments;
    long long resident_run_records;
    long long resident_run_raw_bytes;
    long long temp_read_bytes;
    long long temp_write_bytes;
    long long tracked_peak_bytes;
    long long run_arena_bytes;
    long long merge_fan_in;
    long long consolidation_passes;
    long long exchange_self_records;
    long long exchange_remote_records;
    long long exchange_self_raw_bytes;
    long long exchange_remote_raw_bytes;
    long long exchange_chunks;
    double t_extract;
    double t_extract_alloc;
    double t_extract_read;
    double t_extract_raw_resize;
    double t_extract_setup;
    double t_extract_status;
    double t_extract_merge;
    double t_extract_free;
    double t_local_sort;
    double t_exchange;
    double t_mpi;
    double t_exchange_bound;
    double t_exchange_self_pack;
    double t_exchange_self_append;
    double t_exchange_remote_pack;
    double t_exchange_recv_append;
    double t_memory_track;
    double t_merge;
    double t_compress;
    double t_compress_fill;
    double t_write;
    double t_temp_read_actual;
    double t_temp_write_actual;
    double t_optimized;
    double t_actual;
};

struct MpiMarkdupStats {
    long long input_blocks;
    long long group_count;
    long long total_records;
    long long examined_records;
    long long excluded_records;
    long long pair_candidates;
    long long single_candidates;
    long long owner_candidates;
    long long pair_duplicates;
    long long single_duplicates;
    long long marked_records;
    long long cleared_records;
    long long removed_records;
    long long qname_bytes;
    long long mpi_candidate_bytes;
    long long mpi_result_bytes;
    long long bgzf_blocks;
    long long tracked_peak_bytes;
    long long stream_pending_peak_bytes;
    double t_candidate_decomp;
    double t_candidate_extract;
    double t_extract_status;
    double t_extract_merge;
    double t_extract_memcheck;
    double t_candidate_exchange;
    double t_candidate_pack;
    double t_candidate_exchange_setup;
    double t_candidate_exchange_mpi;
    double t_candidate_cleanup;
    double t_boundary_check;
    double t_group_prepare;
    double t_group_sort;
    double t_group_scan;
    double t_group;
    double t_flat_alloc;
    double t_flat_init;
    double t_flat_probe;
    double t_flat_finalize;
    double t_flat_free;
    double t_owner_cleanup;
    double t_result_exchange;
    double t_bitmap_merge;
    double t_result_cleanup;
    double t_rewrite_decomp;
    double t_rewrite;
    double t_pack;
    double t_compress;
    double t_read;
    double t_write;
    double t_rank_sync;
    double t_cpe_launch;
    double t_cpe_sync;
    double t_stream_buffer;
    double t_stream_finalize;
    double t_optimized_total;
};

struct MpiFixmateStats {
    long long input_blocks;
    long long group_count;
    long long total_records;
    long long paired_groups;
    long long singleton_groups;
    long long secondary_records;
    long long supplementary_records;
    long long boundary_groups;
    long long boundary_bytes;
    long long mq_updates;
    long long mc_updates;
    long long ms_updates;
    long long bgzf_blocks;
    double t_read;
    double t_decompress;
    double t_record_collect;
    double t_group_scan;
    double t_process_setup;
    double t_process_alloc;
    double t_plan;
    double t_output_index;
    double t_boundary_exchange;
    double t_rewrite;
    double t_pack;
    double t_compress_setup;
    double t_compress;
    double t_write;
    double t_rank_sync;
    double t_workspace_free;
    double t_optimized_total;
};

int ProcessSwBamMPI(CmdInfo *cmd_info);
int ProcessBamToBamMPI(CmdInfo *cmd_info);
int ProcessFlagstatMPI(CmdInfo *cmd_info);
int ProcessStatsMPI(CmdInfo *cmd_info);
int ProcessIoCheckMPI(CmdInfo *cmd_info);
int ProcessSortMPI(CmdInfo *cmd_info);
int ProcessMarkdupMPI(CmdInfo *cmd_info);
int ProcessFixmateMPI(CmdInfo *cmd_info);
int ProcessCollateMPI(CmdInfo *cmd_info);
int ProcessDedupPipelineMPI(CmdInfo *cmd_info);
int ProcessDedupWorkflowMPI(CmdInfo *cmd_info);

void MpiMemoryBamFree(MpiMemoryBam *bam);
int MpiBroadcastMemoryBam(MpiMemoryBam *bam, int root);
int MpiCollateMemoryToMemory(CmdInfo *cmd_info,
                             const char *input_memory,
                             size_t input_size,
                             MpiMemoryBam *output_bam,
                             double *core_cost);
int MpiFixmateMemoryToMemory(CmdInfo *cmd_info,
                             const char *input_memory,
                             size_t input_size,
                             MpiMemoryBam *output_bam,
                             double *core_cost);
int MpiSortMemoryToMemory(CmdInfo *cmd_info,
                          const char *input_memory,
                          size_t input_size,
                          MpiMemoryBam *output_bam,
                          double *core_cost);
int MpiMarkdupMemoryToMemory(CmdInfo *cmd_info,
                             const char *input_memory,
                             size_t input_size,
                             MpiMemoryBam *output_bam,
                             double *core_cost);

struct MpiMarkdupStreamingWindow;
enum MpiMarkdupDecisionAction {
    RB_MARKDUP_DECISION_KEEP = 0,
    RB_MARKDUP_DECISION_DUPLICATE = 1,
    RB_MARKDUP_DECISION_PENDING = 2
};
typedef int (*MpiMarkdupLocalDecisionFn)(
    void *opaque, uint64_t ordinal, int action);
MpiMarkdupStreamingWindow *MpiMarkdupStreamingWindowCreate(
    int comm_size, int max_read_length,
    int range_first_tid, int range_first_pos,
    int range_last_tid, int range_last_pos);
void MpiMarkdupStreamingWindowDestroy(
    MpiMarkdupStreamingWindow *window);
int MpiMarkdupStreamingWindowProcess(
    MpiMarkdupStreamingWindow *window,
    const std::vector<MpiMarkdupCandidateShared> &owner_candidates,
    const std::vector<unsigned char> &owner_qnames,
    int progress_tid, int progress_pos,
    std::vector<std::vector<uint64_t> > *duplicates_by_source,
    MpiMarkdupStats *stats);
int MpiMarkdupStreamingWindowProcessDecisions(
    MpiMarkdupStreamingWindow *window,
    const std::vector<MpiMarkdupCandidateShared> &owner_candidates,
    const std::vector<unsigned char> &owner_qnames,
    int progress_tid, int progress_pos,
    std::vector<std::vector<MpiMarkdupDecisionShared> >
        *decisions_by_source,
    MpiMarkdupStats *stats);
int MpiMarkdupStreamingWindowFinalizeDecisions(
    MpiMarkdupStreamingWindow *window,
    std::vector<std::vector<MpiMarkdupDecisionShared> >
        *decisions_by_source);
int MpiMarkdupStreamingWindowProcessOptimistic(
    MpiMarkdupStreamingWindow *window,
    const std::vector<MpiMarkdupCandidateShared> &owner_candidates,
    const std::vector<unsigned char> &owner_qnames,
    int progress_tid, int progress_pos, int local_rank,
    MpiMarkdupLocalDecisionFn apply_local, void *local_opaque,
    std::vector<std::vector<MpiMarkdupDecisionShared> >
        *remote_decisions_by_source,
    MpiMarkdupStats *stats);
int MpiMarkdupStreamingWindowFinalizeOptimistic(
    MpiMarkdupStreamingWindow *window, int local_rank,
    MpiMarkdupLocalDecisionFn apply_local, void *local_opaque,
    std::vector<std::vector<MpiMarkdupDecisionShared> >
        *remote_decisions_by_source);
int MpiMarkdupStreamingWindowReleaseBoundaryOptimistic(
    MpiMarkdupStreamingWindow *window, bool first, bool last, int local_rank,
    MpiMarkdupLocalDecisionFn apply_local, void *local_opaque,
    std::vector<std::vector<MpiMarkdupDecisionShared> > *remote_decisions_by_source);
size_t MpiMarkdupStreamingWindowMemory(
    const MpiMarkdupStreamingWindow *window);

int MpiCommonLoadFileToMemory(const std::string &path,
                              char **data, size_t *size);
int MpiCommonScanBgzfBlocksInMemory(
    const char *base, size_t size, long long body_start,
    std::vector<long long> *offsets,
    std::vector<long long> *lengths);
int MpiCommonSelectBlockRangeFromMemory(
    char *base, size_t input_size,
    const std::vector<long long> &offsets,
    const std::vector<long long> &lengths,
    long long begin, long long end,
    char **data, size_t *size);
int MpiCommonDumpMemoryToFile(const std::string &path,
                              const char *data, size_t size);
int MpiCommonInitMemWriter(MemWriter &writer, size_t capacity);
int MpiCommonBuildBamHeaderMemory(sam_hdr_t *header,
                                  int compress_level,
                                  char **data, size_t *size);
int MpiCommonReadBamHeaderFromMemory(const char *data, size_t size,
                                     sam_hdr_t **header,
                                     long long *body_start);

int OptimizedBamToBamMPI(MemReader &reader, MemWriter &mem_writer,
                     const BamFilterOptions &filter,
                     int compress_level,
                     MpiBamToBamStats *stats);
int OptimizedBamToBamMPI(MemReader &reader,
                     swbam::RankBodySink &body_sink,
                     const BamFilterOptions &filter,
                     int compress_level,
                     MpiBamToBamStats *stats);
int OptimizedBamToBamMPI(const swbam::BamInputBackend &input,
                     const swbam::BgzfBlockSpan *spans,
                     size_t span_count,
                     MemWriter &mem_writer,
                     const BamFilterOptions &filter,
                     int compress_level,
                     MpiBamToBamStats *stats);
int OptimizedBamToBamMPI(const swbam::BamInputBackend &input,
                     const swbam::BgzfBlockSpan *spans,
                     size_t span_count,
                     swbam::RankBodySink &body_sink,
                     const BamFilterOptions &filter,
                     int compress_level,
                     MpiBamToBamStats *stats);
int OptimizedBamToSamMPI(MemReader &reader, MemWriter &mem_writer,
                     sam_hdr_t *hdr,
                     MpiBamToSamStats *stats);
int OptimizedBamToSamMPI(MemReader &reader,
                     swbam::RankBodySink &body_sink,
                     sam_hdr_t *hdr,
                     MpiBamToSamStats *stats);
int OptimizedBamToSamMPI(const swbam::BamInputBackend &input,
                     const swbam::BgzfBlockSpan *spans,
                     size_t span_count,
                     MemWriter &mem_writer,
                     sam_hdr_t *hdr,
                     MpiBamToSamStats *stats);
int OptimizedBamToSamMPI(const swbam::BamInputBackend &input,
                     const swbam::BgzfBlockSpan *spans,
                     size_t span_count,
                     swbam::RankBodySink &body_sink,
                     sam_hdr_t *hdr,
                     MpiBamToSamStats *stats);
int OptimizedSamToBamMPI(MemReader &reader, MemWriter &mem_writer,
                     sam_hdr_t *hdr,
                     int compress_level,
                     MpiSamToBamStats *stats);
int OptimizedSamToBamMPI(MemReader &reader,
                     swbam::RankBodySink &body_sink,
                     sam_hdr_t *hdr,
                     int compress_level,
                     MpiSamToBamStats *stats);
int OptimizedBamSortMPI(MemReader &reader, MemWriter &mem_writer,
                    long long global_block_begin,
                    int rank,
                    int comm_size,
                    int compress_level,
                    size_t memory_limit,
                    MpiSortStats *stats,
                    bool exact_splitters = true);
int OptimizedBamSortMPI(MemReader &reader,
                    swbam::RankBodySink &body_sink,
                    long long global_block_begin,
                    int rank,
                    int comm_size,
                    int compress_level,
                    size_t memory_limit,
                    MpiSortStats *stats,
                    bool exact_splitters = true);
int OptimizedBamSortMPI(const swbam::BamInputBackend &input,
                    const swbam::BgzfBlockSpan *spans,
                    size_t span_count,
                    swbam::RankBodySink &body_sink,
                    long long global_block_begin,
                    int rank,
                    int comm_size,
                    int compress_level,
                    size_t memory_limit,
                    MpiSortStats *stats,
                    bool exact_splitters = true);
int OptimizedBamExternalSortMPI(MemReader &reader, MemWriter &mem_writer,
                            long long global_block_begin,
                            int rank,
                            int comm_size,
                            int compress_level,
                            size_t memory_limit,
                            const char *temp_prefix,
                            MpiSortStats *stats,
                            bool exact_splitters = true);
int OptimizedBamExternalSortMPI(MemReader &reader,
                            swbam::RankBodySink &body_sink,
                            long long global_block_begin,
                            int rank,
                            int comm_size,
                            int compress_level,
                            size_t memory_limit,
                            const char *temp_prefix,
                            MpiSortStats *stats,
                            bool exact_splitters = true);
int OptimizedBamExternalSortMPI(const swbam::BamInputBackend &input,
                            const swbam::BgzfBlockSpan *spans,
                            size_t span_count,
                            swbam::RankBodySink &body_sink,
                            long long global_block_begin,
                            int rank,
                            int comm_size,
                            int compress_level,
                            size_t memory_limit,
                            const char *temp_prefix,
                            MpiSortStats *stats,
                            bool exact_splitters = true);

int MpiWriteBlockToMem(MemWriter &w, bam_block *block);
int MpiWriteBytesToMem(MemWriter &w, const char *data, size_t len);

#endif
