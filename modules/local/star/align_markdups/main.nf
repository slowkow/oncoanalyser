// NOTE(fork): STAR alignment piped into markdups-rs SortAndMarkDuplicates, in one task. STAR writes its unsorted BAM to
// stdout (--outStd BAM_Unsorted) instead of Aligned.out.bam; markdups-rs reads it from the pipe, keeps the records in
// memory (or in compressed runs in the task folder), and once STAR is done marks duplicates and writes the BAM and its
// index. The files are those of STAR_ALIGN followed by SORT_MARKDUPLICATES (the command lines record the BAM as
// Aligned.out.bam), without the 60 GB or so of uncompressed BAM that STAR_ALIGN writes, copies into the work folder
// and SORT_MARKDUPLICATES reads back. Used with --rna_sort_markdups_one_step and --rna_star_markdups_pipe; the
// image (--rust_rna_align_container) has STAR as STAR_ALIGN's image and markdups-rs (hmftools
// rust-docker/rna-align.Dockerfile).
process STAR_ALIGN_MARKDUPS {
    tag "${meta.id}"
    label 'process_high'

    container "${params.rust_rna_align_container}"

    input:
    tuple val(meta), val(rg_lines), path(reads_fwds), path(reads_revs)
    path genome_star_index

    output:
    tuple val(meta), path("markdups_${meta.sample_id}/")      , topic: gatk4_markduplicates_dir
    tuple val(meta), path('*Log.final.out')                    , topic: star_align_qc_log
    tuple val(meta), val('star_align_markdups'), path('.command.*'), topic: command_files
    path 'versions.yml'                                        , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''

    def reads_fwds_str = reads_fwds.join(',')
    def reads_revs_str = reads_revs.join(',')

    def rg_lines_str = rg_lines.join(' , ')

    def output_dir = "markdups_${meta.sample_id}"
    def prefix = "${output_dir}/${meta.sample_id}"

    // records held in memory before a sorted run is written to the task folder: what STAR leaves of the task's memory
    // (STAR peaked at 48.5 GB with 64 threads on a whole tumor RNA sample, its genome index being 30.6 GB)
    def sort_memory_mb = task.memory ? Math.max(2048, (task.memory.mega - 56 * 1024) as long) : 2048

    """
    mkdir -p ${output_dir}/

    STAR \\
        ${args} \\
        --readFilesIn ${reads_fwds_str} ${reads_revs_str} \\
        --outSAMattrRGline ${rg_lines_str} \\
        --genomeDir ${genome_star_index} \\
        --runThreadN ${task.cpus} \\
        --readFilesCommand zcat \\
        --alignSJstitchMismatchNmax 5 -1 5 5 \\
        --alignSplicedMateMapLmin 35 \\
        --alignSplicedMateMapLminOverLmate 0.33 \\
        --chimJunctionOverhangMin 10 \\
        --chimOutType WithinBAM SoftClip \\
        --chimScoreDropMax 70 \\
        --chimScoreJunctionNonGTAG 0 \\
        --chimScoreMin 1 \\
        --chimScoreSeparation 1 \\
        --chimSegmentMin 10 \\
        --chimSegmentReadGapMax 3 \\
        --limitOutSJcollapsed 3000000 \\
        --outBAMcompression 0 \\
        --outFilterMatchNmin 35 \\
        --outFilterMatchNminOverLread 0.33 \\
        --outFilterMismatchNmax 3 \\
        --outFilterMultimapNmax 10 \\
        --outFilterScoreMinOverLread 0.33 \\
        --outSAMattributes All \\
        --outSAMtype BAM Unsorted \\
        --outStd BAM_Unsorted \\
        --outSAMunmapped Within \\
        --peOverlapNbasesMin 10 \\
        --runRNGseed 0 | \\
    markdups-rs SortAndMarkDuplicates \\
        --INPUT /dev/stdin \\
        --INPUT_NAME Aligned.out.bam \\
        --OUTPUT ${prefix}.md.bam \\
        --METRICS_FILE ${prefix}.md.metrics \\
        --TMP_DIR . \\
        --CREATE_INDEX \\
        --SORT_MEMORY_MB ${sort_memory_mb} \\
        --threads ${task.cpus} \\
        ${args2}

    mv ${prefix}.md.bai ${prefix}.md.bam.bai

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        star: \$(STAR --version | sed -e "s/STAR_//g")
        markdups-rs: \$(markdups-rs --version | sed -n 's/^markdups-rs \\([^ ]*\\).*\$/\\1/p')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p markdups_${meta.sample_id}/

    touch markdups_${meta.sample_id}/${meta.sample_id}.md.bam
    touch markdups_${meta.sample_id}/${meta.sample_id}.md.bam.bai
    touch markdups_${meta.sample_id}/${meta.sample_id}.md.metrics
    touch Log.final.out

    echo -e '${task.process}:\\n  stub: noversions\\n' > versions.yml
    """
}
