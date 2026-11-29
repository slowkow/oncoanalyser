// NOTE(fork): samtools sort and MarkDuplicates in one step (markdups-rs SortAndMarkDuplicates, in the Rust ports
// image), for STAR's unsorted BAM. Writes what SAMTOOLS_SORT followed by GATK4_MARKDUPLICATES writes, into the same
// directory and topic, without the sorted intermediate BAM. Used with --rna_sort_markdups_one_step (on by default in
// the rust_markdups and rust_ports profiles).
process SORT_MARKDUPLICATES {
    tag "${meta.id}"
    label 'process_medium'

    // the Rust ports image; conf/rust/markdups.config sets the container as each task starts
    container "${params.rust_ports_container}"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("markdups_${meta.sample_id}/")             , topic: gatk4_markduplicates_dir
    tuple val(meta), val('sort_markduplicates'), path('.command.*')  , topic: command_files
    path 'versions.yml'                                              , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''

    def output_dir = "markdups_${meta.sample_id}"
    def prefix = "${output_dir}/${meta.sample_id}"

    // records held in memory before a sorted run is written to the work directory: 60% of the task's memory (the
    // rest covers the sort keys and MarkDuplicates' own passes, 1-2 GB for a whole RNA sample)
    def sort_memory_mb = task.memory ? Math.max(512, (task.memory.mega * 0.6).intValue()) : 2048

    """
    mkdir -p ${output_dir}/

    markdups-rs SortAndMarkDuplicates \\
        --INPUT ${bam} \\
        --OUTPUT ${prefix}.md.bam \\
        --METRICS_FILE ${prefix}.md.metrics \\
        --TMP_DIR . \\
        --CREATE_INDEX \\
        --SORT_MEMORY_MB ${sort_memory_mb} \\
        --threads ${task.cpus} \\
        ${args}

    mv ${prefix}.md.bai ${prefix}.md.bam.bai

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        markdups-rs: \$(markdups-rs --version | sed -n 's/^markdups-rs \\([^ ]*\\).*\$/\\1/p')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p markdups_${meta.sample_id}/

    touch markdups_${meta.sample_id}/${meta.sample_id}.md.bam
    touch markdups_${meta.sample_id}/${meta.sample_id}.md.bam.bai
    touch markdups_${meta.sample_id}/${meta.sample_id}.md.metrics

    echo -e '${task.process}:\\n  stub: noversions\\n' > versions.yml
    """
}
