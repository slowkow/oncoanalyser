process BWAMEM3_ALIGN_DNA {
    tag "${meta.id}"
    label 'process_huge'

    conda "${moduleDir}/environment.yml"
    // fork: --bwamem3_sorter bamsort-rs runs in the alignment image (bwa-mem3 and bamsort-rs; no sambamba)
    container "${ params.bwamem3_sorter == 'bamsort-rs' ? params.rust_align_container :
        workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mulled-v2-6bd47f6a3712e01a2e962d032a73db77d068fcbb:7ee0b42c43307d1a57d339331336746a337da55b-0' :
        'biocontainers/mulled-v2-6bd47f6a3712e01a2e962d032a73db77d068fcbb:7ee0b42c43307d1a57d339331336746a337da55b-0' }"

    input:
    tuple val(meta), path(reads_fwd), path(reads_rev)
    path genome_fasta
    path genome_bwamem2_index

    output:
    tuple val(meta), path('*.bam'), path('*.bam.bai')             , topic: bwamem3_align_dna_bam
    tuple val(meta), val('bwamem3_align_dna'), path('.command.*') , topic: command_files
    path 'versions.yml'                                           , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    def args3 = task.ext.args3 ?: ''

    def output_fn = meta.split ? "${meta.split}.${meta.output_file_id}.bam" : "${meta.output_file_id}.bam"
    // fork: --bwamem3_compat none (the default here) runs bwa-mem3's own mode: the same alignments as compat mode
    // plus the MQ and HN tags; bwa-mem2 gives upstream's records exactly
    def compat_arg = params.bwamem3_compat in [null, '', 'none'] ? '' : "--compat=${params.bwamem3_compat}"

    if (params.bwamem3_sorter == 'bamsort-rs') {
    // fork: bwa-mem3 writes uncompressed BAM and bamsort-rs sorts it while it runs, then writes the sorted BAM and its
    // index. It keeps sorted runs (compressed) in memory up to --memory-mb and puts further runs in the task folder:
    // the task's memory less 28 GB for bwa-mem3 (about 20 GB at -t 64 -K 100000000). ext.args4: bamsort-rs options
    def args4 = task.ext.args4 ?: ''
    def sort_mb = task.memory ? Math.max(2048, (task.memory.mega - 28672) as long) : 8192

    """
    ln -fs \$(find -L ${genome_bwamem2_index} -type f) ./

    bwa-mem3 mem \\
        --bam=0 \\
        ${compat_arg} \\
        ${args} \\
        -Y \\
        -K 100000000 \\
        -R '${meta.rg_line}' \\
        -t ${task.cpus} \\
        \\
        ${genome_fasta} \\
        ${reads_fwd} \\
        ${reads_rev} | \\
        \\
        bamsort-rs \\
            --threads ${task.cpus} \\
            --memory-mb ${sort_mb} \\
            --tmp-dir . \\
            ${args4} \\
            --out ${output_fn}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa-mem3: \$(bwa-mem3 version 2>&1 | head -n1)
        bamsort-rs: \$(bamsort-rs --version 2>&1 | sed 's/^bamsort-rs //')
    END_VERSIONS
    """
    } else {
    """
    ln -fs \$(find -L ${genome_bwamem2_index} -type f) ./

    # NOTE(RJ): compat mode writes the same records as bwa-mem2 and reads the bwa-mem2 index
    bwa-mem3 mem \\
        ${compat_arg} \\
        ${args} \\
        -Y \\
        -K 100000000 \\
        -R '${meta.rg_line}' \\
        -t ${task.cpus} \\
        \\
        ${genome_fasta} \\
        ${reads_fwd} \\
        ${reads_rev} | \\
        \\
        sambamba view \\
            ${args2} \\
            --sam-input \\
            --format bam \\
            --compression-level 0 \\
            --nthreads ${task.cpus} \\
            /dev/stdin | \\
        sambamba sort \\
            ${args3} \\
            --nthreads ${task.cpus} \\
            --out ${output_fn} \\
            /dev/stdin

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa-mem3: \$(bwa-mem3 version 2>&1 | head -n1)
        sambamba: \$(sambamba --version 2>&1 | sed -n '/^sambamba / { s/^.* //p }' | head -n1)
    END_VERSIONS
    """
    }

    stub:
    def output_fn = meta.split ? "${meta.split}.${meta.output_file_id}.bam" : "${meta.output_file_id}.bam"

    """
    touch ${output_fn}
    touch ${output_fn}.bai

    echo -e '${task.process}:\\n  stub: noversions\\n' > versions.yml
    """
}
