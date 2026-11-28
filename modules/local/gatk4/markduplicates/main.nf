// NOTE(fork): local version of upstream's nf-core gatk4/markduplicates (same image and command) that writes its outputs
// into one directory, so that the directory can stand in for the RNA REDUX directory downstream
process GATK4_MARKDUPLICATES {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/gatk4:4.6.1.0--py310hdfd78af_0' :
        'biocontainers/gatk4:4.6.1.0--py310hdfd78af_0' }"

    input:
    tuple val(meta), path(bams)

    output:
    tuple val(meta), path("markdups_${meta.sample_id}/")            , topic: gatk4_markduplicates_dir
    tuple val(meta), val('gatk4_markduplicates'), path('.command.*'), topic: command_files
    path 'versions.yml'                                             , topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''

    def output_dir = "markdups_${meta.sample_id}"
    def prefix = "${output_dir}/${meta.sample_id}"

    def input_list = [bams].flatten().collect { s -> "--INPUT ${s}" }.join(' ')

    def avail_mem = 3072
    if (!task.memory) {
        log.info '[GATK MarkDuplicates] Available memory not known - defaulting to 3GB. Specify process memory requirements to change this.'
    } else {
        avail_mem = (task.memory.mega*0.8).intValue()
    }

    """
    mkdir -p ${output_dir}/

    gatk --java-options "-Xmx${avail_mem}M" MarkDuplicates \\
        ${input_list} \\
        --OUTPUT ${prefix}.md.bam \\
        --METRICS_FILE ${prefix}.md.metrics \\
        --TMP_DIR . \\
        --CREATE_INDEX \\
        ${args}

    mv ${prefix}.md.bai ${prefix}.md.bam.bai

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        \$(gatk --version 2>&1 | sed -n -e 's/^.*(GATK) v\\([^ ]*\\).*\$/gatk4: \\1/p' -e 's/^markdups-rs \\([^ ]*\\).*\$/markdups-rs: \\1/p' | head -n 1)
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
