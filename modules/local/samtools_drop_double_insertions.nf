process SAMTOOLS_DROP_DOUBLE_INSERTIONS {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::samtools=1.15.1"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.15.1--h1170115_0' :
        'quay.io/biocontainers/samtools:1.15.1--h1170115_0' }"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("${meta.id}.qualimap_input.bam"), path("${meta.id}.qualimap_input.bam.bai"), emit: bam
    tuple val(meta), path("${meta.id}.qualimap_dropped.txt")                                          , emit: dropped
    path "versions.yml"                                                                                , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // Only for Qualimap: alignments whose CIGAR has two insertions with no M/N between them
    // (e.g. 3I2D4I), which Qualimap 2.3 cannot read. The pipeline's own BAMs are untouched.
    """
    samtools view -h -@ $task.cpus $bam \\
        | awk -F'\\t' '/^@/ { print; next } { n++ } \$6 ~ /I([0-9]+[DP])*[0-9]+I/ { d++; next } { print } END { printf "%d\\t%d\\n", d, n > "counts.txt" }' \\
        | samtools view -b -@ $task.cpus -o ${meta.id}.qualimap_input.bam -
    samtools index -@ $task.cpus ${meta.id}.qualimap_input.bam
    printf "%s\\t%s\\n" "${meta.id}" "\$(cat counts.txt)" > ${meta.id}.qualimap_dropped.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}
