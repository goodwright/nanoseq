process MINIMAP2_ALIGN {
    tag "$meta.id"
    label 'process_medium'

    // Flow: minimap2 streams straight into samtools sort, so no uncompressed SAM is written and the
    // separate SAMTOOLS_VIEW_BAM and SAMTOOLS_SORT tasks are gone. On the shared node those two
    // steps took 1-8 h and 2-7 h per tissue sample (10-28 GB SAM), limited by disk, not CPU.
    // Same minimap2 2.17 as before, so alignments do not change.
    conda "bioconda::minimap2=2.17 bioconda::samtools=1.9"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:e1ea28074233d7265a5dc2111d6e55130dff5653-0' :
        'quay.io/biocontainers/mulled-v2-66534bcbb7031a148b13e2ad42583020b9cd25c4:e1ea28074233d7265a5dc2111d6e55130dff5653-0' }"

    input:
    tuple val(meta), path(fastq), path(fasta), path(sizes), val(gtf), val(bed), val(is_transcripts), path(index)

    output:
    tuple val(meta), path(sizes), val(is_transcripts), path("*.sorted.bam"), emit: align_bam
    path "versions.yml"                                             , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def preset    = (params.protocol == 'DNA' || is_transcripts) ? "-ax map-ont" : "-ax splice"
    def kmer      = (params.protocol == 'directRNA') ? "-k14" : ""
    def stranded  = (params.stranded || params.protocol == 'directRNA') ? "-uf" : ""
    def junctions = (params.protocol != 'DNA' && bed) ? "--junc-bed ${file(bed)}" : ""
    def md        = (params.call_variants && params.protocol == 'DNA') ? "--MD" : ""
    def sort_mem  = "3G"   // per sort thread: 4 x 3 GB next to minimap2's ~15 GB, within process_medium's 42 GB
    """
    minimap2 \\
        $preset \\
        $kmer \\
        $stranded \\
        $junctions \\
        $md \\
        -t $task.cpus \\
        $index \\
        $fastq \\
        | samtools sort -@ 4 -m $sort_mem -T ${meta.id}.sorttmp -o ${meta.id}.sorted.bam -

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version 2>&1)
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}
