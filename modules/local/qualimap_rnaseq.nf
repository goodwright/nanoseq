process QUALIMAP_RNASEQ {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::qualimap=2.3"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/qualimap:2.3--hdfd78af_0' :
        'quay.io/biocontainers/qualimap:2.3--hdfd78af_0' }"

    input:
    tuple val(meta), path(bam), path(bai), path(gtf)

    output:
    tuple val(meta), path("${meta.id}")                 , emit: results
    tuple val(meta), path("${meta.id}.qualimap_rnaseq.txt"), emit: txt
    path "versions.yml"                                  , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    // Leave room for the JVM's own overhead inside the task's memory
    def memory = Math.max(2, (int) (task.memory.toGiga() * 0.8)) + "G"
    // Direct RNA (and --stranded cDNA) reads lie on the transcript strand; other cDNA reads on either strand
    def strand = (params.protocol == 'directRNA' || params.stranded.toString().toBoolean()) ? 'strand-specific-forward' : 'non-strand-specific'
    """
    unset DISPLAY
    mkdir -p tmp
    export _JAVA_OPTIONS=-Djava.io.tmpdir=./tmp

    set +e
    qualimap \\
        --java-mem-size=$memory \\
        rnaseq \\
        $args \\
        -bam $bam \\
        -gtf $gtf \\
        -p $strand \\
        -outdir ${meta.id} > qualimap.log 2>&1
    status=\$?
    set -e
    cat qualimap.log
    if [ \$status -ne 0 ]; then
        # Qualimap 2.3's SAM library rejects a CIGAR with two insertions and no M/N between them
        # (valid SAM; minimap2 writes them now and then). Exit 3: CONTRACT_OUTPUTS then drops those
        # alignments and runs Qualimap again on that sample (QUALIMAP_FILTERED).
        if grep -q "No M or N operator between pair of I operators" qualimap.log; then exit 3; fi
        exit \$status
    fi
    cp ${meta.id}/rnaseq_qc_results.txt ${meta.id}.qualimap_rnaseq.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        qualimap: \$(echo \$(qualimap 2>&1) | sed 's/^.*QualiMap v.//; s/Built.*\$//')
    END_VERSIONS
    """
}
