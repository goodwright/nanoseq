/*
 * Second Qualimap pass for samples whose first pass stopped on a CIGAR that Qualimap 2.3 cannot
 * read: drop those alignments (counted per sample) and run the same QUALIMAP_RNASEQ process again,
 * so outputs publish and register under the same process name.
 */

include { SAMTOOLS_DROP_DOUBLE_INSERTIONS } from '../../modules/local/samtools_drop_double_insertions'
include { QUALIMAP_RNASEQ                 } from '../../modules/local/qualimap_rnaseq'

workflow QUALIMAP_FILTERED {
    take:
    ch_bams // channel: [ val(meta), path(bam), path(bai) ]
    ch_gtf  // value channel: path(gtf)

    main:
    SAMTOOLS_DROP_DOUBLE_INSERTIONS ( ch_bams )
    QUALIMAP_RNASEQ ( SAMTOOLS_DROP_DOUBLE_INSERTIONS.out.bam.combine(ch_gtf) )

    emit:
    txt      = QUALIMAP_RNASEQ.out.txt
    results  = QUALIMAP_RNASEQ.out.results
    dropped  = SAMTOOLS_DROP_DOUBLE_INSERTIONS.out.dropped
    versions = SAMTOOLS_DROP_DOUBLE_INSERTIONS.out.versions.first()
}
