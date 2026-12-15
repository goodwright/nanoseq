/*
 * Sort, index BAM file and run samtools stats, flagstat and idxstats
 */

include { SAMTOOLS_VIEW_BAM  } from '../../modules/local/samtools_view_bam'
include { SAMTOOLS_SORT      } from '../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_INDEX     } from '../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_SORT_INDEX } from '../../modules/local/samtools_sort_index'
include { BAM_STATS_SAMTOOLS } from '../../subworkflows/nf-core/bam_stats_samtools'

workflow BAM_SORT_INDEX_SAMTOOLS {
    take:
    ch_sam // channel: [ val(meta), [ bam ] ]
    call_variants
    ch_fasta
    sorted_input   // true for minimap2: ch_sam already holds coordinate-sorted BAMs

    main:
    if ( sorted_input ) {
        ch_sorted = ch_sam.map { it -> [ it[0], it[3] ] }
        SAMTOOLS_INDEX     ( ch_sorted )
        ch_sam
            .join( SAMTOOLS_INDEX.out.bai )
            .set { sortbam }   // [ meta, sizes, is_transcripts, bam, bai ]
        BAM_STATS_SAMTOOLS ( ch_sorted.join(SAMTOOLS_INDEX.out.bai, by: [0]), ch_fasta )
    } else {
        /*
         * Sam to bam conversion
         */
        SAMTOOLS_VIEW_BAM  ( ch_sam )
        if ( call_variants ) {
            SAMTOOLS_SORT_INDEX ( SAMTOOLS_VIEW_BAM.out.bam )
            ch_sam
                .join( SAMTOOLS_SORT_INDEX.out.bam_bai )
                .map { it -> [ it[0], it[1], it[2], it[4], it[5] ] }
                .set { sortbam }
            BAM_STATS_SAMTOOLS ( SAMTOOLS_SORT_INDEX.out.bam_bai, ch_fasta )
        } else {
            SAMTOOLS_SORT      ( SAMTOOLS_VIEW_BAM.out.bam )
            SAMTOOLS_INDEX     ( SAMTOOLS_SORT.out.bam )
            ch_sam
                .join( SAMTOOLS_SORT.out.bam )
                .join( SAMTOOLS_INDEX.out.bai )
                .map { it -> [ it[0], it[1], it[2], it[4], it[5] ] }
                .set { sortbam }
            BAM_STATS_SAMTOOLS ( SAMTOOLS_SORT.out.bam.join(SAMTOOLS_INDEX.out.bai, by: [0]), ch_fasta )
        }
    }

    /*
     * SUBWORKFLOW: Create stats using samtools
     */
    BAM_STATS_SAMTOOLS.out.stats
        .join ( BAM_STATS_SAMTOOLS.out.idxstats )
        .join ( BAM_STATS_SAMTOOLS.out.flagstat )
        .map  { it -> [ it[1], it[2], it[3] ] }
        .set  { sortbam_stats_multiqc }
    samtools_versions = BAM_STATS_SAMTOOLS.out.versions

    emit:
    sortbam
    sortbam_stats_multiqc
    samtools_versions
}
