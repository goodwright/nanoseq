/*
 * Contract outputs for ONT RNA: per-read strand assignment, strand-specific
 * bigWigs, polyA site (PAS) table and per-sample QC with qc_pass.
 */

include { ONT_STRAND_QC                                         } from '../../modules/local/ont_strand_qc'
include { BEDTOOLS_GENOMECOV_STRAND                             } from '../../modules/local/bedtools_genomecov_strand'
include { UCSC_BEDGRAPHTOBIGWIG as UCSC_BEDGRAPHTOBIGWIG_STRAND } from '../../modules/local/ucsc_bedgraphtobigwig'
include { ONT_PAS_CLUSTER                                       } from '../../modules/local/ont_pas_cluster'
include { ONT_QC_SUMMARY                                        } from '../../modules/local/ont_qc_summary'
include { GTF2BED as GTF2BED_RNA_QC                             } from '../../modules/local/gtf2bed'
include { RSEQC_READDISTRIBUTION                                } from '../../modules/local/rseqc_readdistribution'
include { QUALIMAP_RNASEQ                                       } from '../../modules/local/qualimap_rnaseq'
include { QUALIMAP_FILTERED                                     } from './qualimap_filtered'

workflow CONTRACT_OUTPUTS {
    take:
    ch_sortbam     // channel: [ val(meta), path(sizes), val(is_transcripts), path(bam), path(bai) ]
    ch_gtf         // value channel: path(gtf)
    ch_fasta_fai   // value channel: [ path(fasta), path(fai) ]
    ch_gene_counts // channel: path(counts_gene.txt), may be empty

    main:
    ch_versions = Channel.empty()
    // collect() follows task completion order; sort by file name so a resumed run sees the same inputs
    def by_name = { a, b -> a.name <=> b.name }

    /*
     * Assign a transcript strand to each read, split BAM by strand, collect 3' ends, QC
     */
    ONT_STRAND_QC (
        ch_sortbam
            .filter { !it[2].toString().toBoolean() } // genome alignments only (is_transcripts may arrive as a string)
            .map { meta, sizes, is_tx, bam, bai -> [ meta, bam, bai ] }
            .combine(ch_gtf)
    )
    ch_versions = ch_versions.mix(ONT_STRAND_QC.out.versions.first())

    /*
     * Strand-specific bigWigs (CPM of uniquely mapped reads unless --bigwig_raw)
     */
    ch_sizes = ch_sortbam.map { meta, sizes, is_tx, bam, bai -> [ meta, sizes ] }
    ch_scale = ONT_STRAND_QC.out.qc_json
        .map { meta, json ->
            def qc = new groovy.json.JsonSlurper().parse(json)
            def n  = qc.uniquely_mapped_reads ?: 0
            [ meta, (params.bigwig_raw || n == 0) ? 1 : 1000000.0 / n ]
        }
    ch_strand_bams = ONT_STRAND_QC.out.plus_bam
        .map { meta, bam, bai -> [ meta, 'plus', bam, bai ] }
        .mix( ONT_STRAND_QC.out.minus_bam.map { meta, bam, bai -> [ meta, 'minus', bam, bai ] } )
        .combine( ch_sizes, by: 0 )
        .combine( ch_scale, by: 0 )
        .map { meta, strand, bam, bai, sizes, scale ->
            [ meta + [ id: "${meta.id}.${strand}", sample: meta.id, strand: strand ], sizes, bam, bai, scale ]
        }
    BEDTOOLS_GENOMECOV_STRAND ( ch_strand_bams )
    UCSC_BEDGRAPHTOBIGWIG_STRAND ( BEDTOOLS_GENOMECOV_STRAND.out.bedgraph )
    ch_versions = ch_versions.mix(BEDTOOLS_GENOMECOV_STRAND.out.versions.first())
    ch_versions = ch_versions.mix(UCSC_BEDGRAPHTOBIGWIG_STRAND.out.versions.first())

    /*
     * polyA site clusters across all samples of this run
     */
    ONT_PAS_CLUSTER (
        ONT_STRAND_QC.out.read_ends.map { it[1] }.collect( sort: by_name ),
        ch_fasta_fai,
        ch_gtf
    )
    ch_versions = ch_versions.mix(ONT_PAS_CLUSTER.out.versions)

    /*
     * Read distribution over CDS / UTRs / introns (RSeQC) and 5'-3' coverage bias (Qualimap),
     * as nf-core/rnaseq computes them for short reads. Added after the first production runs:
     * a resumed run reuses every earlier task.
     */
    ch_read_distribution = Channel.empty()
    ch_qualimap_txt      = Channel.empty()
    ch_rseqc_mqc         = Channel.empty()
    ch_qualimap_mqc      = Channel.empty()
    if (!params.skip_rna_qc) {
        ch_genome_bams = ch_sortbam
            .filter { !it[2].toString().toBoolean() }
            .map { meta, sizes, is_tx, bam, bai -> [ meta, bam, bai ] }
        GTF2BED_RNA_QC ( ch_gtf.map { [ it, 'genome' ] } )
        RSEQC_READDISTRIBUTION ( ch_genome_bams.combine( GTF2BED_RNA_QC.out.gtf_bed.map { it[0] } ) )
        QUALIMAP_RNASEQ ( ch_genome_bams.combine(ch_gtf) )
        // A sample whose Qualimap stopped on a CIGAR Qualimap cannot read (exit 3, ignored in
        // conf/modules.config) has no results: drop those alignments and run Qualimap again
        QUALIMAP_FILTERED (
            ch_genome_bams
                .join( QUALIMAP_RNASEQ.out.txt, remainder: true )
                .filter { it[3] == null }
                .map { meta, bam, bai, txt -> [ meta, bam, bai ] },
            ch_gtf
        )
        ch_read_distribution = RSEQC_READDISTRIBUTION.out.txt.map { it[1] }
        ch_qualimap_txt      = QUALIMAP_RNASEQ.out.txt.mix( QUALIMAP_FILTERED.out.txt ).map { it[1] }
            .mix( QUALIMAP_FILTERED.out.dropped.map { it[1] } )
        ch_rseqc_mqc         = ch_read_distribution
        // MultiQC's qualimap module divides by zero when a sample has no coverage on Qualimap's top
        // transcripts (very shallow samples) and fails the run: leave those out of the report only
        ch_qualimap_mqc      = QUALIMAP_RNASEQ.out.results.mix( QUALIMAP_FILTERED.out.results ).map { it[1] }
            .filter { dir ->
                def f = dir.resolve('raw_data_qualimapReport/coverage_profile_along_genes_(total).txt')
                !f.exists() || f.readLines().any { line ->
                    def v = line.startsWith('#') ? [] : line.tokenize('\t')
                    v.size() > 1 && v[1].isNumber() && v[1].toDouble() > 0
                }
            }
        ch_versions = ch_versions.mix(QUALIMAP_FILTERED.out.versions)
        ch_versions = ch_versions.mix(RSEQC_READDISTRIBUTION.out.versions.first())
        ch_versions = ch_versions.mix(QUALIMAP_RNASEQ.out.versions.first())
    }

    /*
     * One QC table with qc_pass for all samples
     */
    ONT_QC_SUMMARY (
        ONT_STRAND_QC.out.qc_json.map { it[1] }.collect( sort: by_name ),
        ONT_PAS_CLUSTER.out.summary,
        ch_gene_counts.ifEmpty( file("$projectDir/assets/NO_FILE2") ),
        ch_read_distribution.collect( sort: by_name ).ifEmpty([]),
        ch_qualimap_txt.collect( sort: by_name ).ifEmpty([])
    )
    ch_versions = ch_versions.mix(ONT_QC_SUMMARY.out.versions)

    emit:
    rseqc_mqc    = ch_rseqc_mqc
    qualimap_mqc = ch_qualimap_mqc
    bigwig     = UCSC_BEDGRAPHTOBIGWIG_STRAND.out.bigwig
    pas_bed    = ONT_PAS_CLUSTER.out.bed
    pas_counts = ONT_PAS_CLUSTER.out.counts
    qc_summary = ONT_QC_SUMMARY.out.tsv
    qc_json    = ONT_STRAND_QC.out.qc_json
    versions   = ch_versions
}
