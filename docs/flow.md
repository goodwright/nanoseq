# Running this fork on Flow (ONT long-read RNA, contract outputs)

This branch (`feat/flow-contract`, based on nf-core/nanoseq 3.1.0) adds what
the DeepMind specialised RNA-seq contract asks for on top of nanoseq:

| Contract item | Where it comes from |
| --- | --- |
| Sorted, indexed BAM | nanoseq minimap2 → `SAMTOOLS_SORT` / `SAMTOOLS_INDEX` (`*.sorted.bam`, `.bai`) |
| Strand-specific bigWig | **new** `ONT_STRAND_QC` → `BEDTOOLS_GENOMECOV_STRAND` → `UCSC_BEDGRAPHTOBIGWIG_STRAND` (`<sample>.plus.bigWig`, `<sample>.minus.bigWig`, CPM) |
| Isoform tables | nanoseq bambu (`counts_transcript.txt`, `counts_gene.txt`, `extended_annotations.gtf`) |
| polyA site table | **new** `ONT_PAS_CLUSTER` (`pas_clusters.bed`, `pas_counts.tsv`) |
| Alignment / depth / strand QC + `qc_pass` | **new** `ONT_QC_SUMMARY` (`qc/qc_summary.tsv`), plus NanoPlot, samtools stats, MultiQC |
| Read distribution and 5'-3' bias | **new** `RSEQC_READDISTRIBUTION` and `QUALIMAP_RNASEQ`, summarised in `qc_summary.tsv` |

## Flow-style input

Flow writes a samplesheet with `sample,fastq_1`. When the header has those
columns the pipeline takes the sample names as given and uses `--fasta` and
`--gtf` for every sample (the original nanoseq samplesheet still works).
`flow/schema.json` is the Flow pipeline schema.

One execution = one library protocol:

* `--protocol directRNA` for direct RNA,
* `--protocol cDNA` for direct cDNA and PCR-cDNA (add `--stranded` only for
  stranded kits that keep reads in RNA orientation).

Always set for public FASTQ (fixed in `flow/schema.json`):
`--skip_demultiplexing --skip_modification_analysis --skip_differential_analysis --skip_fusion_analysis`.

## How strand is assigned

| Library | Read strand |
| --- | --- |
| direct RNA, stranded cDNA | alignment orientation |
| unstranded cDNA, spliced read | minimap2 `ts:A` splice-motif tag (flipped for reverse alignments) |
| unstranded cDNA, unspliced read | polyA (A{10,}) at the right end or polyT at the left end of the read (soft clip + 20 nt), only if one side has it |
| otherwise | unassigned (left out of the stranded bigWigs; counted in `pct_strand_assigned`) |

On SG-NEx K562 chr22 slices, the strand specificity (strand-assigned
exonic reads on the annotated gene strand) was 0.998 for direct RNA, 0.974
for direct cDNA and 0.975 for PCR-cDNA.

## polyA sites

A read 3' end is the last aligned base on the RNA strand. For cDNA, only
reads with a polyA tail at that end are used by default (full-length reads);
for direct RNA all reads are used, because sequencing starts at the polyA tail.
Ends from all samples of the run are merged when they are within
`--pas_cluster_dist` (24 nt) and kept with `>= --pas_min_reads` (5) reads.
Each site gets a gene and region (terminal_exon, exon, intron, downstream
5 kb, intergenic) and an `internal_priming` flag (>= 12 A in the 20 nt
downstream, or an 8-A run).

## qc_pass

A sample passes if every threshold holds (all parameters, placeholders until
the contract's definition of pass is agreed):

| Parameter | Default |
| --- | --- |
| `--qc_min_mapped_reads` (MAPQ >= 10 primary) | 250,000 |
| `--qc_min_pct_mapped` | 60 |
| `--qc_min_strand_specificity` | 0.9 |
| `--qc_min_genes` (bambu, >= 1 read) | 5,000 |
| `--qc_min_pct_exonic` | 50 |
| `--qc_max_pct_rrna` | 20 |

`qc_notes` lists every failed check.

## Read distribution and 5'-3' bias

`qc_summary.tsv` also carries the region and coverage-bias metrics that
nf-core/rnaseq reports for short reads, computed the same way so the two can
be compared (turn off with `--skip_rna_qc`):

| Column | Source |
| --- | --- |
| `pct_CDS`, `pct_5UTR`, `pct_3UTR`, `pct_intron` | RSeQC 5.0.3 `read_distribution.py`: tags in the region / Total Tags x 100 (a long read contributes one tag per aligned block) |
| `pct_intergenic` | 100 minus the four above |
| `five_to_three_prime_bias` | Qualimap 2.3 `rnaseq` "5'-3' bias" (`-p strand-specific-forward` for direct RNA and `--stranded` cDNA, else `non-strand-specific`) |

They are reported, not used for `qc_pass`. The existing `pct_*_bases`
columns stay: they are shares of aligned bases from `ONT_STRAND_QC`.

`qualimap_dropped_alignments` counts alignments left out of a sample's
Qualimap run. Qualimap 2.3 cannot read a CIGAR with two insertions and no
M/N between them (valid SAM; minimap2 writes one now and then). When Qualimap
stops on one, that task is ignored (exit 3), `SAMTOOLS_DROP_DOUBLE_INSERTIONS`
writes a copy of that sample's BAM without such alignments, and Qualimap runs
again on it (`QUALIMAP_FILTERED`, same process name, so outputs publish and
register as usual). The pipeline's own BAMs are unchanged; RSeQC uses all
alignments. Example: 1 of 9.3 M alignments in one ENCODE kidney sample.

## Resuming (Flow retry)

A resumed run (`-resume`, a Flow retry) should reuse every task whose inputs
are unchanged. Up to and including commit 99828c5 a Flow retry re-ran Bambu,
strand QC, PAS clustering, the QC summary and everything downstream (hours on
large runs); only alignment, samtools, FastQC/NanoPlot and Qualimap were reused.
Cause: Flow launches each execution from a fresh clone of the pipeline, and
Nextflow adds the `bin/` scripts a task calls to its hash by path and
modification time. The processes that call `bin/` scripts now use
`cache 'deep'` (content hashing, `conf/modules.config`), so a retry re-runs
them only if their script or inputs really changed; the price is reading their
inputs once per resume. Tested on nemo with the nf-core test set: resuming from
a fresh copy of the code reuses 104 of 106 tasks (63 before; MultiQC and the
version summary always re-run). The FASTA is also indexed once per FASTA, not
per sample, and collected inputs are sorted by name. The first retry of a run
made on older code still re-runs those steps once.

## Known limits

* One genome FASTA + GTF per run. The FASTA must be uncompressed (pysam
  reads it for the internal priming check).
* `pct_duplication` is NA (no UMIs in ONT bulk RNA).
* polyA tail **length** is not estimated. That needs signal data
  (pod5/fast5/blow5) and a tool such as dorado `--estimate-poly-a`, which is not part
  of this pipeline.
* Containers for the new steps: `quay.io/biocontainers/pysam:0.24.1--py312hf5ad864_0`
  (the tag follows the bioconda build string; check that it pulls on Flow).
* bambu is 3.4.0 (the container nf-core/nanoseq `dev` uses with the same
  `run_bambu.r`). nanoseq 3.1.0's pin, 3.0.8, aborted at the start of isoform
  quantification on full GRCh38 runs on Flow (`free(): invalid next size`,
  `double free or corruption`, exit 134, also on retry), and so did 3.4.0.
  The cause is data.table's multithreaded sort inside bambu's forked
  workers (GoekeLab/bambu#412), so `bin/run_bambu.r` sets
  `data.table::setDTthreads(1)`. 3.0.8 also failed on a run with a single
  sample (`names(warnings) <- sampleNames` in `handleWarnings`); whether 3.4.0
  does is not tested, so run at least two samples per execution.

## Local test (2026-11-27)

SG-NEx K562, 15,000 chr22 reads per sample, chr22 FASTA + Ensembl 91 GTF,
Flow-style samplesheets, docker. Both runs completed and wrote BAM/BAI,
plus/minus bigWigs, bambu tables, polyA sites and `qc_summary.tsv`:

| Sample | Protocol | Strand specificity | polyA tail % | Reads in PAS | qc_pass |
| --- | --- | --- | --- | --- | --- |
| K562_directcDNA_rep1 | cDNA | 0.938 | 72.7 | 9,281 | true |
| K562_PCRcDNA_rep1 | cDNA | 0.953 | 80.5 | 10,285 | true |
| K562_directRNA_rep4 | directRNA | 0.998 | 3.7 | 13,046 | true |
| K562_directRNA_rep5 | directRNA | 0.997 | 4.3 | 13,250 | true |

(Read-count and gene thresholds were lowered for the slice test.) For direct
RNA, 86% of polyA sites fall in annotated terminal exons.
