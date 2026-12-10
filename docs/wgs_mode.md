# Whole-genome DNA in `immuno`

`immuno` is designed for exome DNA. Its variant callers, CNVkit, and QC are
restricted to `bait_intervals` / `target_intervals`. On whole-genome input,
however, every whole-BAM step (merge, duplicate marking, BQSR, CRAM
conversion, HLA extraction and metrics) processes the full genome, which is
17 times the padded bait and target territory (185 Mb of 3.2 Gb).

## Why region filtering breaks the workflow

Restricting an aligned BAM with `samtools view -L regions.bed` keeps each
record only if that record overlaps a region. When one mate of a pair maps
inside the regions and the other maps outside, the pair is split. On a 30x
genome, filtered to padded xGen targets, 7,474 of 107,810 templates (6.9%)
lost a mate. Picard `SamToFastq`, which `sequenceAlignAndTag` and
`sequenceToFastq` use for BAM input, then fails:

```
SAMFormatException: SAM validation error: ERROR::MATE_NOT_FOUND:Found 7474 unpaired mates
```

The fix is to select whole read templates (all records sharing a read name)
instead of individual records.

## How `wgs_mode` works

Set `immuno.wgs_mode: true`. The workflow then:

1. builds a region BED (`tools/wgs_regions_bed.wdl`): the union of
   `bait_intervals` and `target_intervals`, each padded by
   `wgs_region_padding` (default 250 bp), plus the MHC
   (chr6:29836259-33148325) and every HLA / chr6 alt contig in the reference;
2. filters during alignment. `sequenceAlignAndTag` already pipes
   `bwa-mem2 mem | samblaster | samtools view -b`; with `restrict_to_bed` set,
   a short Perl filter runs between `samblaster` and `samtools`. The aligner
   writes each template's records together, so the filter reads one template
   at a time and keeps it whole if any of its records (primary,
   supplementary or secondary) overlaps a region, or if any is unmapped.
   Nothing extra is read or written: the full-genome BAM never exists;
3. continues unchanged: merge, duplicate marking, BQSR, calling, HLA typing.

The filter applies to the tumor and normal alignments in `somaticExome`.
FASTQ and BAM inputs are handled the same way. Without `restrict_to_bed`, the
filter step passes the aligner output through unchanged.

`wgs_mode` also changes two calls:

- **`germlineExome` reuses the normal alignment from `somaticExome`.** Outside
  `wgs_mode`, `immuno` aligns the normal twice, through the same
  `sequenceToBqsr` and `qcExome` calls with identical inputs. In `wgs_mode`,
  `germlineExome` takes `somaticExome`'s normal BAM, duplicate metrics and QC
  metrics (inputs `aligned_bam`, `aligned_bam_bai`,
  `aligned_mark_duplicates_metrics`, `aligned_qc_metrics`) and skips its own
  alignment.
- **CNVkit runs with `--method amplicon` (targets only).** In the default
  `hybrid` mode, which is CNVkit's mode for exome capture, coverage is also
  binned in off-target "antitarget" regions. The filter removes the reads that
  would fall there, so `wgs_mode` sets `somaticExome.cnvkit_method` to
  `amplicon`, which bins target regions only.

### Regions that must be kept

- **Padded baits and targets.** `target_interval_padding` (default 100) sets
  the calling window. Any read that overlaps the window overlaps the padded
  region, so the default 250 bp keeps every read a caller can see.
  `wgsRegionsBed` fails if `wgs_region_padding` is below
  `target_interval_padding`.
- **MHC, HLA contigs and unmapped reads.** OptiType, HLA-HD and PHLAT extract
  `chr6:29836259-33148325`, the HLA alt contigs and all unmapped reads
  (`samtools view -f 4`) from the CRAM. HLA reads that are too divergent to
  align are among the unmapped reads.

### What differs from an exome run

- BQSR is trained on the reads that survive the filter, the same as for an
  exome, instead of on the whole genome.
- The unaligned FDA metrics still describe the complete input FASTQs/BAMs. The
  aligned metrics describe the filtered alignments.
- Coverage around the targets is flat, without the bait-shaped falloff of a
  capture library.
- CNVkit uses target bins only (see above), so it reports copy number for the
  exome targets, not the whole genome. On the same reads, `amplicon` calls
  agree with whole-genome (`wgs`) CNVkit on 87% of target bins; most of the
  rest are lower-amplitude changes that `amplicon` calls neutral (see
  "CNVkit" under Validation). The filter itself changes no CNVkit result.
- A template is kept if any of its records lies in the regions, including
  when the only in-region record is supplementary or secondary, as an exome
  library would contain the captured fragment. (`sequenceAlignAndTag` runs
  `bwa-mem2 mem` without `-a`, so it writes no secondary records.)

### Costs that remain

- Alignment runs on the full genome, once for the tumor and once for the
  normal.
- The filter adds one Perl process to the alignment pipe. It processes about
  177,000 records/s on one core of an N1 machine (Intel Xeon @ 2.30 GHz),
  against about 53,000 records/s produced by `bwa-mem2` on 24 threads.

## Validation

### End-to-end run: HCC1395 WGS

Public data: the SEQC2 HCC1395 / HCC1395BL WGS replicate `WGS_FD_T_1` /
`WGS_FD_N_1` (550 M and 570 M read pairs, about 53x). The reference run is a
full `immuno` run on the Griffith lab's HCC1395 exome with the same RNA,
intervals (xGen Lockdown v1), references, pVACtools 6.0.5 settings and bundle
(v1.5.1 with SSD disks and on-demand long tasks). Only the DNA assay and
`wgs_mode` differ. Both ran on Cromwell 88 with GCP Batch, with call caching off.

`wgs_mode` ran twice: with the in-pipe filter described above, and earlier
with a first implementation in which a separate task filtered the finished
alignment with `samtools view -L` / `-N`.

| | Exome | WGS, `wgs_mode` | WGS, first implementation |
|---|---|---|---|
| Wallclock | 42.4 h | 52.4 h | 52.8 h |
| vCPU-hours | 907 | 1,024 | 1,069 |
| Billed cost | $52.23 | $53.07 through 14:00 UTC, 6.5 h before the run ended | $56.07 |
| `somaticExome` span | 9.5 h | 11.0 h | 13.0 h |
| `sequenceAlignAndTag`, task-hours summed over all calls | 2.0 | 10.7 | 11.7 |
| Separate filter task, task-hours | n/a | none | 3.5 |
| Aligned BAM per sample before and after filtering | n/a | never written / 8.1 GB | 122–126 GB / 8.1 GB |
| `markDuplicatesAndSort` / BQSR, task-hours summed over all calls | 2.5 / 11.9 | 0.8 / 6.3 | 0.8 / 6.3 |
| `germlineExome` span | 6.1 h | 2.4 h | 2.7 h |
| `generateFdaMetrics` span | 8.5 h | 19.8 h | 19.8 h |

The critical path in every run is the RNA branch (33 h), then the FDA
metrics. The FDA unaligned-read statistics (`unalignedSeqFdaStats`, `fastqc`)
read the complete input FASTQs, 154 GB for this WGS pair. They account for
the whole wallclock difference from the exome. The added alignment work in
`somaticExome` finishes about 20 h before the RNA branch.

The two `wgs_mode` runs produced the same PASS somatic calls, HLA calls and
pVACseq tiers. Their somatic VCFs differ in one record: a filtered
(`MAPQ0;SOMATIC_LLR`) call in TBC1D3F, where one normal read pair with
about 20 equal-best placements was aligned to a different copy. The pVACseq
tables differ only in the third decimal of RNA expression, which comes from
the unchanged RNA branch.

Results against the SEQC2 v1.2.1 somatic truth set. The comparison is
restricted to high-confidence regions within xGen targets ± 100 bp (69.3 Mb;
960 SNVs, 37 indels) and uses PASS calls only:

| Run | Type | Truth n | Calls n | TP | FP | FN | Recall | Precision | F1 |
|---|---|---|---|---|---|---|---|---|---|
| Exome | SNV | 960 | 718 | 599 | 119 | 361 | 0.624 | 0.834 | 0.714 |
| WGS, `wgs_mode` | SNV | 960 | 681 | 680 | 1 | 280 | 0.708 | 0.999 | 0.829 |
| Exome | Indel | 37 | 40 | 18 | 22 | 19 | 0.486 | 0.450 | 0.468 |
| WGS, `wgs_mode` | Indel | 37 | 29 | 14 | 15 | 23 | 0.378 | 0.483 | 0.424 |

The comparison favors the WGS run. SEQC2 derived the truth set partly from
`WGS_FD_T_1` itself, and the exome comes from a different HCC1395 culture.
What the result does show is that `wgs_mode` loses no detectable SNV
sensitivity inside the targets. The indel counts are too small to rank the
two runs.

- **HLA class I:** the consensus is identical in both runs (A\*29:02 hom,
  B\*45:01/B\*82:02, C\*06:02 hom).
- **HLA class II:** the consensus differs. WGS calls DQA1\*03:01/03:03 and
  DRB1\*04:03 hom; the exome calls DQA1\*03:03 hom and DRB1\*04:05 hom. The
  filter is not the cause: in the WGS normal, the unfiltered and filtered
  alignments hold the same 906,744 records in the typers' extraction regions
  (MHC plus the HLA and MHC alt contigs) and the same 4,104,743 unmapped
  records, so the HLA typers received identical input. The difference comes
  from the WGS data: the capture exome has more HLA evidence (OptiType used
  1,748 reads in the exome normal against 449 in the WGS normal; 10,006 exome
  reads map to HLA contigs against 4,888 in WGS), and the exome is from a
  different HCC1395 culture. Treat class II calls from WGS at this depth with
  caution.
- **pVACseq MHC class I:** 17 of the exome's 20 `Pass`-tier candidates are
  also `Pass` in WGS, with the same peptide and allele. A further one is in
  the SEQC2 truth set and is called in WGS, but tiered `Subclonal`. The
  remaining two are absent from the SEQC2 truth set and from its all-caller
  superset.

### CNVkit: filter and method

Three CNVkit 0.9.9 runs on the same HCC1395 WGS tumor and normal reads (the
aligner output before and after filtering, with the workflow's baits,
reference and defaults), compared over 221,351 autosomal target bins:

| Comparison | Isolates | Segment log2 correlation | Same loss/neutral/gain call | Opposite calls |
|---|---|---|---|---|
| `amplicon` on unfiltered vs filtered reads | the filter | 1.000 | 100% | 0 |
| `wgs` vs `amplicon`, both on unfiltered reads | the CNVkit method | 0.950 | 87.2% | 95 bins (0.04%) |
| `wgs` on unfiltered reads vs `wgs_mode`'s CNVkit | both | 0.950 | 87.2% | 95 bins (0.04%) |

Calls use CNVkit's default thresholds (loss below −0.25, gain above 0.2).
`amplicon` on the filtered reads gives bit-identical bin values to `amplicon`
on the full genome. Against whole-genome CNVkit, `amplicon` calls neutral in
15,171 bins that `wgs` calls loss and in 7,649 it calls gain, and it
segments more coarsely (454 segments against 2,698). Whole-genome copy number
in `wgs_mode` would need a CNV caller that reads the alignment before the
filter.

### Filter checks

Test data: a 30x WGS normal slice (a chr17 window, part of the MHC and 20,000
unplaced unmapped reads; 275,413 complete pairs, 550,941 records), grouped by
read name as the aligner writes it, with the xGen bait and target lists.

| Check | Result |
|---|---|
| Records kept by the in-pipe filter | 255,718 (127,815 templates) |
| Same records as `samtools view -L` (names) plus `-f 4` (names), then `-N` | identical record stream, same order |
| Same records as an independent pysam implementation | identical |
| Incomplete pairs in the output | 0 |
| Task command run in `mgibio/alignment_helper-cwl:2.2.1` (real `samblaster`, `samtools`) with `restrict_to_bed` set | 255,718 records |
| Same command with `restrict_to_bed` unset | all 550,941 records pass through |
| Picard `SamToFastq` on the naive `samtools view -L` output | fails, 7,474 unpaired mates |
| Contig-name mismatch, space-delimited BED, malformed HLA region, padding below the calling padding | `wgsRegionsBed` fails with a message |

Synthetic templates, each decided the same way by the Perl filter, the pysam
implementation and the `samtools` reference:

| Template | Decision |
|---|---|
| Primaries off target, supplementary in a region | kept |
| Primaries off target, secondary in a region | kept |
| Both mates off target, no other records | dropped |
| Unmapped read whose mate maps off target | kept |
| Alignment that reaches a region only through a deletion (`50M1000D50M`) | kept |
| Alignment ending exactly where a region starts | dropped |
| Alignment starting on a region's last base | kept |
| Fully unmapped pair | kept |

The padded region set covers 185 Mb, 5.75% of the reference.
