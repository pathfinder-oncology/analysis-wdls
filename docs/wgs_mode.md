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

## Option 1: `wgs_mode` in the workflow

Set `immuno.wgs_mode: true`. The workflow then:

1. builds a region BED (`tools/wgs_regions_bed.wdl`): the union of
   `bait_intervals` and `target_intervals`, each padded by
   `wgs_region_padding` (default 250 bp), plus the MHC
   (chr6:29836259-33148325) and every HLA / chr6 alt contig in the reference;
2. aligns each read group as usual, then keeps every template that has any
   alignment record (primary, supplementary or secondary) in those regions,
   plus every unmapped read and its mate
   (`tools/restrict_to_regions.wdl`). The aligner output is grouped by read
   name, so the step streams it three times: to collect the names of
   in-region templates (`-L`), to collect the names of unmapped reads
   (`-f 4`), and to keep every record with those names (`-N`). It needs no
   sort or index, and it preserves the input order;
3. continues unchanged: merge, duplicate marking, BQSR, calling, HLA typing.

The step applies to the tumor and normal alignments in `somaticExome`. FASTQ
and BAM inputs are handled the same way. Alignment still runs on the full
genome; every step after it sees exome-sized data.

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
- CNVkit uses target bins only (see above). Its copy-number calls have not
  yet been compared against a hybrid-mode exome run of the same patient.
- `wgs_mode` keeps a template if any of its records lies in the regions,
  including when the only in-region record is supplementary or secondary, as
  an exome library would contain the captured fragment. (`sequenceAlignAndTag`
  runs `bwa-mem2 mem` without `-a`, so it writes no secondary records.) The
  prefilter script `scripts/wgs_target_prefilter.sh` (option 2) leaves such
  templates out: it fetches primary records only (`-F 0x900`), and their
  primary records lie outside the regions.
- `wgs_mode` keeps every unmapped read and its mate. The prefilter script keeps
  unplaced unmapped pairs (the index's `*` bin) only: an unmapped read whose
  mate maps outside the regions is placed at that mate's position, and reaching
  it would mean reading the whole file.

### Costs that remain

- Alignment runs on the full genome, once for the tumor and once for the
  normal.
- `restrictToRegions` localizes each lane's full aligned BAM and reads it
  three times: the `-L` name pass, the `-f 4` name pass, and the `-N` pass.

## Option 2: `scripts/wgs_target_prefilter.sh` before the workflow

If the genome is already aligned (a vendor BAM/CRAM), run the prefilter before
`immuno` to skip full-genome alignment:

```bash
scripts/wgs_target_prefilter.sh \
  -i tumor_wgs.bam \
  -L IDT_xGen_Lockdown_Exome_v1.baits.plusEnsemblCDS.2.interval_list \
  -L IDT_xGen_Lockdown_Exome_v1.targets.plusEnsemblCDS.2.interval_list \
  -o out/tumor -@ 8
```

For each read group the script writes complete R1/R2 FASTQs, plus
`out/tumor.sequences.yaml`, which holds ready-to-paste `tumor_sequence`
entries with the original `@RG` lines. It uses `samtools view
--fetch-pairs`, so it needs a coordinate-sorted, indexed input (tested on
samtools 1.16.1, the workflow's `mgibio/samtools-cwl:1.16.1` image, and 1.21).
It exits non-zero if:

- an interval file yields no tab-delimited intervals, or names a contig
  missing from the input header;
- `--hla-region` is not `CHROM:START-END`;
- R1 and R2 disagree, or a record appears twice;
- any record carries a read group not listed in the header;
- singletons exceed `--max-singleton-fraction`.

`wgsRegionsBed` applies the same interval and `hla_region` checks.
Because mate fetching makes random reads, run it against a local copy of the
BAM. Run against `gs://` URLs, it was impractically slow.

The FASTQs are realigned by `immuno`, so the source alignment can use any
GRCh38 reference whose contig names match the interval lists.

## Validation

### End-to-end run: HCC1395 WGS

Public data: the SEQC2 HCC1395 / HCC1395BL WGS replicate `WGS_FD_T_1` /
`WGS_FD_N_1` (550 M and 570 M read pairs, about 53x). The reference run is a
full `immuno` run on the Griffith lab's HCC1395 exome with the same RNA,
intervals (xGen Lockdown v1), references, pVACtools 6.0.5 settings and bundle
(v1.5.1 with SSD disks and on-demand long tasks). Only the DNA assay and
`wgs_mode` differ. Both ran on Cromwell 88 with GCP Batch, with call caching off.

| | Exome | WGS, `wgs_mode` |
|---|---|---|
| Wallclock | 42.4 h | 52.8 h |
| vCPU-hours | 907 | 1,069 |
| Billed cost | $52.23 | $56.07 |
| Aligned BAM per sample, before and after `restrictToRegions` | n/a | 122 GB → 8.1 GB (tumor), 126 GB → 8.1 GB (normal) |
| `restrictToRegions` per sample | n/a | 1.8–1.9 h |
| `sequenceAlignAndTag`, task-hours summed over all calls | 2.0 | 11.7 |
| `markDuplicatesAndSort` / BQSR, task-hours summed over all calls | 2.5 / 11.9 | 0.8 / 6.3 |
| `germlineExome` span | 6.1 h | 2.7 h (reuses the somatic normal) |
| `generateFdaMetrics` span | 8.5 h | 19.8 h |

The critical path in both runs is the RNA branch (33 h), then the FDA
metrics. The FDA unaligned-read statistics (`unalignedSeqFdaStats`, `fastqc`)
read the complete input FASTQs, 154 GB for this WGS pair. They account for
the whole wallclock difference. The added alignment work in `somaticExome`
finishes about 20 h before the RNA branch.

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
  region BED contains the whole MHC and all 525 HLA contigs, so the filter
  kept every read aligned there and every unmapped read. A pair whose reads
  both aligned elsewhere, for example to a paralog, was dropped; read counts
  in the unfiltered and filtered BAMs were not compared. The capture exome has more HLA evidence: OptiType used
  1,748 reads in the exome normal against 449 in the WGS normal, and 10,006
  exome reads map to HLA contigs against 4,888 in WGS. Treat class II calls
  from WGS at this depth with caution.
- **pVACseq MHC class I:** 17 of the exome's 20 `Pass`-tier candidates are
  also `Pass` in WGS, with the same peptide and allele. A further one is in
  the SEQC2 truth set and is called in WGS, but tiered `Subclonal`. The
  remaining two are absent from the SEQC2 truth set and from its all-caller
  superset.

### Filter unit checks

Both approaches were checked on a 30x WGS normal slice: a chr17 window, part
of the MHC and 20,000 unplaced unmapped reads, 275,413 complete pairs in all.
With the xGen bait and target lists:

| Check | Result |
|---|---|
| Templates kept by the script | 127,810 |
| Templates kept by `restrictToRegions` | 127,815: the script's 127,810 plus 5 unmapped reads whose mates map outside the regions |
| Unmapped reads (`-f 4`) kept by `restrictToRegions` | 40,007 of 40,007 |
| Templates with a primary record in the regions that were missing | 0 |
| Script templates explained by neither the regions nor the unplaced bin | 0 |
| Incomplete pairs in either output | 0 |
| R1/R2 read names, line by line (script) | identical |
| Read-name grouping and order (`restrictToRegions`) | preserved |
| Picard `SamToFastq` (strict) on the `restrictToRegions` output | succeeds |
| Picard `SamToFastq` on the naive `samtools view -L` output | fails, 7,474 unpaired mates |
| Contig-name mismatch, space-delimited BED, malformed HLA region | each fails with a message (script and `wgsRegionsBed`) |

The test data holds no secondary alignments and no template whose only
in-region record is supplementary, so those two paths are not exercised.

The padded region set covers 185 Mb, 5.75% of the reference.
