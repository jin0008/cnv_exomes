# cnv_exomes

Copy number variant (CNV) calling from germline exomes with **ExomeDepth**, **GATK gCNV** and **cn.mops**.
Choose one, two or all three. The pipeline finds the capture kit and the sex of each sample, groups
the samples, runs the callers and merges the calls into one ranked and filtered table.
hg38 only. Research use only. [한국어 설명서](README.ko.md)

## What you need

- Linux with conda, about 6 GB of disk for the environments, and 32 GB of memory or more for gCNV
- BAM or CRAM files aligned to hg38 with `chr` names, duplicates marked, indexed, one sample per file
- the target BED (hg38) of each capture kit, from the manufacturer
- **at least 5 samples made with the same kit**, best from the same laboratory and time.
  The method compares samples with each other, so a single exome cannot be called

## Install

```bash
git clone https://github.com/jin0008/cnv_exomes.git
cd cnv_exomes
cp config.example.sh config.local.sh     # then set REF, and GATK if you want gCNV
bash setup_env.sh tools r                # samtools, bedtools, Python, ExomeDepth, cn.mops
bash get_resources.sh                    # public annotation files, about 15 MB
```

For gCNV also download and unpack a release from
[github.com/broadinstitute/gatk](https://github.com/broadinstitute/gatk/releases) (tested with
4.7.0.0 and Java 21), set `GATK` in `config.local.sh`, and run `bash setup_env.sh gcnv`.

`REF` is the FASTA the BAM files were aligned to, with its `.fai` and `.dict`:

```bash
samtools faidx ref.fasta
gatk CreateSequenceDictionary -R ref.fasta
```

## Run

All samples made with one kit, BAM files in one folder:

```bash
bash run_cnv.sh --input bam_folder --bed my_kit.hg38.bed --out results
```

The pipeline asks which callers to run. To choose them in the command:

```bash
bash run_cnv.sh --input samples.tsv --kits kits.tsv --out results --callers exomedepth,gcnv
```

Look at the kits, sexes and batches first, without calling anything:

```bash
bash run_cnv.sh --input samples.tsv --kits kits.tsv --out results --check
```

A stopped run continues when the same command is given again. A caller can be added later: give the
same command with all the callers you want in the result. Use a new `--out` when the sample list, a
BED or a setting changes.

### Sample table

Tab-separated with a header. **Only `bam` is needed.** See `examples/samples.tsv`.

| Column | Meaning | If empty |
|---|---|---|
| `bam` | BAM or CRAM file. Relative paths start at the table | |
| `sample` | name | file name up to the first dot |
| `kit` | name from the kit table | found from the coverage |
| `sex` | F or M | found from the coverage |
| `family` | the same value for relatives | treated as unrelated |
| `call` | `yes`, `reference` (helps the callers, is not reported) or `no` | `yes` |
| `gvcf` | single-sample VCF or gVCF with `.tbi`, to check calls against heterozygous SNVs | check is skipped |

Fill in `family` if there are relatives. They share real CNVs, and would otherwise hide each other's.

### Kit table

Tab-separated with the columns `kit` and `bed`, one line per kit. See `examples/kits.tsv`.

## Which callers, for how many samples

| Samples with the same kit | ExomeDepth | cn.mops | GATK gCNV |
|---|---|---|---|
| fewer than 5 | no | no | no |
| 5 | yes | no | no |
| 6 to 9 | yes | yes | no |
| 10 to 29 | yes | yes | yes, but misses more and is less certain |
| 30 or more | yes | yes | yes |

These limits are set in `config.sh`. They are practical choices, not published cut-offs. A caller that
needs more samples is skipped for that kit, and the plan printed before calling says so.

- **ExomeDepth** is the best start for a small set.
- **GATK gCNV** is the strongest partner for a larger set, and the slowest.
- **cn.mops** with its default exome settings finds few one-copy changes. It is extra support, and its
  silence says nothing against a call.

### What to expect from a small set

Subsets of one Twist cohort were run again and compared with the run of the whole cohort (566 and 29
samples). This compares the pipeline with itself. The calls were not validated in the laboratory.

| Subset | Callers | HIGH calls of the whole cohort found again as HIGH or MEDIUM |
|---|---|---|
| 10 samples of one coverage batch | all | 12 of 12 |
| 12 samples of another batch | all | 7 of 8 |
| 8 samples | ExomeDepth, cn.mops | 3 of 12, and 5 more as LOW |

A small set cannot tell which CNVs are common. In the set of 12, 6 of the 13 HIGH calls were filtered as
common in the whole cohort. Check candidates in gnomAD SV, DGV or your own controls.

## How samples are grouped

1. **Kit.** For every pair of kits, the coverage of chr20 to chr22 is compared in the regions only one
   of them targets. If the result is not clear, the pipeline stops and lists the samples in
   `kit_check.tsv`, and you give their kit in the table. It can only find kits that are in your kit table.
2. **Sex.** From single-copy genes on chrY, and chrX compared with the other samples of the same kit.
   Samples that fit neither XX nor XY are called on the autosomes only. If a given sex disagrees with the
   coverage, the coverage is used and `qc_note` says so. Check these samples, they may be swapped.
3. **Batch.** Up to 200 samples of one kit stay together. Larger kits are split into batches with similar
   coverage. ExomeDepth does not use batches, it picks the best matching references for each sample.

chrX and chrY are compared within the same sex by ExomeDepth and cn.mops (each needs 5 and 6 samples of
that sex). gCNV models the sex itself. Kits are never mixed.

## Results

In `results/results/`:

| File | Content |
|---|---|
| `cnv_results.xlsx` | the ranked calls and the sample QC as a workbook |
| `cnv_filtered.tsv` | HIGH and MEDIUM calls |
| `cnv_all.tsv` | every call with its flags. Nothing is deleted |
| `raw_calls.tsv` | calls of each caller before merging |
| `sample_qc.tsv` | calls per caller, correlation with the ExomeDepth reference, noisy callers |

Positions are 0-based, half-open, like BED. A reference correlation (`exomedepth_ref_cor`) below 0.97
means that the sample has no good match among the others, and its calls should be read with care.

**HIGH**: at least two callers pass their cut-off and the call has three or more bins.
**MEDIUM**: two callers with fewer bins, or one caller with strong evidence (gCNV with three or more
bins, or ExomeDepth with BF >= 50 and five or more bins). **LOW**: the rest.
**FILTERED**: see the flags. Without gCNV no call is ranked above MEDIUM, so look at MEDIUM and LOW too.

Cut-offs: ExomeDepth log10 BF >= 10 and read ratio <= 0.75 or >= 1.25; gCNV the size-dependent QS
cut-offs of Babadi et al. 2023 (Nat Genet 55:1589); cn.mops read ratio <= 0.7 or >= 1.3. Calls of one
sample that share at least half of the shorter call are joined.

| Flag | Meaning | Effect |
|---|---|---|
| NO_CALLER_PASS | no caller reaches its cut-off | FILTERED |
| COMMON_COHORT | in more than 1% of families of the kit, and at least 3 families | FILTERED |
| COMMON_DGV | matches a DGV variant with frequency >= 1% in a study of >= 500 people | FILTERED |
| HARD_REGION | half of the bins in segmental duplications, low mappability, blacklist or centromere, or in the HLA region | FILTERED |
| SNV_AGAINST | heterozygous SNVs inside a deletion, or balanced alleles inside a three-copy duplication | FILTERED |
| SAMPLE_OUTLIER | two or more callers make far more calls than in other samples of the kit | LOW |
| CONFLICT | another caller reports the opposite type | LOW |
| GCNV_MANY_RAW | more than 200 raw gCNV calls, or more than 35 with QS > 20 (Babadi et al.). Not used if it applies to most samples of the kit | at most MEDIUM |
| NO_GCNV | no gCNV calls for this kit | at most MEDIUM |

### Annotation columns

Four columns stand beside the genes. One call is always one row, whatever the number of genes.

| Column | Content | Needs |
|---|---|---|
| `exons` | exons of the MANE Select transcript inside the call: `GENE:ex2-5/12` is exons 2 to 5 of 12 | nothing more |
| `OMIM` | OMIM diseases and inheritance of the genes whose coding part the call touches | AnnotSV |
| `gnomad_af` | total allele frequency (AF) of the matching gnomAD v4.1 SV. Empty: no match | `bash get_resources.sh gnomad` (1.35 GB download) |
| `ACMG_class` | 1 benign, 2 likely benign, 3 uncertain, 4 likely pathogenic, 5 pathogenic | AnnotSV |

- A gnomAD variant matches if it has the same type and shares at least half of the capture bins with the
  call, both ways. Of several matches the highest AF is shown. Multiallelic CNV sites are not included.
- The real breakpoints lie somewhere between the captured exons, and exons without a target are not seen.
  UTR exons count in the numbering.
- `ACMG_class` is computed by AnnotSV from the position and type alone. It says nothing about whether the
  call is real (that is the tier), nor about the phenotype. Check class 4 and 5 by hand, above all
  duplications inside one gene.
- None of these columns changes the tier.

In a set of patients with the same disease, COMMON_COHORT can hide a recurrent disease CNV. Look up
your genes in `cnv_all.tsv` whatever their rank.

### Optional settings in `config.local.sh`

- `GENE_PANEL_BED`: BED of your genes of interest. Sets `panel_gene` and adds panel sheets to the
  workbook, one of them (`panel_DEL_review`) with weak one- and two-exon deletions that missed the
  cut-offs. They are signals to confirm by another method, not calls.
- `DGV`: the hg38 variants table from [dgv.tcag.ca](http://dgv.tcag.ca/dgv/app/downloads), for COMMON_DGV.
- `GNOMAD_SITES`: file path where `get_resources.sh gnomad` keeps the full gnomAD SV file. By default only a
  small table (10 MB) is kept.
- `ANNOTSV`: folder of an [AnnotSV](https://github.com/lgmgeo/AnnotSV) installation with its human annotation
  files, for `OMIM` and `ACMG_class`.
- `GCNV_JOBS`, `GCNV_THREADS`, `CPU_JOBS`, `COUNT_JOBS`: lower them if memory runs out.

## Limits

- Calls below three bins are unreliable, and real single-exon deletions are often missed.
- Mosaic CNVs, balanced rearrangements and exact breakpoints cannot be found this way.
- Genes in segmental duplications (for example OPN1LW/OPN1MW, SMN1/SMN2) need dedicated tools.
- Confirm every reported CNV by a look at the reads and an independent test (MLPA, qPCR, array).

## Tests

```bash
python3 tests/test_combine.py && python3 tests/test_input.py && python3 tests/test_annotate.py
```

## Privacy

Output folders hold sample-level data. Keep them outside the repository, and check `git status` before a
commit. `config.local.sh` and `local/` are ignored by git.

## References

ExomeDepth: Plagnol et al. 2012, Bioinformatics 28:2747. GATK gCNV: Babadi et al. 2023, Nat Genet
55:1589. cn.mops: Klambauer et al. 2012, Nucleic Acids Res 40:e69. Mappability: Karimzadeh et al. 2018,
Nucleic Acids Res 46:e120. Blacklist: Amemiya et al. 2019, Sci Rep 9:9354.

## License

MIT, see [LICENSE](LICENSE). ExomeDepth, GATK, cn.mops and the annotation files have their own licenses.
