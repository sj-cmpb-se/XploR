
<p align="center">
<img src="man/figures/logo.png" alt="XploR logo" height="150" />
</p>

**XploR** is an R package for **large-scale, allele-specific copy-number
analysis of tumor-only whole-exome sequencing (WES) data**. It was
developed for clinical-grade analysis of **FFPE** specimens and works
equally on fresh-frozen (FF) material. XploR combines the read-depth
signal with allelic imbalance (B-allele frequency, BAF) of germline
heterozygous SNPs to

- refine segment breakpoints with allelic information,
- estimate **tumor purity** and **ploidy** (as a diploid-coverage scale
  factor) from a likelihood grid,
- call **integer, allele-specific copy number** (major/minor),
  LOH/CN-LOH, and sub-clonal events with a cancer-cell fraction (CCF),
- report ISCN-style cytogenetic annotations, gene overlap, DNA index,
  segment- and sample-level quality control and plots,
- and let an analyst **re-run the calls** with a different purity/ploidy
  window or a manually chosen diploid reference region.

XploR targets events of **≥ 5 Mb** (arm-level and large segmental gains,
losses, CN-LOH, aneuploidy, hyper-/hypodiploidy). It is not a
focal/small-CNV caller. WGS input works (the inputs are the same kinds
of files) but is not the focus of the package.

------------------------------------------------------------------------

## 🚧 Project status

*XploR is under active development; some features may change.* Bug
reports, feature requests and feedback are very welcome – please open an
[issue](https://github.com/sj-cmpb-se/XploR/issues).

------------------------------------------------------------------------

## Contents

- [Features](#features)
- [How XploR fits into a pipeline](#how-xplor-fits-into-a-pipeline)
- [Installation](#installation)
- [Quick test run](#quick-test-run)
- [Prepare input files](#prepare-input-files)
- [Prepare reference files](#prepare-reference-files)
- [Run XploR step by step](#run-xplor-step-by-step)
- [FF versus FFPE samples](#ff-versus-ffpe-samples)
- [Algorithm](#algorithm)
- [Output](#output)
- [Model selection and rerun](#model-selection-and-rerun)
- [Advanced parameters](#advanced-parameters)
- [Limitations](#limitations)
- [Full function and parameter list](#full-function-and-parameter-list)

------------------------------------------------------------------------

## Features

- Tumor-only: no matched normal needed; uses a **panel of normals
  (PoN)** for coverage (GATK) and for allelic data (XploR).
- Coverage-based segments from GATK are **re-segmented using allelic
  imbalance** (CBS on a SNP-density-adaptive MAF track).
- **PoN-calibrated BAF model**: tumor BAF of each segment is compared
  with the BAF of normals in the same region (balanced vs. imbalanced),
  including a depth-dependent beta-binomial dispersion.
- **Purity × ploidy grid search** (1 650 models by default) with a
  likelihood that models major/minor allele state, clonality and a
  parsimony prior; final model chosen with coverage/allelic concordance.
- Three automatic modes: `Coverage + MAF`, `Coverage` (no usable allelic
  signal), `Diploid` (no CNV signal).
- Segment-level `PASS/FAILED/EXCLUDE` flags and sample-level QC
  (coverage MAD and peaks, SNP support, chromosome pass fraction).
- Fully **parameterised** (all thresholds are function arguments with
  documented defaults).
- Re-run with user-defined purity / scale-factor range or diploid
  region, no recomputation of likelihoods.
- Cytoband (ISCN) and gene annotation, DNA index (script), IGV tracks
  (script), CNV plot, model-selection plots.
- Companion interactive viewer for model evaluation:
  [XploR_Be4rerun](https://github.com/sj-cmpb-se/XploR_Be4rerun).

## How XploR fits into a pipeline

    reads ─► alignment (e.g. DRAGEN) ─► BAM
              │
              ├─► GATK CollectReadCounts ─► DenoiseReadCounts (GATK PoN) ─► ModelSegments ─► CallCopyRatioSegments
              │         sample.counts          sample.denoisedCR.tsv            sample.cr.seg       sample.called(.igv).seg
              └─► GATK CollectAllelicCounts (population SNPs)   or   DRAGEN B-allele counts
                        sample.allelic_counts                          sample.tumor.ballele.counts.gz
                                                    │
                                                    ▼
       RunAIsegmentation ─► RunModelLikelihood ─► AnnotateSegments ─► RunPlotCNV ─► BafQC   (+ RerunCNV when needed)

XploR therefore **starts after GATK/DRAGEN** and needs four per-sample
files and two reference sets (see [Prepare input
files](#prepare-input-files) and [Prepare reference
files](#prepare-reference-files)).

## Installation

XploR depends on several Bioconductor packages (`DNAcopy`,
`GenomicRanges`, `IRanges`); install them first.

``` r
install.packages(c("devtools", "BiocManager"))
BiocManager::install(c("DNAcopy", "GenomicRanges", "IRanges"))
devtools::install_github("sj-cmpb-se/XploR")
```

`hdf5r` is only required for `PonProcess()` (reading the GATK PoN HDF5
file).

## Quick test run

Example inputs are in `inst/extdata`. `RunExamplePipeline()` runs
segmentation → likelihood/model selection → annotation → plot → QC.
Building a panel of normals is not part of the test run (see [Prepare
reference files](#prepare-reference-files)).

``` r
library(XploR)
RunExamplePipeline(out_dir = "/path_to_output_dir")   # default: a temporary directory
```

> **Note:** the allelic PoN must have been built with the current
> `PONAIprocess()` (it must contain the `pon_bafs` column). Files
> produced by earlier versions are rejected with an explanatory error –
> rebuild them.

------------------------------------------------------------------------

## Prepare input files

### 1. GATK (tumor-only) outputs

Run the GATK somatic CNV workflow in tumor-only mode (read-count PoN).
The settings used in our WES production pipeline (GATK 4.2.2.0) were:

``` bash
gatk CollectReadCounts -L preprocessed.interval_list --input tumor.bam --reference ref.fa \
     --format TSV --interval-merging-rule OVERLAPPING_ONLY --output sample.counts
gatk CollectAllelicCounts -L snp.interval_list --input tumor.bam --reference ref.fa \
     --minimum-base-quality 20 --output sample.allelic_counts
gatk DenoiseReadCounts --input sample.counts --count-panel-of-normals cnv.pon.hdf5 \
     --standardized-copy-ratios sample.standardizedCR.tsv --denoised-copy-ratios sample.denoisedCR.tsv
gatk ModelSegments --denoised-copy-ratios sample.denoisedCR.tsv --allelic-counts sample.allelic_counts \
     --output out --output-prefix sample          # + non-default settings, see below
gatk CallCopyRatioSegments --input out/sample.cr.seg --output sample.called.seg
```

`ModelSegments` non-default settings in our pipeline:
`--minimum-total-allele-count-case 0`,
`--minimum-total-allele-count-normal 30`,
`--genotyping-homozygous-log-ratio-threshold -10.0`,
`--genotyping-base-error-rate 0.05`,
`--maximum-number-of-segments-per-chromosome 1000`,
`--kernel-variance-copy-ratio 0.3`,
`--kernel-variance-allele-fraction 0.2`,
`--number-of-changepoints-penalty-factor 5`,
`--minor-allele-fraction-prior-alpha 25`,
`--smoothing-credible-interval-threshold-{copy-ratio,allele-fraction} 3.0`.
`CallCopyRatioSegments` used the neutral bounds 0.9–1.1 and z-score
thresholds of 2.0. Please see the [GATK
website](https://gatk.broadinstitute.org/).

Files that XploR reads:

| Argument | File                    | Description                                                                                        |
|----------|-------------------------|----------------------------------------------------------------------------------------------------|
| `cov`    | `sample.counts`         | GATK read counts (`CONTIG, START, END, COUNT`)                                                     |
| `cr`     | `sample.denoisedCR.tsv` | denoised log2 copy ratio per interval (`LOG2_COPY_RATIO`)                                          |
| `seg`    | `sample.called.igv.seg` | GATK called copy-ratio segments (`Sample, Chromosome, Start, End, Num_Probes, Call, Segment_Mean`) |
| `ai`     | allelic counts          | per-SNP ref/alt counts; see below                                                                  |

### 2. Allelic count files (`aitype`)

| `aitype` | Software                    | Required columns                                                                                     | Typical name                     |
|----------|-----------------------------|------------------------------------------------------------------------------------------------------|----------------------------------|
| `gatk`   | GATK `CollectAllelicCounts` | `CONTIG, POSITION, REF_COUNT, ALT_COUNT, REF_NUCLEOTIDE, ALT_NUCLEOTIDE`                             | `sample.allelic_counts`          |
| `dragen` | Illumina DRAGEN             | `contig, start, stop, refAllele, allele1, allele2, allele1Count, allele2Count, allele1AF, allele2AF` | `sample.tumor.ballele.counts.gz` |
| `other`  | e.g. samtools-based         | tab-separated with header: `Chromosome, Pos, REF_COUNT, ALT_COUNT`                                   | –                                |

SNPs are filtered to total depth ≥ `minsnpcov` (20) and both alleles
observed. Use a population-SNP list for the SNP positions (we used
common SNPs with AF \> 0.1). Chromosome names are expected **without**
the `chr` prefix.

### 3. Sex

Provide `gender = "female"` or `"male"`. If it is unknown, use
`gender = "unknown"` – `Runcheckgender()` (or `RunAIsegmentation`)
infers sex from X versus autosome baseline coverage (male if X ≤
autosome / `genderratio`, default 1.5). If the stated sex differs from
the coverage-inferred one, the stated sex is used and the X segments are
re-centred.

------------------------------------------------------------------------

## Prepare reference files

> **Male and female references are built separately.** If you analyse
> FFPE specimens, include FFPE normals in the PoNs (our production PoNs
> mix FF and FFPE normals).

### A. GATK read-count PoN → whitelist / blacklist / detectable edges

Create the GATK panel of normals (`CreateReadCountPanelOfNormals`) per
sex. `PonProcess()` converts the HDF5 PoN into

- **whitelist BED** – intervals retained in the PoN,
- **blacklist BED** – intervals removed by GATK,
- **detectable-edge file** – first/last detectable cytoband of each
  chromosome arm (used for ISCN annotation).

``` r
PonProcess(pon_file = "gatk.pon.hdf5",
           blacklist_bed = "blacklist.bed", whitelist_bed = "whitelist.bed",
           cytoband = cytoband, detectable_edge = "edge.txt", gender = "female")
```

### B. Allelic PoN (`PONAIprocess`)

`ai_pon_file` is a text file listing one normal allelic-count file per
line (GATK, DRAGEN or other format; sample ID is taken from the file
name). `PONAIprocess()` bins the normals exactly like tumors, stores the
per-bin normal BAF/MAF distributions (`pon_ref`) and estimates the
depth-stratified beta-binomial over-dispersion (`theta_fit`).

``` r
PONAIprocess(ai_pon_file = "pon_ai_files.txt", aitype = "gatk", gender = "female",
             output = "pon_dir", prefix = "XploR_PON_WES_female")   # -> XploR_PON_WES_female_PON_AI.Rdata
```

| Parameter                                                                | Default                   | Description                                                  |
|--------------------------------------------------------------------------|---------------------------|--------------------------------------------------------------|
| `minsnpcov`                                                              | 20                        | minimum SNP depth                                            |
| `maxgap` / `minbinsize` / `maxbinsize` / `snpnum`                        | 2 Mb / 0.5 Mb / 5 Mb / 30 | binning of normal SNPs (production PoN used the same values) |
| `targetbins`, `minrowsperstratum`, `minuniquebins`, `maxbins`, `minbins` | 8, 2000, 100, 10, 3       | choice of the number of depth strata for θ                   |
| `thetamin`, `thetamax`                                                   | 0, 0.2                    | clamp of the dispersion estimate                             |

### C. Annotation resources

Cytoband (UCSC `cytoBand`) and gene region files are shipped in
`inst/extdata` (hg19 / RefSeq curated):

``` r
cytoband <- system.file("extdata", "hg19_cytoBand.dat", package = "XploR")
gene     <- system.file("extdata", "RefSeqCurated.genePred.gene_region.txt", package = "XploR")
```

------------------------------------------------------------------------

## Run XploR step by step

### 1. Segmentation with allelic imbalance — `RunAIsegmentation()`

``` r
RunAIsegmentation(
  seg = seg, cov = cov, cr = cr, ai = ai, ai_pon = ai_pon,
  gender = "female", sampletype = "ffpe",          # "ff" or "ffpe"
  aitype = "gatk", out_dir = out_dir, prefix = prefix)
```

Main arguments (all others: [Advanced
parameters](#advanced-parameters)):

| Parameter                                                  | Default                              | Description                                                                                                                                   |
|------------------------------------------------------------|--------------------------------------|-----------------------------------------------------------------------------------------------------------------------------------------------|
| `seg`, `cov`, `cr`, `ai`, `ai_pon`                         | required                             | input files described above and the allelic PoN `.Rdata`                                                                                      |
| `gender`                                                   | required                             | `"male"`, `"female"` or `"unknown"`                                                                                                           |
| `sampletype`                                               | required                             | `"ff"` or `"ffpe"`; selects the default coverage-noise QC cutoffs (below)                                                                     |
| `aitype`                                                   | `"gatk"`                             | allelic count format: `"gatk"`, `"dragen"`, `"other"`                                                                                         |
| `segmethod`                                                | `"cbs"`                              | `"cbs"` (recommended) or `"merge"` (rule-based stepwise merge)                                                                                |
| `cbssmooth`                                                | `"yes"`                              | smooth outlier bins before CBS                                                                                                                |
| `mergecov` / `mergecovminsize`                             | 0.05 / 500 000                       | merge adjacent GATK segments with segment-mean difference ≤ `mergecov` and same call; drop/merge segments smaller than `mergecovminsize`      |
| `snpmin`                                                   | 4                                    | minimum informative SNPs (segments need `snpminfactor × snpmin`, default 8, to be PASS)                                                       |
| `mergeai`                                                  | 0.05                                 | MAF difference threshold of `"merge"` mode                                                                                                    |
| `minsnpcov`                                                | 20                                   | minimum SNP depth                                                                                                                             |
| `snpnum` / `minbinsize` / `maxbinsize` / `maxgap`          | 20 / 500 000 / 1 000 000 / 2 000 000 | MAF binning: ~`snpnum` SNPs per bin spanning 0.5–1 Mb, split at gaps                                                                          |
| `bafminproportion` / `bafminseparationsd`                  | 0.3 / 1.1                            | peak weight and separation (in SD) needed for a two-peak BAF model                                                                            |
| `mafqcweightcutoff`                                        | 0.35                                 | minimum weight of the main MAF component for PASS                                                                                             |
| `covmadcutoff1` / `covmadcutoff2`                          | `NULL` → by `sampletype`             | coverage MAD ≥ cutoff1 fails; cutoff2 ≤ MAD \< cutoff1 fails if the coverage track has \> 1 peak. Defaults: **ff 0.8 / 0.3, ffpe 1.0 / 0.35** |
| `covminvalleydrop` / `covminproportion` / `covminpeakdiff` | 0.1 / 0.2 / 0.5                      | peak detection of the coverage track in QC                                                                                                    |

Output: `<prefix>_GATK_AI_segment.tsv` and `BAF_screenshots/`
(tumor-vs-normal BAF densities per segment).

### 2. Purity/ploidy model and calls — `RunModelLikelihood()`

``` r
RunModelLikelihood(
  seg = file.path(out_dir, paste0(prefix, "_GATK_AI_segment.tsv")),
  out_dir = out_dir, prefix = prefix, gender = "female",
  modelminprobes = 20, modelminAIsize = 5e6, minsf = 0.4, callcov = 0.3, thread = 6)
```

| Parameter                                | Default      | Description                                                                 |
|------------------------------------------|--------------|-----------------------------------------------------------------------------|
| `modelminprobes`                         | 20           | minimum informative SNPs for a segment to be used in model fitting          |
| `modelminAIsize`                         | 5 000 000    | minimum segment size used in model fitting (our production runs used 10 Mb) |
| `minsf`                                  | 0.4          | smallest diploid-coverage scale factor accepted for the final model         |
| `callcov`                                | 0.3          | CNF deviation that triggers re-assignment of discordant coverage/AI calls   |
| `lambda` / `gamma` / `epsilon`           | 1 / 1 / 0.01 | parsimony-prior decay, prior weight, beta-likelihood epsilon                |
| `sfmin`, `sfmax`, `sflength`             | 0.3, 3, 55   | scale-factor (μ) grid                                                       |
| `puritymin`, `puritymax`, `puritylength` | 0.1, 1, 30   | purity (ρ) grid                                                             |
| `thread`                                 | 4            | number of worker processes                                                  |
| `XploR_path`                             | `NULL`       | path to a source checkout (when XploR is not installed in the workers)      |

Output: model tables, plots and `<prefix>_final_calls.tsv`
([Output](#output)).

### 3. Annotation — `AnnotateSegments()`

``` r
AnnotateSegments(input = file.path(out_dir, paste0(prefix, "_final_calls.tsv")),
                 out_dir = out_dir, prefix = prefix,
                 cytoband = cytoband, whitelist_edge = edge_file, gene = gene)
```

`iscngap` (default 5 000 000) is the distance to a telomere/centromere
below which an event is described as arm-/chromosome-level.

### 4. Plot — `RunPlotCNV()`

``` r
RunPlotCNV(seg = file.path(out_dir, paste0(prefix, "_CNV_annotation.tsv")),
           cr = cr, ballele = ai, whitelist = whitelist_bed, gender = "female",
           ai_binsize = 100000, cov_binsize = 100000,
           out_dir = out_dir, prefix = prefix, aitype = "gatk")
```

### 5. Quality control — `BafQC()`

``` r
BafQC(annofile = file.path(out_dir, paste0(prefix, "_CNV_annotation.tsv")), out_dir = out_dir, prefix = prefix)
```

| Parameter            | Default | Description                                                             |
|----------------------|---------|-------------------------------------------------------------------------|
| `passpercentcutoff`  | 0.9     | a chromosome passes if ≥ 90 % of its length is in PASS segments         |
| `mediansegcutoff`    | 9       | sample fails if the median number of segments per chromosome is greater |
| `medianmadcutoff`    | 0.6     | sample fails if the median coverage MAD is greater                      |
| `failchrcountcutoff` | 2       | sample fails if more chromosomes fail                                   |

`SummarizeMapQC()` additionally summarises DRAGEN mapping/coverage
metrics.

------------------------------------------------------------------------

## FF versus FFPE samples

FFPE DNA gives noisier, often multi-modal coverage (fragmentation,
GC/length bias, artefacts). XploR therefore:

1.  measures **coverage noise per segment** (MAD of the denoised log2
    ratio and the number of coverage peaks) and marks noisy segments
    `FAILED` so that they do not drive purity/ploidy estimation,
2.  uses `sampletype`-specific default cutoffs: **FF**
    `covmadcutoff1/2 = 0.8/0.3`, **FFPE** `1.0/0.35`,
3.  expects PoNs (GATK and allelic) that contain normals processed the
    same way – use FFPE normals in the PoN when analysing FFPE.

Cutoffs can be overridden with `covmadcutoff1`/`covmadcutoff2`. The
sample-level `BafQC()` thresholds are the same for FF and FFPE.

------------------------------------------------------------------------

## Algorithm

A full step-by-step description with equations is in the manuscript
methods; the core ideas are:

1.  **Sex check and coverage QC** – baseline coverage per segment; X
    vs. autosome ratio; per-segment MAD and peak count.

2.  **Merge GATK segments** by size ladder (1 kb → `mergecovminsize`)
    when segment means differ ≤ `mergecov` and the calls agree.

3.  **Bin the SNPs**: SNPs inside each segment form bins of about
    `snpnum` SNPs spanning `minbinsize`–`maxbinsize` and never crossing
    a gap \> `maxgap`.

4.  **Bin MAF**: SNP MAFs are logit-transformed (`logit(2·MAF)`), a
    Gaussian mixture (`mclust`, 1–5 components, BIC) is fitted, close
    components (\< 0.02) are merged and the **dominant component** gives
    the bin MAF and its weight.

5.  **Allelic breakpoints**: circular binary segmentation (DNAcopy) on
    the bin-MAF track (weights, optional smoothing, minimum width 3
    bins), then rule-based merging of small/similar segments (\|ΔMAF\| ≤
    0.03, \< 1 Mb, \< 5 bins …) and a BAF-peak cross-check for MAF \<
    0.1. Segments are re-estimated from all their SNPs.

6.  **PoN refinement of MAF** (balanced vs. imbalanced): tumor BAF in
    each segment is compared with the BAF of the PoN in the same bins. A
    KDE peak test and a constrained symmetric two-component Gaussian
    mixture (BIC gain, n-matched resampling of normals) decide whether
    the segment is balanced (MAF → 0.5) or imbalanced (MAF = 0.5 − d).

7.  **Dispersion**: `θ` (from the PoN, per depth stratum) gives the beta
    precision of the segment `K = d / (1 + (d − 1)θ) − 1` for median SNP
    depth `d`.

8.  **Likelihood grid**: for each scale factor μ and purity ρ, the
    coverage-implied total copy number range for ccf ∈ \[0.2, 1\] is
    computed; for every (major, minor) in that range the expected MAF is

    `MAF_exp = [(1 − ρ) + ρ(ccf·minor + 1 − ccf)] / [2(1 − ρ) + ρ(ccf(major + minor) + 2(1 − ccf))]`

    and the segment likelihood is
    `Beta(MAF; K·MAF_exp + ε, K(1 − MAF_exp) + ε) × prior^γ`, with a
    parsimony prior `exp(−λ · difficulty(major, minor))`.

9.  **Model selection**: models are ranked by total log-likelihood; an
    elbow defines “Tier-1” models. Their calls are refined and scored by
    the distance of coverage-based CNF to integer CN (diploid and
    non-diploid segments separately); PELT change-point clustering
    groups models of equal score; ranking = likelihood group → diploid
    distance group → non-diploid distance group → \|ploidy − 2\| →
    likelihood → higher purity.

10. **Call refinement**: purity-corrected CNF/MAF, re-assignment of
    discordant segments, CN-LOH check, CCF from coverage and from
    allelic ratio, `CN_Mix` flag.

If no autosomal PASS segment ≥ 10 Mb has MAF ≤ 0.43, the sample is
modelled from coverage only (`Coverage`; or `Diploid` if the largest
\|segment mean\| \< 0.2).

### ISCN rules

All segments are reported with start/end cytobands. Where a segment is
within `iscngap` (5 Mb) of the telomere and centromere of a *detectable*
arm, only the arm (or, if both arms, the chromosome) is reported.
Acrocentric chromosomes (13, 14, 15, 21, 22) are treated by q arm only.

------------------------------------------------------------------------

## Output

All files are written to `out_dir` and start with `<prefix>`.

| File                                                                       | Produced by                            | Content                                               |
|----------------------------------------------------------------------------|----------------------------------------|-------------------------------------------------------|
| `_GATK_AI_segment.tsv`                                                     | `RunAIsegmentation`                    | final segments with MAF, QC flags, `K`                |
| `BAF_screenshots/*.png`                                                    | `RunAIsegmentation`                    | tumor vs normal BAF density per segment               |
| `_likelihood_raw.tsv`                                                      | `RunModelLikelihood`                   | all states × all (μ, ρ)                               |
| `_top_likelihood_calls.tsv`                                                | `RunModelLikelihood`                   | best state per segment per (μ, ρ)                     |
| `_Models_likelihood.tsv`                                                   | `RunModelLikelihood`                   | model table (likelihood, distances, ploidy, clusters) |
| `_refined_tier1model_calls.tsv`                                            | `RunModelLikelihood`                   | refined calls of all Tier-1 models                    |
| `_Models_dis.tsv`                                                          | `RunModelLikelihood` (`Coverage` mode) | distance-to-integer vs purity                         |
| `_final_calls.tsv`                                                         | `RunModelLikelihood` / `RerunCNV`      | **final calls**                                       |
| `_CNV_annotation.tsv`                                                      | `AnnotateSegments`                     | final calls + ISCN + genes                            |
| `_CNV_plot.png`                                                            | `RunPlotCNV`                           | genome-wide CN / BAF / CCF / QC                       |
| `_PASS_STAT_chr.txt`, `_sample_qc.txt`                                     | `BafQC`                                | chromosome- and sample-level QC                       |
| `_gender.txt`                                                              | `Runcheckgender`                       | inferred sex                                          |
| model plots (`*_likelihood_dot_plot.png`, `*_Modelplot.png`, Tier-1 plots) | `RunModelLikelihood`                   | model selection diagnostics                           |

#### Segmentation output — `_GATK_AI_segment.tsv`

| Column                                             | Description                                                                                                           |
|----------------------------------------------------|-----------------------------------------------------------------------------------------------------------------------|
| `Sample`, `Chromosome`, `Start`, `End`, `size`     | segment coordinates (bp)                                                                                              |
| `Num_Probes`                                       | exome intervals (apportioned from the GATK segment by size when a segment was split)                                  |
| `Segment_Mean`                                     | log2 copy-ratio segment mean (X re-centred if sex was corrected)                                                      |
| `gatk_SM_raw`, `gatk_count`, `gatk_baselinecov`    | raw GATK mean, median count, `count / 2^SM`                                                                           |
| `gatk_gender`, `pipeline_gender`                   | sex inferred from coverage and sex used                                                                               |
| `cov_mad`, `cov_peak_count`                        | coverage noise QC of the segment                                                                                      |
| `MAF`, `MAF_Probes`, `MAF_gmm_G`, `MAF_gmm_weight` | segment minor-allele fraction after PoN refinement, informative SNPs, GMM components and weight of the main component |
| `balance_tag`                                      | `balanced` / `imbalanced`                                                                                             |
| `BreakpointSource`                                 | `GATK` or `Postprocess` (AI-derived breakpoint)                                                                       |
| `FILTER`                                           | `PASS`, `FAILED`, or `EXCLUDE` (Y; X in males)                                                                        |
| `depth`, `depth_bin`, `theta`, `K`                 | median SNP depth, depth stratum, dispersion and beta precision                                                        |

#### Final calls — `_final_calls.tsv`

| Column                                                                                                                                    | Description                                                                                                          |
|-------------------------------------------------------------------------------------------------------------------------------------------|----------------------------------------------------------------------------------------------------------------------|
| `Chromosome`, `Start`, `End`, `size`, `Num_Probes`                                                                                        | segment                                                                                                              |
| `Call`                                                                                                                                    | `REF`, `GAIN`, `LOSS`, `GAINLOH`, `CNLOH`                                                                            |
| `major`, `minor`, `CN`                                                                                                                    | integer allele-specific and total copy number (allele-specific values can be `NA` where no state could be estimated) |
| `CNF_correct`                                                                                                                             | purity-corrected fractional copy number from coverage                                                                |
| `Segment_Mean`                                                                                                                            | segment mean re-computed under the selected μ                                                                        |
| `MAF`, `MAF_correct`, `expected_maf`                                                                                                      | observed, purity-corrected and expected MAF                                                                          |
| `ccf_COV`, `ccf_MAF`, `ccf_final`                                                                                                         | cancer-cell fraction from coverage, from MAF, and final (`NA` for `REF`)                                             |
| `CN_Mix`                                                                                                                                  | `CN_Mix` when coverage- and MAF-based CCFs disagree for odd CN                                                       |
| `maf_ll`, `MAF_likelihood`                                                                                                                | log-likelihood of MAF and posterior-style score of the chosen state                                                  |
| `expected_cov`                                                                                                                            | expected pseudo-coverage under the model                                                                             |
| `mu`, `rho`                                                                                                                               | selected scale factor and purity (`rho = NA` in `Diploid` mode)                                                      |
| `Model_source`                                                                                                                            | `Coverage + MAF`, `Coverage`, `Diploid`, or `User_defined` (after `RerunCNV`)                                        |
| `FILTER`, `BreakpointSource`, `balance_tag`, `MAF_Probes`, `MAF_gmm_*`, `cov_mad`, `cov_peak_count`, `index`, `gatk_*`, `pipeline_gender` | carried over from segmentation                                                                                       |

#### Model table — `_Models_likelihood.tsv`

`mu`, `rho`, `total_log_likelihood_before_refine` / `_after_refine`,
`segments_n`, `Likelihood_penalty_rows`, `diploid_n`,
`diploid_distance_to_integer`, `nondiploid_n`,
`nondiploid_distance_to_integer`, `total_distance_to_integer`, `ploidy`,
`Tier1` (`Tier1_Models`, `Final_model_MAF`), and the cluster columns
`total_likelihood_cluster`, `diploid_distance_cluster`,
`nondiploid_distance_cluster` (lower = better) with their cluster means.

#### Annotation — `_CNV_annotation.tsv`

Adds `p_/q_chromStart`, `p_/q_chromEnd`, `p_/q_first_name`,
`p_/q_last_name` (detectable arm limits), `p_gap_to_tel`,
`p_gap_to_cen`, `q_gap_to_tel`, `q_gap_to_cen`, `ISCN`, `Gene`,
`Gene_count`.

#### Model-selection plots

**Likelihood dot plot:** ![Likelihood dot
plot](example_female_CNV_likelihood_dot_plot.png) Likelihood rank of all
(μ, ρ) combinations; the dashed line marks the Tier-1 cutoff.

**Model plot:** ![Model plot](example_female_CNV_Modelplot.png)
Log-likelihood over the μ × ρ grid (red high, blue low); the light-blue
dot is the selected model.

**Tier-1 models:** ![Tier1 Models](example_Tier1_models_2.png) Calls
under each Tier-1 (μ, ρ) (red gain, blue loss, white neutral). Use it to
judge the plausible purity / scale-factor range and, if needed, to
re-run (below).

<figure>
<img src="example_Tier1_models.png" alt="Tier1 Models zoom in" />
<figcaption aria-hidden="true">Tier1 Models zoom in</figcaption>
</figure>

#### CNV plot

<figure>
<img src="example_female_CNV_plot.png" alt="CNV plot" />
<figcaption aria-hidden="true">CNV plot</figcaption>
</figure>

Top to bottom: copy number (dots: coverage-derived CN; line: final
call), BAF of SNPs (line: median per bin), CCF, and segment quality. The
BAF splits in imbalanced regions.

------------------------------------------------------------------------

## Model selection and rerun

Because all candidate-state likelihoods are stored, the analyst can
**re-call** without re-running the grid, either

- **`mode = "model"`** – restrict the model to a purity and/or
  scale-factor range (single values or `"min:max"`), or
- **`mode = "region"`** – declare a chromosome / region as diploid; the
  scale factor is estimated from its probe-weighted coverage.

``` r
# purity and scale-factor window
RerunCNV(
  seg    = "results/Sample1_GATK_AI_segment.tsv",
  input  = "results/Sample1_top_likelihood_calls.tsv",
  models = "results/Sample1_Models_likelihood.tsv",   # or Sample1_Models_dis.tsv in Coverage mode
  call   = "results/Sample1_final_calls.tsv",
  raw    = "results/Sample1_likelihood_raw.tsv",
  gender = "female", mode = "model",
  dicovsf = "0.95:1.05", purity = "0.6:0.8",
  out_dir = "results", prefix = "Sample1")

# user-defined diploid region (chromosome 3, 1-50 Mb)
RerunCNV(seg = ..., input = ..., models = ..., call = ..., raw = ...,
         gender = "male", mode = "region", chromosome = "3", start = 1e6, end = 5e7,
         out_dir = "results", prefix = "Sample1")
```

| Parameter                               | Description                                                                                                                                     |
|-----------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------|
| `seg`, `input`, `models`, `call`, `raw` | `_GATK_AI_segment.tsv`, `_top_likelihood_calls.tsv`, `_Models_likelihood.tsv` (or `_Models_dis.tsv`), `_final_calls.tsv`, `_likelihood_raw.tsv` |
| `gender`                                | `"male"` or `"female"`                                                                                                                          |
| `mode`                                  | `"model"` or `"region"`                                                                                                                         |
| `dicovsf`, `purity`                     | scale-factor / purity value or range `"min:max"` (`model` mode: at least one)                                                                   |
| `chromosome`, `start`, `end`            | diploid region (`region` mode; `chromosome` required)                                                                                           |
| `callcov`                               | 0.3, discordance threshold for re-assignment                                                                                                    |
| `callthresholds`                        | `CallThresholds()` – all call/refinement cutoffs (see below)                                                                                    |
| `out_dir`, `prefix`                     | the final calls are written to `<out_dir>/<prefix>_final_calls.tsv` (`Model_source = "User_defined"`)                                           |

The refined file can be fed to `AnnotateSegments()`, `RunPlotCNV()` and
`BafQC()` as usual. The interactive viewer
[XploR_Be4rerun](https://github.com/sj-cmpb-se/XploR_Be4rerun) displays
the Tier-1 models for choosing the re-run window.

------------------------------------------------------------------------

## Advanced parameters

Every threshold that was previously hard-coded is now an argument.
Defaults reproduce the behaviour of version 0.1.0 of the algorithm
(except that `covmadcutoff1` for FF samples now follows `sampletype`,
see [FF versus FFPE](#ff-versus-ffpe-samples)). Full descriptions:
`?RunAIsegmentation`, `?RunModelLikelihood`, `?CallThresholds`,
`?PONAIprocess`.

**`RunAIsegmentation()`**

| Group                    | Parameters (default)                                                                                                                                                                                                                                |
|--------------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| Sex check                | `genderratio` (1.5), `genderminprobes` (500)                                                                                                                                                                                                        |
| GATK segment merge       | `mergesizesteps` (1000, 10000, 50000), `mergecovstep` (1e5)                                                                                                                                                                                         |
| SNP support              | `snpminfactor` (2): segment needs `snpminfactor × snpmin` SNPs; `mergeaiminweight` (0.2)                                                                                                                                                            |
| MAF mixture              | `gmmmaxg` (5), `gmmmergethreshold` (0.02), `gmmminn` (3)                                                                                                                                                                                            |
| CBS / post-merge         | `cbssmoothregion` (5), `cbsminwidth` (3), `cbsminbinsforsmooth` (3), `cbslowprobeweight` (0.5), `cbsmaflow` (0.1), `cbspeakdiff` (0.15), `cbsmergemafdiff` (0.03), `cbsminsize` (1e6), `cbsminbins` (5), `cbssmallbins` (6), `cbssmallweight` (0.6) |
| Balance / PoN refinement | `balancemaflow` (0.35), `balancepeaklow`/`balancepeakhigh` (0.43/0.55), `balancepeakdiff` (0.05), `peakshiftmaf`/`peakshift` (0.44/0.01), `refineagreement` (0.05), `refinedisagreement` (0.1), `balancedmafmin` (0.45)                             |
| BAF mixture model        | `baflower`/`bafupper` (0.15/0.85), `bafminn` (10), `bafnresample` (100), `bafseed` (1)                                                                                                                                                              |

**`RunModelLikelihood()`**

| Group               | Parameters (default)                                                                                                                                                                                                                                                                                                                    |
|---------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| Grid                | `sfmin`/`sfmax`/`sflength` (0.3/3/55), `puritymin`/`puritymax`/`puritylength` (0.1/1/30)                                                                                                                                                                                                                                                |
| Likelihood          | `lambda` (1), `gamma` (1), `epsilon` (0.01), `bio_diff` (`NULL`: built-in difficulty table, or a `data.frame(major, minor, Bio_diff)`)                                                                                                                                                                                                  |
| Candidate states    | `ccfmin`/`ccfmax` (0.2/1), `maxcn` (10), `diploidccfcut` (0.1), `maxccf` (1.3), `subclonalccfmin`/`subclonalccfmax` (0.3/1), `maxccfmaf` (1.3)                                                                                                                                                                                          |
| Model mode          | `modelsourcesize` (1e7), `modelsourcemaf` (0.43), `modelsourcecov` (0.2)                                                                                                                                                                                                                                                                |
| `Coverage` mode     | `covpuritystep` (0.02), `covminsm` (0.1), `covminsize` (1e7), `covpuritytol` (0.015), `callcovcutoff` (0.3), `callaicutoff` (0.3), `minsnpcallaicutoff` (10)                                                                                                                                                                            |
| Tier-1 / clustering | `tier1foldmin`/`tier1foldmax`/`tier1size` (3/15/50), `minmodels` (3), `minpuritymaf`/`minpuritymargin` (0.4/0.05), `minclustermodels` (3), `likelihoodclustermax` (5)                                                                                                                                                                   |
| Call thresholds     | `callthresholds = CallThresholds()`: `malexgain` 1.4, `malexloss` 0.6, `femalexgain` 2.4, `femalexloss` 1.6, `nomodelgain` 2.3, `nomodelloss` 1.7, `roundtol` 0.3, `badcovdiff` 0.6, `badccf` 0.8, `subclonalmaf` 0.44, `subclonalcovdiff` 0.3, `roughmaf` 0.46, `cnlohmaf` 0.42, `cnlohcnfmin` 1.7, `cnlohcnfmax` 2.3, `cnmixdiff` 0.3 |

**Other:** `AnnotateSegments(iscngap = 5e6)`, `PONAIprocess()` arguments
listed above, `BafQC()` cutoffs listed above.

Example: a more permissive FFPE run and a finer purity grid

``` r
RunAIsegmentation(..., sampletype = "ffpe", covmadcutoff1 = 1.2)
RunModelLikelihood(..., puritylength = 46, callthresholds = CallThresholds(cnlohmaf = 0.40))
```

------------------------------------------------------------------------

## Limitations

- Designed for **large** events (modelling uses segments ≥ 5–10 Mb);
  focal CNVs and exon-level events are not called.
- Tumor-only purity/ploidy can be **ambiguous** (e.g. genome doubling,
  very low purity); always inspect the Tier-1 plots and the QC flags,
  and use the re-run function when needed.
- Needs germline heterozygous SNPs with sufficient depth (≥ 20×);
  samples with very low depth or few informative SNPs fall back to
  coverage-only modelling.
- Resources (cytoband, genes, population SNPs, PoNs) shipped or
  described here are for **hg19/GRCh37**; other builds require your own
  files.
- Sex chromosomes: X in males and Y are excluded from model fitting and
  flagged `EXCLUDE`.

## Full function and parameter list

For a complete list of functions and parameters, see the [XploR function
reference](https://sj-cmpb-se.github.io/XploR/reference/index.html) or
`?function_name` in R.

## Citation and license

If you use XploR, please cite the XploR manuscript (in preparation) and
this repository. XploR is released under the MIT license (see
`LICENSE`).
