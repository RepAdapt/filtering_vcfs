# RepAdapt VCF filtering and summary statistics

These scripts filter the RepAdapt VCFs (`rawgXXXX*.vcf.gz`, one per dataset). They also compute summary statistics before and after filtering and plot the comparison.

## Filtering overview

The filters below are applied to every dataset, in this order.

| Step | Level | Filter |
|---|---|---|
| 01 | Site | Keep SNPs only, with QUAL ≥ 30 |
| 01 | Genotype | Set genotypes with GQ < 20 to missing (`./.`) |
| 01 | Site | Remove sites with ≥ 50% missing genotypes |
| 03 | Individual | Remove outlier individuals: an outlier on **either** proportion of missing genotypes **or** number of singletons |
| 04 | Site | Re-apply the step 01 filters (SNPs, QUAL ≥ 30, GQ < 20 masking, < 50% missing) to the remaining individuals |
| 04 | Site | Remove sites that are no longer polymorphic among the remaining individuals |
| 07 | Site | Remove sites where the called genotypes carry 3 or more distinct alleles |
| 07 | Site | Remove sites with MAF ≤ 0.05 **or** MAC ≤ 5 |

Each dataset ends up with two filtered VCFs:

- **`<ID>.second_filtered.vcf.gz` (step 04): the QC-filtered VCF.** All filters except the minor-allele filters have been applied, and all allele frequencies are retained. The before/after statistics and plots (steps 05 and 06) are based on these files.
- **`<ID>.maf_mac_filtered.vcf.gz` (step 07): a later step** applied to the step 04 output. It removes multiallelic and low-frequency sites.

### Notes on the filtered VCFs

- **Masked genotypes.** GT is set to missing; FORMAT/GQ, DP, AD and PL are kept.
- **Recalculated INFO fields.**
  - INFO/AC, AN and AF are recalculated after every step that masks genotypes or removes individuals.
  - From step 04 on, ALT alleles not carried by any called genotype are removed, together with their AD, PL, AC and AF values.
  - From step 04 on, INFO/DP is rebuilt as the sum of FORMAT/DP across the remaining samples. This is high-quality depth, not raw read depth.
- **Multiallelic sites.** These remain in the step 01–04 outputs and are removed only in step 07.
  - Step 07 keeps sites where no called genotype carries REF but exactly two ALT alleles are carried, because they are biallelic in these samples.
  - Such sites remain listed with two ALT alleles, and REF is still the reference-genome base.
- **VCF header.** Steps 04 and 07 add `##filtering_note_*` lines describing these filters to the VCF header.

### Outlier individual rule (step 03)

The rule is applied separately to two metrics from the step 02 sample-level statistics: `prop_missing` and `n_singletons`.

1. The values are sorted.
2. The cutoff is set at the midpoint of the lowest gap between consecutive values that is larger than 5 × MAD (`MULT_CUT`), provided that gap lies in the top 10% of the distribution.
3. If there is no such gap, no cutoff is set for that metric.

An individual above either cutoff is removed. Many datasets have no individuals removed. 

## Directory structure

Scripts should be executed from the main directory, using `sbatch 01_scripts/script.sh`.

```
.
├── 00_infofiles
├── 01_scripts
├── 02_output
├── 03_filtered_vcfs
├── 04_summary_statistics          
├── 05_individual_filtered_vcfs  
├── 06_second_site_filtered_vcfs
├── 07_compare_plots
└── 08_maf_mac_filtered_vcfs
```

## Pipeline

All scripts live in `01_scripts/` and are submitted from the project root with `sbatch 01_scripts/<script>`. Each numbered script is a submitter. It builds the list of input VCFs, submits a SLURM job array with one task per dataset, and then submits a job that merges or reports the results once all tasks have finished. The per-dataset work is done by the corresponding worker script it calls.

| Step | Submitter | Worker | Input | Main output |
|---|---|---|---|---|
| 01 | `01_initial_filtering.sh` | `initial_filtering.sh` | Raw VCFs | `03_filtered_vcfs/<ID>.filtered.vcf.gz` |
| 02 | `02_initial_summary_statistics.sh` | `initial_summary_statistics.sh` | Step 01 VCFs | `initial_vcf_summary_statistics.tsv`, `04_summary_statistics/initial_{samples,sites}/` |
| 03 | `03_filter_outlier_individuals.sh` | `filter_outlier_individuals.R` | Step 01 VCFs + step 02 sample stats | `05_individual_filtered_vcfs/<ID>.vcf.gz`, `individual_filtering_summary.tsv` |
| 04 | `04_second_site_filtering.sh` | `second_site_filtering.sh` | Step 03 VCFs | `06_second_site_filtered_vcfs/<ID>.second_filtered.vcf.gz` |
| 05 | `05_second_summary_statistics.sh` | `second_summary_statistics.sh` | Step 04 VCFs | `second_vcf_summary_statistics.tsv`, `04_summary_statistics/second_{samples,sites}/` |
| 06 | `06_compare_plots.sh` | `plot_compare_site_stats.R` | Step 02 and 05 site stats | `07_compare_plots/all_datasets_compare_plots.pdf` |
| 07 | `07_maf_mac_filtering.sh` | `maf_mac_filtering.sh` | Step 04 VCFs | `08_maf_mac_filtered_vcfs/<ID>.maf_mac_filtered.vcf.gz` |

Run the steps in order, and wait for each step to finish before starting the next. Each submitter writes a summary of successful and failed datasets: `report_*.out` for the filtering steps and `merge_*.out` for the statistics, outlier and plotting steps. Array task logs are written to each step's temporary directory.

### Requirements

- SLURM
- Apptainer 1.3.5 with a bcftools 1.16 image (see https://github.com/RepAdapt/singularity)
- R 4.6.1, using base R only (steps 03 and 06)
- qpdf, pdfunite or Ghostscript, to combine the PDFs in step 06

### Before running

- These scripts were executed on the Nibi server (from the Digital Research Alliance of Canada). Loaded modules and paths might differ.
- Even with a few VCFs, you will need a lot of storage space. I recommend using your /scratch.
- Edit the hard-coded settings:
  - the VCF directory paths might change for you.
  - the bcftools image path (`BCFTOOLS`) in each worker script and in `03_filter_outlier_individuals.sh` will depend on where you downloaded the image.

- Steps 01, 04 and 07 can be restricted to a subset of datasets. List one `rawgXXXX` ID per line in `00_infofiles/datasets.txt`. Step 01 reads this file automatically if it exists and is not empty. In steps 04 and 07, uncomment the `DATASETS_FILE` line first.

### Step details

- **01: Initial filtering.** QUAL, GQ masking and the 50% missingness filter, as listed above. AC/AN/AF are recalculated after masking.
- **02: Initial summary statistics.** Dataset-, sample- and site-level statistics on the step 01 VCFs. No filtering.
- **03: Outlier individuals.** Identifies outliers with the rule above, removes them with `bcftools view -S ^list` and recalculates AC/AN/AF.
  - If a dataset has no sample-level statistics file, its VCF is copied unchanged and the task is reported as ERROR.
  - Sites are not re-filtered here; that is done in step 04.
- **04: Second site filtering.** Re-applies the site filters to the remaining individuals and removes monomorphic sites. It also trims unused ALT alleles, recalculates AC/AN/AF and rebuilds INFO/DP.
- **05: Second summary statistics.** The same statistics as step 02, computed on the step 04 VCFs.
- **06: Before/after plots.** One page per dataset, comparing the step 02 (before) and step 05 (after) site-level statistics.
  - Panels: heterozygosity vs allelic ratio, mapping quality, allelic ratio, missingness and depth.
  - The pages are combined into one PDF, and datasets whose plotting task failed are listed in `merge_all_compare_plots.out`.
- **07: MAF/MAC filtering.** A later step applied to the step 04 VCFs: removes multiallelic sites and sites with MAF ≤ 0.05 or MAC ≤ 5. MAF and MAC are computed by bcftools from the called genotypes, and the minor allele may be REF or ALT.

## Summary statistics (steps 02 and 05)

Each dataset produces three tables. All statistics are computed on the sites present in the VCF.

### Dataset level (one row per dataset in `*_vcf_summary_statistics.tsv`)

| Column | Description |
|---|---|
| `RepAdaptID` | First 8 characters of the VCF name |
| `n_snps`, `n_individuals` | Number of sites and samples |
| `mean_site_missingness` | Mean fraction of missing genotypes per site |
| `sd_site_missingness` | Population SD of per-sample missingness rates |
| `n_snps_sitemiss00` … `50` | Sites with missingness = 0, or ≤ 1, 5, 10, 20, 30, 50% |
| `mean_dp_site` | Mean INFO/DP |
| `n_snps_dp_missing` | Sites with INFO/DP missing |
| `mean_dp_site_per_sample` | `mean_dp_site` / `n_individuals` |
| `mean_dp_sample` | Mean of per-sample mean FORMAT/DP |
| `n_snps_dp1` … `dp15` | Sites with mean FORMAT/DP ≥ 1, 2, 3, 4, 5, 10, 15 |
| `n_snps_maf01` … `maf10` | Sites with MAF ≥ 0.01, 0.02, 0.03, 0.04, 0.05, 0.075, 0.10 |
| `n_snps_mac1` … `mac3` | Sites with MAC ≥ 1, 2, 3 |
| `n_snps_mq30` … `mq60` | Sites with INFO/MQ ≥ 30, 40, 50, 60 |
| `mean_gq` | Mean of per-site mean FORMAT/GQ |
| `n_snps_gq10` … `gq50` | Sites with mean FORMAT/GQ > 10, 20, 30, 40, 50 |

### Sample level (`<ID>_samples.tsv`)

| Column | Description |
|---|---|
| `sampleID` | Sample name |
| `n_snps_total` | Number of sites in the dataset |
| `n_snps`, `n_missing` | Called and missing sites for this sample |
| `miss_rate` | `n_missing` / `n_snps_total` |
| `prop_missing` | This sample's share of all missing genotypes in the dataset |
| `prop_het` | Heterozygous fraction of called sites |
| `n_singletons` | Sites with MAC = 1 where this sample carries the minor allele |
| `prop_singletons` | This sample's share of all singletons |
| `mean_dp_sample`, `mean_gq_sample` | Mean FORMAT/DP and FORMAT/GQ |

### Site level (`<ID>_sites.tsv.gz`)

| Column | Description |
|---|---|
| `CHROM`, `POS` | Position |
| `prop_het` | Heterozygous fraction of called genotypes |
| `allelic_ratio` | Mean REF / (REF + ALT) read depth (FORMAT/AD) across heterozygous genotypes |
| `MQ` | INFO/MQ |
| `missingness` | Fraction of missing genotypes |
| `depth` | Mean FORMAT/DP across samples |

### Notes

- **Masked genotypes.** FORMAT/DP and GQ means include masked genotypes, whose FORMAT values are kept.
- **INFO/DP between steps 02 and 05.** `mean_dp_site` and `mean_dp_site_per_sample` cannot be truly compared between the two steps. Step 02 uses the variant caller's INFO/DP, while step 05 uses the INFO/DP rebuilt in step 04 as the sum of FORMAT/DP.
- **Biallelic assumption.** At sites with two ALT alleles, the AC-based values (MAF, MAC, singletons) and the allelic ratio (REF vs the first ALT) are approximate.
