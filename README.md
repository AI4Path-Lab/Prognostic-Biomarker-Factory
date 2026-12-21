# BiomarkerFactory

Run one cohort on OSC from a project directory. Put the two inputs in the extracted folder or use absolute paths. The setup uses the login node for downloading packages. It creates an isolated Python 3.12 environment. The job uses CPUs only.

```bash
bash setup_osc.sh
sbatch osc.sh 'panclinical(9).tsv' TCGA-BLCA_expression_matrix.tsv --repeats 2 --trees 50 --no-umap
```

Use any cohort name. For a combined matrix add --cohort TCGA-BLCA to restrict the test. Change account or partition in osc.sh if necessary. For the full run, allow more time and supply a folder of matrices or a combined file.

```bash
sbatch --time=48:00:00 osc.sh 'panclinical(9).tsv' matrices/
```

Use --audit to check matching and eligibility without fitting models. Use --importance 0 to disable the expensive validation permutation step. The first run compiles numerical kernels. UMAP can add significant startup time.

## Other systems

Install requirements.txt with Python 3.12, then run the following command. Use a new output folder each time.

```bash
python biomarker.py --clinical clinical.csv --rna expression.tsv --out results --jobs 4
python biomarker.py --help
```

## Input contract

CSV or TSV, optionally gzip compressed. RNA has gene identifiers in column one, then one column per unique case ID. Use unique gene names. The first cell may be blank. Names must match exactly after trimming spaces. Multiple samples from one patient must be resolved before analysis. One matrix may contain several cohorts. Directory mode reads *_expression_matrix.tsv, .txt or .csv, optionally .gz, one matrix per cohort. Matching uses IDs, not file names.

Supply normalized RNA abundance, not raw counts. Default input is already transformed nonnegative expression. Add --log for log1p on linear normalized expression such as TPM. Use --scaled for negative transformed values, which bypasses abundance filters. Avoid cohort-wide preprocessing that learns from test patients. Default filters keep genes with mean above 0.1 or detection above 20%, then the top 25% of nonconstant genes by MAD. Use --top 1 to keep all passing genes, --variance var for variance. Gene means and SDs come from training patients. Missing gene values are imputed to the training mean.

The tool reads the GDC export directly. For other datasets use the following tidy headers.

- case_id is required. Auto-detection prioritizes cases.submitter_id, then submitter.case_id, then case_id. IDs must be globally unique per patient. Optional cohort defaults to a single cohort.
- OS_time in days and OS_event (1 death, 0 censored) for survival. Alternatively use vital_status (Alive or Dead), days_to_death and days_to_last_follow_up. Positive follow-up required. Conflicting events or death times are excluded from survival.
- Optional age in years, sex, stage (I–IV or 0–4), grade. Primary diagnosis rows have priority. Conflicts are flagged. Age uses training median imputation. Rare, unseen and missing categorical levels share the reference category. Sparse covariates may be dropped when the clinical fit fails.
- For response, repeat the patient row per treatment. Supply therapeutic_agent, treatment_type and treatment_outcome. CR/PR or 1 count as responders, SD/PD or 0 as nonresponders. Other outcomes are excluded. If treatment_or_therapy exists it must indicate yes, true or 1. Radiation and brachytherapy without a named agent use the exact modality. Drug strings remain separate, including combinations. Within each case, type and agent, consistent records collapse to one and conflicting labels are excluded. Missing survival does not exclude response patients.
- For custom names pass --map fields.json containing for example {"case_id":"Patient","time":"Days","event":"Death","agent":"Drug","kind":"Modality","outcome":"Response"}. See FIELDS in inputs.py for supported keys. Custom outcome labels must first be recoded. Verify settings.json and patient counts before interpreting outputs.

## Outputs

Open status.csv, matched_eligibility.csv and summary.csv first. Exit 2 flags a failed or partial task or no runnable analysis. Ineligible groups are listed. See errors.log and warnings.log when present. Audit mode with only a clinical file produces clinical_eligibility.csv. Patient-level outputs contain identifiers and should remain in approved storage.

- Defaults are 10 repeated event-stratified 60/20/20 patient splits. Very sparse survival strata fall back to a random split. Each run learns filters, covariates and gene screens only from training patients. Validation selects the single gene and elastic net penalty. Models stay fitted to training patients. Test patients supply the reported metrics. No external validation is implied.
- Survival requires 30 patients and 10 deaths, including in training. Response requires 60 patients and 8 in the smaller class before splitting. Power columns estimate events for a balanced binary factor at 80% power and two-sided 0.05 significance. They are separate from eligibility.
- Each response training split screens survival genes among its own training patients when sufficient survival data exist. Otherwise it screens expression against response directly. training_screens.csv identifies the path. The single-gene model is selected by validation C-index or AUROC. Elastic net uses alpha 0.5. The survival forest uses 500 trees. Forest importance is the validation C-index drop after permutation.
- splits.csv and test_predictions.csv identify patients by run. metrics.csv contains held-out values and delta versus the same test patients' clinical baseline. Survival predictions are risk scores. C-index uses fixed direction, horizon AUROCs use training censoring weights, and calibration slope uses Cox regression. Binary predictions are probabilities. AUPRC is average precision. Undefined statistics are blank. summary.csv reports mean, sample SD and available run count. The overlapping repeats are not independent replicates.
- gene_stability.csv counts actual validation wins divided by successful selections. Pool membership is separate. Direction consistency is conditional on entering the pool.
- discovery files are full-cohort associations, never used to evaluate performance. Efron Cox and logistic fits report Wald intervals, BH-adjusted tests, likelihood ratios and AIC. Up to 1,000 genes enter adjusted screening. Up to 300 candidates pass positive discrimination change, likelihood-ratio p ≤ 0.10 or adjusted q ≤ 0.25, with ranked fallback. Adjusted BH counts apply within screened families and do not correct for prior selection. Joint tables link survival candidates with drug or modality associations when available. UMAP embeds patients using survival candidates. These analyses cannot establish treatment benefit or isolate an agent's effect within a regimen.
