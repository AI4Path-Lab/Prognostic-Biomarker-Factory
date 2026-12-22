# BiomarkerFactory

**Which genes add information about survival beyond the clinical variables you already have? Do those genes also distinguish responders from nonresponders among patients who received a particular treatment?**

BiomarkerFactory takes a clinical table and a normalized gene expression matrix and produces a ranked list of candidate biomarkers for each cohort. It also estimates how well the selection procedure performs on patients held out from model fitting and gene selection.

It is designed for **translational researchers, computational biologists, and clinical research teams** who want to decide which genes merit follow-up in an independent cohort or laboratory assay. You can supply your own study tables or a compatible clinical export. You can study survival alone, treatment response alone, or both.

For example, a colorectal cancer researcher could screen genes for associations with overall survival, check whether they add information beyond age, sex, stage and grade where available, then examine those candidates in patients who received fluorouracil. The output shows which genes were associated with both endpoints and how often each gene won selection across different patient splits.

**The most important distinction** is between a promising association and a reproducible improvement in prediction. A gene can have a small adjusted p-value and still add little predictive value. Read the held-out performance difference, selection frequency and effect direction together before prioritizing it.

## What files do I need?

Start with two files. Open the included [clinical example](examples/clinical.csv) and [expression example](examples/expression.tsv) side by side. Patient `P001` appears in a **row** of the clinical file and a **column** of the expression file. Their order can differ. Matching uses the ID.

| Research question | Minimum clinical headers for a named drug or survival analysis | Expression file |
|---|---|---|
| Is expression associated with overall survival? | `case_id,OS_time,OS_event` | All patients with expression data |
| Is expression associated with response among patients given a drug? | `case_id,therapeutic_agent,treatment_outcome` | One column per patient, even with multiple treatments |
| Both questions | `case_id,OS_time,OS_event,therapeutic_agent,treatment_outcome` | The same matrix serves both analyses |

Add `treatment_type` to separate modalities. For radiation without a drug name, include a radiation type and outcome. Add `age`, `sex`, `stage` and `grade` to adjust for available clinical variables. Without usable covariates, the baseline is constant and the analysis cannot demonstrate added value over those variables.

**Default eligibility after matching** is at least 30 patients and 10 deaths for survival, or 60 patients with at least 8 in each response class **per treatment group**. Survival training partitions must also meet the 30-patient and 10-death thresholds. A cohort just above the initial minimum can fail that second check.

## Can I run this on my own computer?

**Yes.** The program uses CPUs. It requires neither a GPU nor a computing cluster. Start with one cohort on a laptop or desktop. Use a workstation or cluster when running many cohorts, large expression matrices or repeated forests takes too much time or memory on your computer.

| Situation | Recommended starting point |
|---|---|
| Check IDs, data formatting and eligibility | Run `--audit`. The RNA matrix is still read into memory. |
| First local analysis | Try `--jobs 2 --repeats 2 --trees 50 --importance 0 --no-umap`. Use `--jobs 1` on a single CPU. |
| Full analysis of one cohort | Keep the default 10 repeats and 500 trees. Choose `--jobs` to fit your available CPU cores. |
| Several studies or a large pan-cancer analysis | Use one matrix per cohort where possible. A cluster lets the run continue independently of your computer. |

Memory depends mainly on the number of genes and patients in the largest file. For example, 20,000 genes × 500 patients × 4 bytes takes about 40 MB for the numeric matrix alone. Parsing, temporary copies, standardized arrays, models and Python packages require additional memory. The first run can take longer while numerical functions compile.

**Jump to** [Local installation](#1-run-on-a-personal-computer) · [Input formats](#2-prepare-your-data) · [Multiple cohorts](#3-analyze-multiple-cohorts) · [Reading results](#4-read-the-results) · [Methods](#5-how-the-analysis-works) · [Troubleshooting](#6-troubleshooting)

## 1. Run on a personal computer

Extract the ZIP and open a terminal in the `BiomarkerFactory` folder that contains `biomarker.py` and `requirements.txt`. Only `biomarker.py` is launched directly. Keep the other Python files beside it. Install Python 3.12 first. Choose the commands for your operating system.

### Windows PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe biomarker.py --help
```

For the commands below, replace the leading `python` with `.\.venv\Scripts\python.exe` in PowerShell. No environment activation is needed.

### Linux or macOS

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python biomarker.py --help
```

Reopen the environment with `source .venv/bin/activate` in each new terminal. The package was exercised on Linux. Windows and macOS installation depends on compatible builds of the pinned scientific packages.

### Run the included example first

From the program directory, run this command using the Python environment above. The examples contain only synthetic records. No downloads of patient data, account registrations or scheduler commands are needed.

```bash
python biomarker.py --clinical examples/clinical.csv --rna examples/expression.tsv --out demo_results --repeats 2 --trees 50 --importance 0 --no-umap
```

Open `demo_results/matched_eligibility.csv`. You should see 120 patients, 48 genes, 81 deaths and 39 censored observations. The DrugA group has 56 responders and 64 nonresponders. The two rows describe the same patients under different endpoints. Use the files in `examples` as templates and save your own data under new names.

### Run your own study

These examples assume `clinical.csv` and `expression.tsv` are in the program folder and expression is already transformed and nonnegative. Substitute your file paths and choose the [appropriate transformation](#expression-matrix). Quote paths containing spaces. Use a new or empty output folder for every command.

**Check patient matching before fitting models.**

```bash
python biomarker.py --clinical clinical.csv --rna expression.tsv --out audit_run --audit
```

Open `audit_run/matched_eligibility.csv`. Check the number of matched patients, survival events, responders and nonresponders. If unexpected, inspect `rna_matching.csv` and `clinical_unmatched.csv`. With only a clinical table, omit `--rna expression.tsv` and inspect `clinical_eligibility.csv` for counts before RNA matching.

**Try a short analysis.** This estimates the workload and checks that your data reach the models. Two repeats are too few to judge selection stability.

```bash
python biomarker.py --clinical clinical.csv --rna expression.tsv --out pilot --jobs 2 --repeats 2 --trees 50 --importance 0 --no-umap
```

**Run the full analysis.** This restores the default resampling, forest importance and UMAP.

```bash
python biomarker.py --clinical clinical.csv --rna expression.tsv --out full_run --jobs 2
```

## 2. Prepare your data

Use plain UTF-8 text with one header row. A CSV uses commas and a TSV uses tabs. If you work in Excel, export the two sheets separately as CSV or tab-delimited text. Renaming an Excel workbook does not convert it. Gzip compression is optional. Leave missing values blank. A measured expression of zero is different from a missing measurement. Do not add a row of units or an extra index column. Patient identifiers connect the files. Keep leading zeros, capitalization and punctuation consistent. Avoid spreadsheet conversions that change IDs or gene symbols.

### Clinical table

Use `case_id` for your own study. The following rows are the beginning of the included clinical file. Delete optional columns you do not collect. Keep the spelling and capitalization of the headers you use.

```csv
case_id,cohort,age,sex,stage,grade,OS_time,OS_event,therapeutic_agent,treatment_type,treatment_outcome
P001,StudyA,74,Female,III,G2,791,0,DrugA,Chemotherapy,SD
P002,StudyA,41,Male,III,G3,494,1,DrugA,Chemotherapy,SD
P003,StudyA,50,Male,II,G3,611,1,DrugA,Chemotherapy,PR
```

| Field | What to supply |
|---|---|
| `case_id` | One globally unique ID per patient. Reuse that ID for every treatment row belonging to that patient. |
| `cohort` | Optional study or disease group. Without it, all rows are treated as one cohort. Cohorts are analyzed separately. |
| `OS_time`, `OS_event` | For survival, provide positive days from a common origin to death or last follow-up. Use 1 for death and 0 for censoring. Supply both columns together. |
| `vital_status`, `days_to_death`, `days_to_last_follow_up` | Alternative to the OS pair. Use Alive or Dead. Missing death time for a deceased patient is excluded from survival. |
| `age`, `sex`, `stage`, `grade` | Optional adjustment variables. Age is in years. Use stages I–IV or 0–4 and consistent grade labels. Other covariates require code changes. |
| `therapeutic_agent`, `treatment_type`, `treatment_outcome` | For response, enter one treatment record per row. Keep drug and regimen names consistent. A missing type becomes unspecified. Radiation can be grouped by modality without an agent. |

Survival-only studies can omit treatment columns. Response-only studies can omit survival columns. When a patient has several records, repeat the baseline values consistently. Primary diagnoses take priority for baseline fields. Check `covariate_conflict` and `os_issue` in the exported `clinical.csv`. Conflicting event indicators or death times exclude a patient from survival.

#### Treatment response

| Binary class | Accepted labels |
|---|---|
| Responder (1) | Complete Response, Partial Response, CR, PR, Responder, 1 |
| Nonresponder (0) | Stable Disease, Progressive Disease, SD, PD, NonResponder, 0 |

The endpoint is objective response. Stable disease counts as nonresponse under this definition. Unrecognized outcomes, ongoing treatment and unknown responses are excluded. If the GDC `treatments.treatment_or_therapy` field is present, treatment must be confirmed by yes, true or 1.

Records are grouped by cohort, treatment type, agent and patient. Consistent duplicates count once. Conflicting binary outcomes exclude only that patient–treatment combination. Patients can contribute to several treatment analyses. Combination names remain intact. The program does not infer which component of a regimen produced a response. For pretreatment prediction, check specimen timing and restrict treatment lines before running. The program cannot verify these from the expression matrix.

#### Custom headers

Save a JSON file named `fields.json` containing only the mappings you need. Keys are program field names and values are exact headers in your file.

```json
{
  "case_id": "SubjectNumber",
  "cohort": "Study",
  "time": "FollowUpDays",
  "event": "DeathIndicator",
  "agent": "Drug",
  "kind": "TreatmentClass",
  "outcome": "BestResponse"
}
```

Append `--map fields.json` to both audit and modeling commands. If your file has a plain `treatment_or_therapy` column, map it with `"given": "treatment_or_therapy"`. Mapping changes names only. Convert months to days and recode custom outcome labels before running. Find all supported names in `FIELDS` in `inputs.py`.

### Expression matrix

Use **one gene per row and one patient per column**. The first column holds unique gene identifiers. The first header cell may be blank. The table below illustrates a tab-separated file.

```text
gene	P001	P002	P003
Gene01	4.3338	4.6442	5.7053
Gene02	5.0499	5.7276	4.8198
Gene03	4.8348	4.5166	5.4935
```

Resolve duplicate genes and multiple samples per patient before analysis. A sample barcode such as `P001-TUMOR-01` does not match the patient barcode `P001`. Use specimen metadata to choose the appropriate sample before renaming columns. Do not blindly truncate barcodes.

| Values in your matrix | Option |
|---|---|
| Nonnegative log2-transformed expression such as log2(TPM + 1) | No transformation flag |
| Nonnegative, linear normalized abundance such as TPM | `--log` applies natural log of one plus the value |
| Already transformed expression containing negatives | `--scaled` allows negative values and skips abundance filtering. Training-based standardization still runs. |
| Raw sequencing counts | Normalize before using the tool. A log transform alone does not correct library size. |

Avoid preprocessing that learns parameters from all patients before splitting. The program cannot undo leakage introduced upstream.

## 3. Analyze multiple cohorts

A single file can have any filename and can contain several cohorts. Use `--cohort StudyA` to restrict it. In folder mode the program looks only at the top level for names ending in `_expression_matrix.tsv`, `_expression_matrix.csv` or `_expression_matrix.txt`, optionally followed by `.gz`. Only one matrix per cohort is allowed. For example, name the files `StudyA_expression_matrix.tsv` and `StudyB_expression_matrix.tsv`. Cohort membership comes from clinical IDs.

```bash
python biomarker.py --clinical clinical.csv --rna matrices/ --out all_studies --jobs 4
```

To run one study from a combined matrix, supply the exact cohort label.

```bash
python biomarker.py --clinical clinical.csv --rna combined.tsv --cohort StudyA --out study_a
```

Each cohort receives its own models. Running two cohorts together does not train on one and externally validate on the other. On a shared computing system, run the same Python command in your center's batch environment. Set `--jobs` to the number of CPUs allocated to the job and give each job its own output folder.

## 4. Read the results

Start at the top level of the output folder. Then open the subfolder for the endpoint and treatment you want to investigate.

| Question | File | What to look for |
|---|---|---|
| Did the analysis finish? | `status.csv` | Check each task. `ok` indicates completion. `partial` means some results are missing. |
| Which patients contributed? | `matched_eligibility.csv` | `positive` means deaths for survival and responders for response. `negative` means censored patients or nonresponders. |
| Does gene information improve predictions? | `summary.csv` | Compare the clinical baseline with the selected gene, elastic net and survival forest where applicable. Check `count` alongside mean and sample SD. |
| Which genes were associated with outcomes? | `discovery_adjusted.csv` | Look at effect size, confidence interval, adjusted q-value, clinical terms in `discovery_summary.csv` and the change in discrimination. |
| Was a gene repeatedly selected? | `gene_stability.csv` | Compare `wins` with `successful_runs`. `pool_count` counts appearances among candidates. `direction_consistency` describes effect direction when included. |
| Did a survival candidate also show a response association? | `joint.csv` in a treatment folder | Compare survival and response estimates for each shared gene. This file requires a usable survival panel. |
| Can I trace a prediction? | `splits.csv`, `test_predictions.csv`, `metrics.csv` | Match by run, patient and model. Survival scores rank risk. Binary outputs are predicted response probabilities. |

### A worked interpretation

Suppose the clinical baseline has a test C-index of 0.66 and the clinical model with a selected gene has 0.69 on the same patients. The difference is **+0.03** for that run. If Gene01 wins 7 of 10 successful selections, its selection frequency is **0.70**. The mean `clinical_gene` result across runs describes the **gene-selection procedure** because different genes may win in different runs. It cannot be assigned to Gene01 alone.

For survival, an adjusted hazard ratio above 1 indicates higher estimated death hazard with higher expression. For response, an odds ratio above 1 indicates higher odds of response. Effects are per one standard deviation increase in expression. A gene can be associated with poorer survival and higher response odds. Check both endpoints separately.

For treatment response, review AUROC, average precision (`auprc`) and Brier score. Compare average precision with the responder fraction. Lower Brier scores indicate smaller probability errors. The `delta` field measures the change in test C-index or AUROC relative to the clinical baseline for that same run. Blank values indicate unavailable estimates.

**Research use.** Treatment associations among recipients do not establish that a patient would benefit more from one treatment than another. A candidate intended for clinical use needs independent evaluation. Outputs include patient identifiers. Store them in an approved location and use coded identifiers when sharing results.

## 5. How the analysis works

1. **Match patients.** The tool aligns clinical IDs with expression columns, checks survival times, groups treatment records and reports eligibility. For compatible GDC exports it recognizes `cases.submitter_id` before `submitter.case_id` and `case_id`. Use `--map` to override automatic choices. Review `settings.json`.
2. **Split patients.** Each of 10 default repeats allocates about 60% to training, 20% to validation and 20% to testing. Splits are stratified by event or response when feasible. Very sparse strata use a random split. The same patient can appear in different roles across repeats, so repeat estimates are correlated.
3. **Prepare training data.** The default expression screen retains genes with mean above 0.1 or expression above zero in more than 20% of training patients. The top 25% of nonconstant genes by median absolute deviation proceed. Training means and standard deviations define gene scaling. Missing expression uses the training mean. Age uses the training median for missing values. Rare, unseen and missing categorical values share the reference category. Sparse clinical terms can be dropped.
4. **Screen genes.** Cox regression uses Efron handling of tied deaths. Logistic regression models response. Up to 1,000 univariate hits are considered for clinical adjustment. The candidate pool can include up to 300 genes with positive discrimination change, likelihood-ratio p ≤ 0.10 or adjusted q ≤ 0.25. Ranked candidates are used if none meet these criteria. Pool membership alone does not imply statistical significance.
5. **Select and evaluate models.** Validation patients determine the single-gene winner and elastic net penalty. Training patients supply the fitted models. Held-out test patients supply performance estimates. Survival models include a random survival forest. Horizon AUROCs use training-based censoring weights. Forest importance measures the drop in validation C-index after permuting each feature. `training_screens.csv` records whether the response analysis first screened survival genes within its training patients or screened response directly when survival information was insufficient.
6. **Describe the full cohort separately.** The `discovery_` tables report full-cohort associations. When available, the cohort survival panel supplies the candidates for descriptive treatment analyses. These descriptive results do not enter held-out evaluation. Benjamini–Hochberg q-values apply within the fitted test family and do not account for earlier gene selection. UMAP plots show patients projected from survival-selected gene expression.

### Useful settings

| Option | Default | Purpose |
|---|---:|---|
| `--jobs` | 1 | CPU workers for supported operations |
| `--seed`, `--repeats` | 1, 10 | Random seed and number of patient splits |
| `--min-n`, `--min-events` | 30, 10 | Survival case and death thresholds |
| `--min-response`, `--minority` | 60, 8 | Treatment group size and minimum count in each response class |
| `--top`, `--variance` | 0.25, mad | Fraction of variable genes retained and ranking statistic. Use `--top 1` to retain all passing nonconstant genes or `--variance var` for variance. |
| `--adjusted`, `--candidates` | 1000, 300 | Limits on adjusted screening and candidate pool size |
| `--alpha` | 0.5 | Elastic net L1 mixing proportion |
| `--horizons` | 1 3 5 | Survival AUROC time points in years. Input times remain in days. |
| `--trees`, `--importance` | 500, 1 | Forest size and permutations per feature. Zero permutations skips importance. |
| `--no-umap` | off | Skip the optional patient projection |

## 6. Troubleshooting

| Symptom | Action |
|---|---|
| File cannot be opened | Run the command from the folder containing `biomarker.py`. Use quoted absolute input paths if your data are elsewhere. |
| No matching IDs | Compare the values in the clinical ID column with the RNA header. Check leading zeros, sample suffixes, capitalization and the chosen field in `settings.json`. |
| No matrices found | Pass a file directly or check the required folder suffix in section 3. |
| No treatment results | Inspect `response_audit.csv` for unsupported labels, missing drug names and unconfirmed treatment. Check `treatments.csv` for conflicting records and `matched_eligibility.csv` for small groups. |
| No genes retained | Check numeric values, transformation flags and the abundance and variance filters. Constant genes cannot be modeled. |
| Some repeats are missing | Inspect `metrics.csv`, `training_screens.csv` and any `errors.log` or `warnings.log`. Small training splits may lack enough events. Some horizons lack observed cases or controls. |
| Machine runs out of memory | Process a smaller cohort matrix in a separate run. Reduce `--jobs` and `--trees`, skip importance and UMAP, or use a larger machine. |
| The output folder already contains files | Choose a new `--out` name. Interrupted runs do not resume automatically. |

Exit code 2 can indicate invalid arguments, a failed or partial task, or no runnable analysis. Check terminal output and `status.csv` if present. To report a problem, include the command, Python version, error message and synthetic or redacted headers. Remove identifying data.


