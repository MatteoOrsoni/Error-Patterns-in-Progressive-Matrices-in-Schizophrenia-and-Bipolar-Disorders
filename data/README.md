# Data

The study data files are included in this folder, and the analysis code reads them from here (to use
another folder, set `MATRIKS_DATA_DIR`):

| File | Content |
|---|---|
| `data_adult.xlsx` | Healthy participants (MatriKS 12+); included |
| `data_psy.xlsx` | Psychiatric inpatients (MatriKS88), with the clinical data of Table K1; included |
| `pharmacotherapy.xlsx` | Psychotropic medication of the 62 inpatients during the index admission (Table K2); included |
| `distractor_distance.csv` | Distance of each of the 126 distractors from the correct response (included; script 09) |
| `Distractors_coding.xlsx` | Rater codes, consensus codes with rationale, and inter-rater agreement for the 126 distractors (included; documentation only) |

**Data availability:** the study data are openly available in this repository on GitHub and are archived, together with the code, on Zenodo (https://doi.org/10.5281/zenodo.22917477), as stated in the paper.

The analysis code uses only the columns listed below. Table K1 (clinical characteristics, Appendix K) is computed on all 62 recruited patients, including the three excluded from the analyses; if its clinical columns are missing (e.g. in the simulated example data), script 01 skips it with a message. `tools/make_minimal_dataset.R` creates files
containing only these columns from the full study files (in `data_minimal/`).
`tools/simulate_example_data.R` writes files with the same columns and random values (in
`data_example/`), to test the code on random values.

## `data_adult.xlsx` (one row per participant)

| Column | Type | Use in the code |
|---|---|---|
| `new_id` | text | Participant identifier |
| `age` | numeric (years) | Inclusion (`age >= 18`); Table 2; tie-break in the matching; Table 4 |
| `gender` | `F` / `M` / `B` | Tables 2 and 4; rows with `B` (other) or missing values are excluded |
| `diagnostic` | text / empty | Rows with any recorded diagnosis are excluded (empty = healthy control) |
| `anni_scolarita` | numeric (years of education), `NULL` = missing | Tables 2 and 4 |
| `response_mat50_item.<n>` for n = 4, 13, 14, 15, 16, 27, 30, 33, 38–47 | response label (see below) | The 18 items shared with MatriKS88 |
| `time_mat50_item.<n>`, same n | numeric (seconds, integer) | Response time per item (script 07) |

## `data_psy.xlsx` (one row per patient)

| Column | Type | Use in the code |
|---|---|---|
| `external_code` | text | Patient identifier; the three codes in `EXCLUDED_PATIENT_CODES` (`R/00_setup.R`) are excluded from all analyses |
| `Diagnosi` | `Bipolar` / `Schizophrenic` | Diagnostic group |
| `age`, `gender`, `anni_scolarita` | as above | Tables 1, 2 and 4; matching tie-break (age) |
| `BPRS_PRE`, `BPRS_POST` | numeric | BPRS total score at admission / discharge (Table 1; regression) |
| `HONOS_PRE`, `HONOS_POST` | numeric | HoNOS total score at admission / discharge (Table 1; regression) |
| `Matrici_Attentive` | numeric (comma or dot decimal) | Attentive Matrices Test score (Model 2) |
| `SPAN_diretto`, `SPAN_inverso` | numeric | Forward / backward Digit Span (Model 2) |
| `num_hospitalizations` | integer | Number of psychiatric admissions (Table K1) |
| `admission_to_test_days` | integer | Days from admission to testing (Table K1); checked against `test_administration_date` − `admission_date` when these columns are present (optional, used only for the date range in the note) |
| `schizophrenia_status` | text, empty for BD | Diagnosis within the schizophrenia group (Table K1); Italian/English spellings are harmonised by `R/01_descriptives.R` (e.g. `Schizoaffective`/`Schizoaffettive`, `Paranoide`/`Schizofrenia Paranoide`, `Psicosi NAS`, `schizotipico`) |
| `bipolar_status` | text, empty for SZ | Episode at admission in the BD group: manic (`Maniacal`/`Manical`), hypomanic (`Ipomaniacal`), `Mixed`, `Depressive` (Table K1) |
| `bipolar_psychotic_symptoms` | `Yes` / `No`, empty for SZ | Psychotic symptoms in the BD episode (Table K1); a trailing space in the column name is tolerated |
| `response_mat88_item.<n>` for n = 34–51 | response label | The 18 items shared with MatriKS 12+ (same order as the adult items above) |
| `time_mat88_item.<n>`, same n | numeric (seconds, integer) | Response time per item (script 07) |

Items not administered are empty cells (or `NULL`/`NA`); this occurs for two patients, whose MatriKS88 administration was incomplete.

[Score type of the cognitive tests (raw or age/education-corrected) to be documented by the authors.]

## `pharmacotherapy.xlsx` (sheet `pharmacotherapy`, one row per patient)

Used only for Table K2 (Appendix K), on all 62 recruited patients. `external_code` must contain the same codes as
`data_psy.xlsx`; the diagnostic group is taken from `data_psy.xlsx` (the `group` column is only checked against it).
The sheet `codebook` describes every column. The table uses the Yes/No indicators `any_antipsychotic`,
`two_plus_antipsychotics`, `fga`, `sga`, `clozapine`, `short_acting_im_iv`, `lai`, `any_mood_stabiliser`, `lithium`,
`valproate`, `lamotrigine`, `two_plus_mood_stabilisers`, `any_other_antiepileptic`, `gabapentinoid`,
`any_benzodiazepine_z`, `any_antidepressant`, `anticholinergic`, `other_cns_drug`, `any_sedating_drug`,
`bdz_only_sedative`, `complex_polypharmacy`, and the count `n_psychotropics`. The other counts (`n_antipsychotics`,
`n_benzodiazepines_z`, ...) are used only to check the indicators. If the file is missing, script 01 skips Table K2.

## Response labels

| Label(s) | Meaning |
|---|---|
| `correct` | Correct response |
| `r.diag`, `r.left`, `r.top` | Repetition (R) error |
| `d.union`, `diff`, `diff1`, `diff2` | Difference (D) error |
| `ic.flip`, `ic.inc`, `ic.neg`, `ic.scale` | Incomplete correlate (IC) error |
| `wp.copy`, `wp.matrix`, `wp1` | Wrong principle (WP) error |
| `r.ic` | Either repetition distractor, in three items (MatriKS 12+ items 15, 38 and 40; MatriKS88 items 37, 42 and 44). Repetition (R) error in the main analysis; incomplete correlate (IC) error in the sensitivity analysis of Appendix I (`MATRIKS_RIC_POLICY`; see the main README, "Implementation notes") |
| `skip` | Item presented but not answered (excluded from error analyses and from the matching accuracy) |

## `distractor_distance.csv` (one row per distractor, 18 items x 7)

Consensus coding of two raters (rules in Appendix G, Table G of the paper). Columns: `matriks12_item`, `matriks88_item`
(the same stimulus in the two versions), `distractor` (the response label recorded by MatriKS for that option),
`category` (R, D, IC, WP), the number of departures from the correct response on each feature (`missing`,
`added`, `shape`, `size`, `fill`, `line`, `orientation`), `distance` (their sum), `features_changed` (number of
features with at least one departure) and `matrix_type` (`slot` or `logical`). In the three items where repetition
errors are recorded with the label `r.ic` (MatriKS 12+ items 15, 38 and 40), both repetition distractors are listed
with their own label (`r.left`, `r.top`, `r.diag`); script 09 treats an `r.ic` response as the choice of one of them.
The independent codes of the two raters, the rationale for each consensus value and the inter-rater
agreement are in `Distractors_coding.xlsx` (same rows and values as this file).
