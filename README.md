# Two versus three main meals

R analysis code for **Carbohydrate and protein sources and HbA1c with two versus three main meals**.

The main analysis compares a two-meal day with a three-meal day **in the same person**. The other analyses compare people with the same meal count on both recalls, follow changes in usual meal frequency over time, or examine food frequencies in a separate survey wave. The scripts keep the samples and their denominators separate.

This repository contains the statistical analysis code and instructions. It produces numerical summaries for the tables and figures. Artwork and plotting scripts are excluded. Obtain the survey files and food category workbooks from their providers. All scripts read local inputs. Apply to CHARLS directly for access to its records.

## 1. Choose what to reproduce

| Available inputs | Command after setup | Outputs |
| --- | --- | --- |
| NHANES and USDA | `Rscript --vanilla run_all.R nhanes` | Both main tables, paired and between-person estimates, grip strength and DXA |
| CHARLS 2011–2015 and Harmonized CHARLS D | `Rscript --vanilla run_all.R charls` | Follow-up models, grip strength, chair stands and walking speed |
| CHARLS wave 6 pooled export | `Rscript --vanilla run_all.R wave6` | Crude and standardized food frequencies |
| All of the above | `Rscript --vanilla run_all.R` | All analyses, both main tables and final checks |

To see the execution order without data or add-on packages, run `Rscript --vanilla run_all.R plan` from the repository root. The [output guide](#6-find-the-estimates-in-the-paper) identifies the files used for each table and figure.

## 2. Set up R

Clone or download the repository to a writable folder. Keep the directory structure intact. In R, install the packages needed for the stages you plan to run.

```r
# NHANES
install.packages(c("data.table", "haven", "readxl", "survey", "tidyselect"))
# CHARLS follow-up
install.packages(c("haven", "mice", "sandwich", "tidyselect"))
# CHARLS wave 6
install.packages("data.table")
```

The full run was tested on macOS with R 4.5.3, data.table 1.18.2.1, haven 2.5.5, readxl 1.4.5, survey 4.5, tidyselect 1.2.1, mice 3.19.0 and sandwich 3.1-1. The imputation scripts set their random seeds.

## 3. Prepare the inputs

Use the default directories below or set the corresponding environment variables in your shell before launching R. For example, if all four directories are under an existing folder named `survey-files` in your home directory, use the following in a macOS or Linux terminal.

```sh
export NHANES_DIR="$HOME/survey-files/nhanes"
export WWEIA_DIR="$HOME/survey-files/wweia"
export CHARLS_ROOT="$HOME/survey-files/charls"
export CHARLS_W6="$CHARLS_ROOT/2021-2023"
```

[config.R](config.R) reads these paths. When `CHARLS_W6` is unset it defaults to the `2021-2023` directory under `CHARLS_ROOT`. Keep local settings, inputs and outputs outside version control. The file checks use the exact names and case listed below.

### NHANES public-use data

[CDC/NCHS survey files and documentation](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/)

Use `NHANES_DIR` (default `inputs/nhanes`) for the 72 SAS transport files. Keep all files in this directory with uppercase filenames. Combine each stem and cycle suffix with an underscore, for example `DR1IFF_E.XPT`. Suffixes E, F, G, H, I and J correspond to consecutive two-year cycles from 2007–2008 through 2017–2018.

| Stems | Suffixes |
| --- | --- |
| DEMO, DR1TOT, DR2TOT, DR1IFF, DR2IFF, DIQ, GHB, BMX, SMQ, PAQ, MCQ | E, F, G, H, I, J |
| DXX | G, H, I, J |
| MGX | G, H |

Use `WWEIA_DIR` (default `inputs/wweia`) for six [USDA What We Eat in America food category workbooks](https://www.ars.usda.gov/northeast-area/beltsville-md-bhnrc/beltsville-human-nutrition-research-center/food-surveys-research-group/docs/dmr-food-categories/). Use the matching cycle workbook with the original food_code, category_number and category_description fields. The filenames follow `WWEIA0708_foodcat_FNDDS.xlsx`, replacing `0708` by `0910`, `1112`, `1314`, `1516` or `1718` for later cycles.

### CHARLS follow-up

Register and apply for access through the [CHARLS study](https://charls.charlsdata.com/). See the [Gateway to Global Aging Data](https://www.g2aging.org/harmonized-data/get-data) for Harmonized CHARLS access information. The study used version D. Check the release before using a later revision. Retain original Stata variable names, identifiers and numeric codes. The following paths are relative to `CHARLS_ROOT` (default `inputs/charls`).

```
harm/H_CHARLS_D_Data.dta
2011/data/PSU.dta
2011/data/health_status_and_functioning.dta
2011/data/Blood_20140429.dta
2011/data/biomarkers.dta
2013/data/Health_Status_and_Functioning.dta
2013/data/Biomarker.dta
2015/data/Blood.dta
2015/data/Biomarker.dta
```

### CHARLS wave 6

Obtain access to the [2021–2023 wave through CHARLS](https://charls.charlsdata.com/). This analysis starts from a pooled, English-labelled export of release `20261110`. **The script does not construct the pooled export from separate annual Stata files.** This stage requires the pooled export. Users with only annual files can run the NHANES and 2011–2015 stages separately. Renaming annual files or appending all visits will not reproduce this input.

Under `CHARLS_W6` (default `inputs/charls/2021-2023`), create the `data` subdirectory. The pooled export uses comma-separated text with a header and lower-case field names despite its .tsv extension. Each module contains `id`, `householdid`, `communityid` and `versionid`. Preserve leading zeros. Expected identifier widths are 12, 10 and 7 digits, respectively. The script checks shortened health identifiers against the sample frame before linking. Interview year comes from the sample module.

| File in data/ | Additional fields |
| --- | --- |
| Sample_Infor.tsv | iyear, res_wave, died, crosssection |
| Health_Status_and_Functioning.tsv | xrage, xrgender, proxy, dproxy, da127, da128, da129, da130, da131 |
| Weights.tsv | indv_weight_ad2, indv_weight_post2 |

Examples of required categorical labels are `alive`, `died`, `yes`, `no`, `female`, `male`, `two` and `three`. See `R/03_wave6.R` for the complete label checks. The input used in the study had 19,037 sample records, 18,135 health rows and 16,377 weight records. All health rows belonging to repeated participant identifiers were excluded before linkage. Review `results/w6/linkage.csv` and `results/w6/flow.csv` before interpreting estimates from a different extract.

## 4. Check the inputs and run

Open a terminal in the directory containing [run_all.R](run_all.R). To reproduce the complete study, run these commands in order.

```sh
Rscript --vanilla run_all.R check
Rscript --vanilla run_all.R
```

The first command checks the required packages and 90 readable, non-empty files. The analysis scripts then check variables, codes, joins and sample selection. To check a single dataset, append its stage name, for example `Rscript --vanilla run_all.R check nhanes`, then run the corresponding command in section 1.

Each stage writes summaries under `results/`. Look in `logs/` for the package versions and the log named in any error message. Rerunning a stage replaces its previous outputs. Start in a fresh working copy when switching releases.

The full run ends with a consistency check. To repeat just the checks on existing results, run `Rscript --vanilla run_all.R validate` after all three analyses have finished.

## 5. Follow the analysis

1. **NHANES intake.** [01_us.R](R/01_us.R) reads each cycle through [nhanes_input.R](R/nhanes_input.R), joins food records to the matching USDA categories, groups eating occasions and reconciles the nutrient sums with both daily totals. Follow `us/joins.csv`, `us/qc.csv` and `us/flow.csv` under `results/`.
2. **Paired and between-person models.** The same R session runs [01b](R/01b_models.R), [01c](R/01c_checks.R), [01d](R/01d_offsets.R) and [01e](R/01e_stable_intake.R) in order. They construct the survey domains, estimate paired contrasts, check alternative definitions, fit HbA1c models, split the offset by source and compare two-day mean intake across stable meal counts. These four files share objects in memory. Start them through the runner. [01f](R/01f_tables.R) reads only summaries and formats the two main tables and calculates the amount and share left unreplaced.
3. **NHANES physical measures.** [Diet eligibility](R/muscle/diet.R) is shared by the [handgrip](R/muscle/us.R) and [DXA](R/muscle/dxa.R) analyses. Each builds its own design for the cycles with the relevant examination.
4. **CHARLS follow-up.** [02_charls.R](R/02_charls.R) links baseline measures to 2013 meal reports and 2015 laboratory results. The primary comparison is a change from three to two meals versus continuing to report three. Missing baseline covariates are imputed 20 times. Inference accounts for clustering by community. The physical performance scripts run in order from [grip](R/muscle/grip.R) to [chair stands](R/muscle/chair.R), [three visits](R/muscle/chair_time.R) and [within-community comparisons](R/muscle/paired_checks.R). The last step reads both chair model files and shares [grip_input.R](R/muscle/grip_input.R) with the grip analysis.
5. **CHARLS food frequency.** [03_wave6.R](R/03_wave6.R) checks identifiers, excludes repeated health identifiers and standardizes the two meal groups to a common age, sex and interview-year distribution. Each jackknife replicate omits one community and recalculates that distribution.
6. **Checks.** [validate.R](R/validate.R) cross-checks sample counts, food contributions, nutrient balances, adjusted P values, confidence intervals and both main tables.

The NHANES designs include all respondents with a positive two-day dietary weight before subsetting. Each uses `SDMVSTRA`, `SDMVPSU` nested within strata and `WTDR2D` divided by the number of pooled cycles (six for diet, two for handgrip and four for DXA). The scripts set `survey.lonely.psu = "adjust"` and `survey.adjust.domain.lonely = TRUE`.

### Reading the contrasts

- **Paired intake** is the two-meal day minus the three-meal day. The daily difference equals the signed contribution of the absent meal plus the changes at retained meals and outside meals. The offset is the sum of the latter two changes divided by the positive mean amount in the absent meal. Its interval uses their joint survey covariance. The remaining share is 100% minus the offset. Subtract the upper limit first to obtain the lower limit.
- **Stable meal counts** compare people reporting two meals on both days with people reporting three on both days. Table 1 uses the full groups. Supplementary Table 8 requires adjustment variables. The HbA1c models also require a laboratory value. See `us/lab_flow.csv` for the denominators.
- **Exploratory analyses** include the offset breakdown, diabetes contrasts, comparison of intake across stable meal counts, three-visit chair models and within-community checks. The four wave 6 food items measure frequency thresholds. They do not measure intake in grams.

## 6. Find the estimates in the paper

Paths below are relative to `results/`. The two formatted main tables are CSVs. Supplementary tables use the full-precision summaries listed here. Round only after calculating the desired contrast.

| Main item | Files and row selection |
| --- | --- |
| Table 1 | `tables/Table1.csv` from `us/characteristics.csv`. For means and CI limits, multiply `avgk` by 1,000, `avgc` by 100 and `max20` by 20. |
| Table 2 | `tables/Table2.csv` from `us/contrasts.csv`, group `All`. Use the paired differences and their own intervals. The two primary tests are in `us/primary.csv`. |
| Figure 1 | `us/contrasts.csv` and `us/joint_grid.csv`. The fields `dc` and `dmx` denote differences in daily and maximum single-time carbohydrate intake. |
| Figure 2 | `us/nutrient_balance.csv`, `us/contrasts.csv`, `us/offset.csv`, `us/offset_by_source.csv` and `us/foods.csv` |
| Figure 3 | `us/contrasts.csv` and `w6/standardized.csv` |
| Figure 4 | `us/hba1c.csv` and `cn/models.csv`. The key rows are `adjusted` and `primary`, respectively. |

| Supplementary item | Files and row selection |
| --- | --- |
| Figure 1 | `us/sensitivity.csv` |
| Figure 2 | `us/offset.csv` and `us/exploratory_dm.csv` |
| Figure 3 | Under `muscle/`, use `grip/{models,raw_means,three_waves}.csv`, `chair/{models,time_models}.csv` and `paired/{community,grip_timing,chair_timing}.csv`. |
| Figure 4 | `us/contrasts.csv`, `muscle/us/models.csv` and `muscle/dxa/models.csv` |
| Table 1 | `us/population_flow.csv`, `us/flow.csv`, `us/lab_flow.csv`, `cn/flow.csv`, `cn/flow_patterns.csv` and `w6/flow.csv` |
| Table 2 | `us/contrasts.csv` by absent meal and diabetes status, with interaction tests in `us/tests.csv` |
| Table 3 | `us/sensitivity.csv` by definition, recall condition and cycle |
| Table 4 | `us/offset.csv` and `us/exploratory_dm.csv` |
| Table 5 | `us/contrasts.csv`. Prefixes `cc_` and `pp_` denote carbohydrate and protein. Suffixes `B`, `L`, `D` and `X` denote breakfast, lunch, dinner and all other intake. |
| Tables 6 and 7 | `us/foods.csv`, group `All`, nutrient `cc` or `pp`. Use `Omitted`, `Shared`, `Extra` and `Total`. For all foods together take the corresponding estimates and intervals from `us/contrasts.csv`. |
| Table 8 | `us/stable_intake.csv`. The `main` rows include group means and eight Holm-adjusted tests. The `further` rows add smoking, activity, BMI and disease history. |
| Table 9 | `w6/crude.csv`, `w6/standardized.csv` and `w6/sensitivity.csv` |
| Table 10 | `us/hba1c.csv` |
| Table 11 | `cn/baseline.csv` |
| Table 12 | `cn/models.csv`, including the interaction and reverse comparison |
| Table 13 | Model summaries in `muscle/grip/`, `muscle/chair/`, `muscle/paired/`, `muscle/us/` and `muscle/dxa/` |
| Table 14 | Food definitions in [01_us.R](R/01_us.R) and the locally generated `us/book.csv` |
| Table 15 | STROBE-nut reporting checklist in the Supplementary Information |

For the additional results in the text, see `us/extra_breakdown.csv` for the share of additional carbohydrate, `us/sweet_foods_whole_day.csv` for the daily combined contrast, `us/order_check.csv` for the recall-order analysis and `cn/outcome_summary.csv` for the observed follow-up means.
