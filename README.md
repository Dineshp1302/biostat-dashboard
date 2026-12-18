# Biostatistics Dashboard

An interactive R Shiny dashboard for everyday biostatistics: descriptive statistics, group comparisons, survival analysis and regression, all driven by an adjustable significance level (α).

## Why this dashboard?

Basic biostatistics questions, such as whether two arms differ, whether survival differs between groups, or which factors predict an outcome, usually mean writing R or SAS code or paying for point-and-click software like SPSS. That slows down clinicians, students and wet-lab researchers who need quick answers from their own data.

This dashboard aims to close that gap:

- **No coding needed.** Upload a spreadsheet and get standard tests, plots and confidence intervals in a few clicks, while the analysis still runs on R's established `stats` and `survival` packages.
- **Makes significance tangible.** Moving the α slider shows how verdicts and confidence intervals change, which helps when teaching or reasoning about p-values, rather than treating 0.05 as a fixed rule.
- **Sensible defaults built in.** Welch's t-test (no equal-variance assumption), log-log confidence intervals for survival curves, automatic Fisher's exact test when expected counts are small, and automatic detection of event coding (0/1 or 1/2).
- **Fast first look before formal analysis.** Explore a dataset, spot patterns and check whether a full analysis plan is worth pursuing.
- **Checked against reference results.** Output on the NCCTG lung cancer data matches the `survival` package (see [Test data](#test-data)).

It isn't a replacement for a pre-registered statistical analysis plan or a statistician's review. It's a tool for exploring, learning and sanity-checking.

## Features

- **Adjustable significance level.** Set α from 0.001 to 0.20. Every verdict, p-value gauge and confidence interval updates live (α = 0.01 gives 99% CIs).
- **Your own data.** Upload a CSV, TSV or Excel file. The app detects numeric and categorical columns and guesses time, event and group variables.
- **Summary.** Variable overview, histograms (optionally split by group) and descriptive statistics with CIs for the mean.
- **Compare groups.** Welch's t-test, Mann–Whitney U, one-way ANOVA, Kruskal–Wallis, chi-square with Cramér's V, and Fisher's exact test when expected counts are small. One- or two-sided alternatives.
- **Survival.** Kaplan–Meier curves with confidence bands, number-at-risk table, median survival, log-rank test and Cox hazard ratios.
- **Regression.** Linear and logistic models with coefficient tables, forest plots and fitted-curve plots.

A simulated hypertension trial (n = 240) is built into the app, so it works as soon as it opens.

## How it works

```mermaid
flowchart LR
    A["Built-in sample data<br/>(hypertension trial)"] --> C
    B["Upload your file<br/>(CSV, TSV, Excel)"] --> C
    C["Auto-detect columns<br/>numeric, categorical,<br/>time, event, group"] --> D
    S["Set significance level α<br/>(0.001 to 0.20)"] --> D
    D{"Choose an analysis"}
    D --> E["Summary<br/>descriptive stats,<br/>histograms, CIs"]
    D --> F["Compare groups<br/>t-test, Mann–Whitney,<br/>ANOVA, chi-square, Fisher"]
    D --> G["Survival<br/>Kaplan–Meier, log-rank,<br/>Cox hazard ratios"]
    D --> H["Regression<br/>linear and logistic,<br/>forest plots"]
    E --> R["Results<br/>p-values, confidence intervals,<br/>significant / not significant at α"]
    F --> R
    G --> R
    H --> R
```

Changing α updates every result instantly, with no need to re-run anything.

## Quick start

Install the packages once:

```r
install.packages(c("shiny", "bslib", "ggplot2", "survival", "DT", "readxl", "scales"))
```

Run the app straight from GitHub:

```r
shiny::runGitHub("biostat-dashboard", "Dineshp1302")
```

Or clone the repository, open `app.R` in RStudio and click **Run App**.

## Test data

`ncctg_lung_cancer.csv` contains the NCCTG advanced lung cancer trial (n = 228), from the R `survival` package via [Rdatasets](https://github.com/vincentarelbundock/Rdatasets).

| Column | Meaning |
|---|---|
| `time` | Survival time in days |
| `status` | 1 = censored, 2 = died |
| `sex` | 1 = male, 2 = female |
| `age` | Age in years |
| `ph.ecog` | ECOG performance score (0 = good to 4 = bedbound) |
| `ph.karno`, `pat.karno` | Karnofsky score rated by physician / patient |
| `meal.cal` | Calories consumed at meals |
| `wt.loss` | Weight loss in the last six months (lbs) |

To check the app, upload the file and on the **Survival** tab choose `time`, `status` and `sex`. You should see:

| Result | Expected value |
|---|---|
| Log-rank test | χ² = 10.33, p = 0.001 |
| Hazard ratio, female vs male | 0.59 (95% CI 0.42 to 0.82) |
| Median survival, male / female | 270 / 426 days |

These match the reference analysis from the `survival` package.

## Preparing your own data

- One row per participant, column names in the first row.
- Empty cells, `NA`, `N/A` and `.` are treated as missing.
- **Survival:** a numeric time column plus an event column. For numeric codes the higher value is the event (0/1 → 1 = event; 1/2 → 2 = event). Text codes such as `Dead`/`Alive` or `Yes`/`No` are also recognised.
- Give categories text labels (`Male`/`Female` rather than `1`/`2`) so tables and plots are readable and regression treats them as categories.

## Limitations

- Model assumptions (normality of residuals, proportional hazards) are not checked automatically. Treat results as exploratory until you have verified them.
- If you deploy the app publicly, don't upload identifiable patient data.

## Reference

Loprinzi CL, Laurie JA, Wieand HS, et al. Prospective evaluation of prognostic variables from patient-completed questionnaires. *Journal of Clinical Oncology*. 1994;12(3):601–607.

## Author
Dinesh Pradhan
