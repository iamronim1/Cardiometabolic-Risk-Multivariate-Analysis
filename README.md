# Cardiometabolic Risk Analysis Using Multivariate Statistics

> Applying PCA, Hotelling's T², and MANOVA to 10,616 NHANES health records to find out which single biomarker actually drives cardiometabolic risk.

---

## Problem Statement

Cardiometabolic risk isn't captured by any single lab value. It shows up as a pattern across glucose, cholesterol, blood pressure, and body composition together. Testing each of the 8 biomarkers separately with its own t-test seems like the obvious approach, but it runs into two real problems.

Run 8 tests at a 5% significance level each, and the combined false-positive rate across all of them climbs to around 34%. On top of that, these variables don't move independently, glucose and HbA1c are correlated at 0.83, for example, so testing them one at a time throws away real information about how they move together.

Multivariate methods keep all 8 variables in one model and treat that correlation as information rather than noise. This project uses them to answer three questions about the NHANES biomarker data:

1. Is there real, lower-dimensional structure hiding in 8 correlated biomarkers, or is it mostly noise? (PCA)
2. If people are split into risk tiers based on that structure, are the tiers actually statistically distinct? (MANOVA)
3. Of all 8 biomarkers, which one is doing most of the work of separating those groups? (discriminant analysis)

---

## Dataset

- **Source:** NHANES (National Health and Nutrition Examination Survey), pooled 2011-2018 cycles
- **Size:** 10,616 participants, 8 biomarkers plus survey cycle
- **Missing values:** none

| Variable | Description |
|---|---|
| `Glucose` | Fasting blood glucose (mg/dL) |
| `HbA1c` | Glycated hemoglobin (%), roughly a 3-month average of blood sugar |
| `HDL` | HDL ("good") cholesterol (mg/dL) |
| `Triglycerides` | Serum triglycerides (mg/dL) |
| `Total_Cholesterol` | Total cholesterol (mg/dL) |
| `BMI` | Body mass index (kg/m²) |
| `Systolic_BP` | Systolic blood pressure (mmHg) |
| `Diastolic_BP` | Diastolic blood pressure (mmHg) |

Full data dictionary and source notes are in [`data/README.md`](data/README.md).

---

## Approach & Methodology

| Step | Details |
|---|---|
| Descriptive statistics | Summary stats and a full correlation matrix across the 8 biomarkers |
| One-sample Hotelling's T² | Multivariate version of a one-sample t-test, used as a sanity check that the joint biomarker profile isn't centered at zero |
| PCA | Run on the correlation matrix (standardized variables), with Kaiser's rule (eigenvalue > 1) used to decide how many components to retain |
| Risk group assignment | PC1 scores split into tertiles: Low, Intermediate, and High Risk, defined entirely by the data, with no clinical labels involved |
| MANOVA | One-way MANOVA testing whether the 8-variable mean vector differs across the three risk groups, reported with all four multivariate test statistics |
| H and E matrices | Between-group and within-group SSCP matrices computed directly, alongside R's `manova()` output, to show what the test statistics are actually built from |
| Discriminant analysis | Eigen-decomposition of E⁻¹H to find the direction (or directions) along which the groups separate |
| Follow-up ANOVAs | Per-variable univariate ANOVAs to identify which biomarkers drive the multivariate result |

Full code and narrative are in [`analysis/Cardiometabolic_Full_Analysis.Rmd`](analysis/Cardiometabolic_Full_Analysis.Rmd), knitted to [`report/Cardiometabolic_Full_Analysis.html`](report/Cardiometabolic_Full_Analysis.html). A plain script version with the same analysis but no narrative is at [`analysis/Cardiometabolic_Full_Analysis.R`](analysis/Cardiometabolic_Full_Analysis.R).

---

## Key Results

### The biomarkers don't move independently

Glucose and HbA1c correlate at 0.83, which tracks since both measure blood sugar on different timescales. Systolic and diastolic BP sit at 0.38. Total cholesterol and triglycerides come in at 0.36. None of this is close to independent, which is exactly the condition where 8 separate univariate tests would lose information that a multivariate approach keeps.

![Correlation matrix](results/images/01_correlation_heatmap.png)

### Hotelling's T²

Before anything more involved, a one-sample Hotelling's T² checks whether the mean biomarker vector differs meaningfully from zero. It comes back at **T² = 1,038,122.7**, converting to **F(8, 10608) = 129,679.8**, with a p-value effectively at zero. On its own this isn't surprising, biological measurements are never centered at zero, but it's the conceptual bridge between an ordinary t-test and everything that follows.

### PCA

Running PCA on the standardized biomarkers and applying Kaiser's rule retains **4 of the 8 components**, together accounting for **76.5% of total variance**.

| PC | Eigenvalue | Variance | Cumulative |
|---|---|---|---|
| PC1 | 2.443 | 30.5% | 30.5% |
| PC2 | 1.413 | 17.7% | 48.2% |
| PC3 | 1.209 | 15.1% | 63.3% |
| PC4 | 1.057 | 13.2% | 76.5% |

![Scree plot](results/images/02_scree_plot.png)

PC1 is the component that matters most for everything downstream. It loads heavily on **HbA1c (0.496)** and **Glucose (0.494)**, with **Triglycerides (0.350)**, **Systolic BP (0.341)**, and **BMI (0.333)** pulling the same direction, while **HDL (-0.225)** pulls the opposite way, the one marker in the set where higher values are protective rather than harmful. In effect, PC1 works out to a metabolic risk axis: everything that rises with metabolic syndrome loads positive, and HDL loads negative.

![PC1 loadings](results/images/03_pc1_loadings.png)
![PCA biplot](results/images/04_pca_biplot.png)

### Risk groups, defined by PC1

Splitting PC1 scores into tertiles produces three nearly identical groups: **Low Risk (3,539)**, **Intermediate Risk (3,538)**, **High Risk (3,539)**. No clinical judgment went into these labels, they're a direct product of the data.

| Risk Group | Glucose | HbA1c | HDL | Triglycerides | Total Chol. | BMI | Systolic BP | Diastolic BP |
|---|---|---|---|---|---|---|---|---|
| Low Risk | 93.6 | 5.22 | 60.6 | 65.9 | 164.2 | 23.2 | 108.8 | 60.9 |
| Intermediate Risk | 100.3 | 5.49 | 53.8 | 100.7 | 186.2 | 28.6 | 121.4 | 68.8 |
| High Risk | 130.4 | 6.46 | 47.0 | 168.2 | 199.0 | 33.1 | 134.7 | 75.0 |

Every biomarker moves in the clinically expected direction from Low to High: glucose and HbA1c rise, HDL falls, blood pressure and BMI both rise. That's a good indication PC1 is capturing something real rather than an arbitrary split.

![Boxplots by risk group](results/images/05_boxplots_by_risk_group.png)

### MANOVA: are the groups actually different

All four multivariate test statistics point the same direction, and strongly:

| Test | Statistic | F-value | p-value |
|---|---|---|---|
| Wilks' Lambda | 0.2434 | 1361.57 | < 2.2e-16 |
| Pillai's Trace | 0.7897 | 865.16 | < 2.2e-16 |
| Hotelling-Lawley Trace | 2.9728 | 1970.39 | < 2.2e-16 |
| Roy's Largest Root | 2.9263 | 3879.88 | < 2.2e-16 |

A Wilks' Lambda of 0.24 means only about a quarter of the total multivariate variance sits within groups, the rest is explained by group membership. With over 10,000 participants and an effect this large, there's little room to attribute it to chance.

### H and E matrices: where the separation comes from

MANOVA decomposes total variation into a between-group matrix (**H**) and a within-group matrix (**E**). Comparing their diagonals gives an effect size per biomarker, η² = H / (H + E):

| Biomarker | η² (variance explained by risk group) |
|---|---|
| Systolic BP | 33.1% |
| BMI | 32.1% |
| HbA1c | 24.5% |
| Glucose | 21.5% |
| Diastolic BP | 18.6% |
| Triglycerides | 17.6% |
| HDL | 12.7% |
| Total Cholesterol | 11.8% |

By this measure, blood pressure and BMI show the largest individual separation between groups. The discriminant analysis below complicates that picture somewhat.

### Discriminant analysis: one axis explains nearly all of it

Eigen-decomposing E⁻¹H produces two eigenvalues worth noting: **λ₁ = 2.926** and **λ₂ = 0.047**. The first alone accounts for **98.4%** of all the group separation. With 3 groups, up to 2 discriminant directions are theoretically possible, but in practice almost all of the separation between Low, Intermediate, and High risk lives on a single axis.

That axis, the first discriminant function z₁, is dominated by one variable:

| Biomarker | \|Loading\| on z₁ |
|---|---|
| **HbA1c** | **0.961** |
| BMI | 0.232 |
| Systolic BP | 0.098 |
| HDL | 0.085 |
| Diastolic BP | 0.065 |
| Total Cholesterol | 0.028 |
| Glucose | 0.008 |
| Triglycerides | 0.004 |

This is worth sitting with, since it appears to conflict with the η² table above. Blood pressure and BMI produce the largest differences when each variable is considered on its own. But once the correlations among all 8 biomarkers are accounted for, HbA1c is what carries the unique multivariate signal, the piece of information nothing else in the panel substitutes for. Both are true simultaneously: BP and BMI vary the most individually, HbA1c is the variable that can't be dropped.

### Follow-up ANOVAs

Every one of the 8 biomarkers differs significantly across risk groups (p < 0.001 throughout), led by Systolic BP (F = 2623.1), BMI (F = 2511), and HbA1c (F = 1722.8).

---

## What This Means in Practice

The risk stratification here came entirely from an unsupervised method, no diagnosis codes, no physician labeling, just biomarker values run through PCA. The three tiers that emerged hold up statistically (Wilks' Λ = 0.24, p ≈ 0) and align with clinical expectation.

If only one biomarker could be measured to screen someone for cardiometabolic risk, this analysis points to HbA1c, it captures nearly all of the discriminating power the full 8-variable panel provides. That's a practical finding for screening in resource-limited settings, and it's consistent with existing clinical practice, where HbA1c is already treated as a central marker for metabolic disease.

---

## Tech Stack

- R 4.3
- Base R (`prcomp()` for PCA, `manova()` and `summary.aov()` for MANOVA)
- corrplot for the correlation heatmap
- R Markdown / knitr for the reproducible report

---

## Repository Structure

```
.
├── analysis/
│   ├── Cardiometabolic_Full_Analysis.Rmd   # Full analysis with narrative: descriptives -> T^2 -> PCA -> MANOVA -> discriminant analysis
│   └── Cardiometabolic_Full_Analysis.R     # Same analysis as a plain script, no narrative
├── report/
│   └── Cardiometabolic_Full_Analysis.html  # Knitted report with all output and figures inline
├── results/
│   └── images/                             # Key plots exported from the analysis
├── presentation/
│   └── Cardiometabolic_Risk_Analysis_Presentation.pptx
├── data/
│   ├── cardiometabolic_data.csv
│   └── README.md                           # Data dictionary and source notes
└── .gitignore
```

---

## How to Run

Install the required packages:
```r
install.packages(c("corrplot", "rmarkdown", "knitr"))
```

Then either knit the full report:
```r
rmarkdown::render("analysis/Cardiometabolic_Full_Analysis.Rmd")
```

or source the plain script:
```r
source("analysis/Cardiometabolic_Full_Analysis.R")
```

Both expect `cardiometabolic_data.csv` in the working directory, adjust the path at the top of either file if needed.

---

## Author

Md Raisul Islam Roni
