# Data

`cardiometabolic_data.csv` — 10,616 rows, 9 columns.

## Source

Derived from NHANES (National Health and Nutrition Examination Survey), pooling the 2011–2018 cycles. NHANES is run by the CDC's National Center for Health Statistics and is publicly available at [wwwn.cdc.gov/nchs/nhanes](https://wwwn.cdc.gov/nchs/nhanes/).

## Columns

| Column in file | Renamed to | Description |
|---|---|---|
| `LBXGLU` | `Glucose` | Fasting blood glucose (mg/dL) |
| `LBXGH` | `HbA1c` | Glycated hemoglobin (%) |
| `LBDHDD` | `HDL` | HDL cholesterol (mg/dL) |
| `LBXTR` | `Triglycerides` | Serum triglycerides (mg/dL) |
| `LBXTC` | `Total_Cholesterol` | Total cholesterol (mg/dL) |
| `BMXBMI` | `BMI` | Body mass index (kg/m²) |
| `BPXSY1` | `Systolic_BP` | Systolic blood pressure, first reading (mmHg) |
| `BPXDI1` | `Diastolic_BP` | Diastolic blood pressure, first reading (mmHg) |
| `Cycle` | `Cycle` | NHANES survey cycle (e.g. "G (2011-2012)") |

No missing values in any column. The analysis scripts rename these columns on load, see the top of `Cardiometabolic_Full_Analysis.R` or `.Rmd`.
