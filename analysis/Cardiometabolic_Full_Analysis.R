############################################################
# Cardiometabolic Risk Analysis — Full Multivariate Script
# STAT-7530 | Roni & Samantha Martinez
# Data: NHANES 2011-2018 (n = 10,616)
# Variables: 8 biomarkers + Cycle + Risk Group
############################################################

# ── 0. Load data ────────────────────────────────────────────
# Set path to wherever the CSV lives on your machine
data_path <- "cardiometabolic_data.csv"   # adjust if needed
raw <- read.csv(data_path)

colnames(raw) <- c(
  "Glucose", "HbA1c", "HDL", "Triglycerides",
  "Total_Cholesterol", "BMI", "Systolic_BP", "Diastolic_BP",
  "Cycle"
)

# Quick overview
dim(raw)
head(raw)
summary(raw[, 1:8])

# Numeric matrix of the 8 biomarkers
Y_all <- as.matrix(raw[, 1:8])

############################################################
# 1.  DESCRIPTIVE — Correlation Matrix & Heatmap
############################################################
cor_matrix <- cor(Y_all)
round(cor_matrix, 3)

if (!require(corrplot, quietly = TRUE)) install.packages("corrplot")
library(corrplot)
corrplot(cor_matrix, method = "color", type = "upper",
         addCoef.col = "black", number.cex = 0.7,
         tl.col = "black", tl.srt = 45,
         title = "Correlation Matrix — 8 Cardiometabolic Biomarkers",
         mar = c(0, 0, 2, 0))

############################################################
# 2.  ONE-SAMPLE HOTELLING'S T²
#     H0: population mean vector μ = 0 (tests joint significance)
############################################################
n <- nrow(Y_all)
p <- ncol(Y_all)
ybar <- colMeans(Y_all)
S    <- cov(Y_all)

# T² statistic
T2 <- n * t(ybar) %*% solve(S) %*% ybar
cat("\nOne-Sample Hotelling T²:", round(T2, 2), "\n")

# Convert to F
F_stat <- (n - p) / ((n - 1) * p) * T2
df1    <- p
df2    <- n - p
p_val  <- pf(F_stat, df1, df2, lower.tail = FALSE)
cat(sprintf("F(%d, %d) = %.2f,  p-value = %.4e\n\n", df1, df2, F_stat, p_val))

# Interpretation: if p < 0.05, the mean biomarker profile ≠ 0 vector
# (In practice this is trivially true; more useful as a teaching bridge)

############################################################
# 3.  PRINCIPAL COMPONENT ANALYSIS
############################################################
pca_result <- prcomp(Y_all, center = TRUE, scale. = TRUE)

# ── 3a. Eigenvalues (λ = SD²) and variance explained ──────
eigenvalues  <- pca_result$sdev^2
prop_var     <- eigenvalues / sum(eigenvalues)
cum_var      <- cumsum(prop_var)

pca_table <- data.frame(
  PC          = paste0("PC", 1:p),
  Eigenvalue  = round(eigenvalues, 4),
  Proportion  = round(prop_var, 4),
  Cumulative  = round(cum_var, 4)
)
print(pca_table)

# Kaiser's rule: retain PCs with eigenvalue > 1
kaiser_pcs <- which(eigenvalues > 1)
cat("\nKaiser's Rule — retain PCs:", paste(kaiser_pcs, collapse = ", "), "\n")
cat("Variance explained by retained PCs:",
    round(cum_var[max(kaiser_pcs)] * 100, 1), "%\n\n")

# ── 3b. Scree plot ─────────────────────────────────────────
plot(eigenvalues, type = "b", pch = 19,
     xlab = "Principal Component", ylab = "Eigenvalue (λ)",
     main = "Scree Plot — Cardiometabolic PCA",
     ylim = c(0, max(eigenvalues) + 0.2))
abline(h = 1, col = "red", lty = 2)   # Kaiser threshold
text(kaiser_pcs, eigenvalues[kaiser_pcs] + 0.08,
     labels = paste0("λ=", round(eigenvalues[kaiser_pcs], 2)),
     cex = 0.75, col = "red")

# ── 3c. Loadings for retained PCs ─────────────────────────
cat("\nPC Loadings (rotation matrix):\n")
print(round(pca_result$rotation[, kaiser_pcs], 3))

# ── 3d. Loading bar chart for PC1 (dominant component) ────
barplot(sort(pca_result$rotation[, 1]),
        horiz = TRUE, las = 1,
        main = "PC1 Loadings",
        xlab = "Loading",
        col = ifelse(sort(pca_result$rotation[, 1]) < 0, "#D73027", "#4575B4"))
abline(v = 0, col = "black")

# ── 3e. Biplot ─────────────────────────────────────────────
biplot(pca_result, cex = 0.5,
       main = "PCA Biplot — PC1 vs PC2")

############################################################
# 4.  RISK GROUP ASSIGNMENT (using PC1 tertiles)
############################################################
pc_scores <- pca_result$x
raw$Risk_Group <- cut(
  pc_scores[, 1],
  breaks         = quantile(pc_scores[, 1], probs = c(0, 1/3, 2/3, 1)),
  labels         = c("Low Risk", "Intermediate Risk", "High Risk"),
  include.lowest = TRUE
)

cat("\nRisk Group Counts:\n")
print(table(raw$Risk_Group))

# Group means per biomarker
cat("\nGroup Means:\n")
print(aggregate(Y_all, by = list(Risk_Group = raw$Risk_Group), FUN = mean))

# Boxplots — all 8 variables
par(mfrow = c(2, 4), mar = c(4, 4, 2, 1))
vars   <- colnames(Y_all)
colors <- c("#66c2a5", "#fc8d62", "#e78ac3")
for (v in vars) {
  boxplot(raw[[v]] ~ raw$Risk_Group,
          main  = v,
          xlab  = "Risk Group",
          ylab  = v,
          col   = colors,
          names = c("Low", "Mid", "High"),
          cex.axis = 0.8)
}
par(mfrow = c(1, 1))

############################################################
# 5.  ONE-WAY MANOVA
############################################################
manova_model <- manova(
  cbind(Glucose, HbA1c, HDL, Triglycerides,
        Total_Cholesterol, BMI, Systolic_BP, Diastolic_BP
  ) ~ Risk_Group, data = raw
)

# ── 5a. All four multivariate test statistics ──────────────
cat("\n── Wilks' Lambda ──\n");         print(summary(manova_model, test = "Wilks"))
cat("\n── Pillai's Trace ──\n");        print(summary(manova_model, test = "Pillai"))
cat("\n── Hotelling-Lawley Trace ──\n");print(summary(manova_model, test = "Hotelling-Lawley"))
cat("\n── Roy's Largest Root ──\n");    print(summary(manova_model, test = "Roy"))

# ── 5b. H and E matrices (manual computation) ─────────────
Y      <- Y_all
g      <- raw$Risk_Group
groups <- levels(g)
grand_mean <- colMeans(Y)

E <- matrix(0, p, p)
H <- matrix(0, p, p)

for (lev in groups) {
  Yi     <- Y[g == lev, ]
  ni     <- nrow(Yi)
  mean_i <- colMeans(Yi)

  # E = within-group SSCP (error matrix)
  E <- E + t(Yi - matrix(mean_i, ni, p, byrow = TRUE)) %*%
           (Yi - matrix(mean_i, ni, p, byrow = TRUE))

  # H = between-group SSCP (hypothesis matrix)
  d <- matrix(mean_i - grand_mean, ncol = 1)
  H <- H + ni * d %*% t(d)
}

cat("\nH matrix (Between-Group SSCP):\n")
print(round(H, 2))

cat("\nE matrix (Within-Group SSCP):\n")
print(round(E, 2))

# ── 5c. Eigenvalues of E⁻¹H ───────────────────────────────
# Each eigenvalue = amount of group separation in that discriminant direction
EinvH    <- solve(E) %*% H
eig_all  <- eigen(EinvH)
eig_vals <- Re(eig_all$values)
eig_vecs <- Re(eig_all$vectors)

cat("\nEigenvalues of E⁻¹H:\n")
print(round(eig_vals, 4))

# Proportion of group separation explained by each discriminant
eig_pos  <- eig_vals[eig_vals > 1e-8]
eig_prop <- eig_pos / sum(eig_pos)
cat("\nProportion of group separation per discriminant:\n")
print(round(eig_prop, 4))
cat(sprintf("\nFirst discriminant captures %.1f%% of all group separation\n",
            eig_prop[1] * 100))

# ── 5d. First discriminant function ───────────────────────
disc1 <- eig_vecs[, 1]
names(disc1) <- colnames(Y)
cat("\nFirst Discriminant Function (z1 = a'y) — loadings:\n")
print(round(disc1, 4))
cat("\nVariables ranked by |loading| on z1:\n")
print(sort(abs(disc1), decreasing = TRUE))

# ── 5e. Follow-up univariate ANOVAs ───────────────────────
cat("\nFollow-up Univariate ANOVAs:\n")
print(summary.aov(manova_model))

############################################################
# 6.  CLEAN RESULTS TABLE (for presentation)
############################################################
results_table <- data.frame(
  Test      = c("Wilks' Lambda", "Pillai's Trace",
                "Hotelling-Lawley", "Roy's Largest Root"),
  Statistic = c(
    summary(manova_model, test = "Wilks")$stats[1, 2],
    summary(manova_model, test = "Pillai")$stats[1, 2],
    summary(manova_model, test = "Hotelling-Lawley")$stats[1, 2],
    summary(manova_model, test = "Roy")$stats[1, 2]
  ),
  F_value   = c(
    summary(manova_model, test = "Wilks")$stats[1, 3],
    summary(manova_model, test = "Pillai")$stats[1, 3],
    summary(manova_model, test = "Hotelling-Lawley")$stats[1, 3],
    summary(manova_model, test = "Roy")$stats[1, 3]
  ),
  p_value   = c(
    summary(manova_model, test = "Wilks")$stats[1, 6],
    summary(manova_model, test = "Pillai")$stats[1, 6],
    summary(manova_model, test = "Hotelling-Lawley")$stats[1, 6],
    summary(manova_model, test = "Roy")$stats[1, 6]
  )
)
cat("\n── Clean MANOVA Results Table ──\n")
print(results_table)
