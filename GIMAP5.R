library(HardyWeinberg)
library(LDheatmap)
library(snpStats)
library(genetics)

data(GIMAP5)
geno_raw <- GIMAP5$snp.data
geno <- new("SnpMatrix", geno_raw)
class(geno)

#missing
qc <- col.summary(geno)
callrate <- qc$Call.rate
callrate

row_callrate <- row.summary(geno)$Call.rate
summary(row_callrate)

#remove
bad_samples <- which(row_callrate == 0)
geno_clean <- geno[-bad_samples, ]
geno_clean
summary(geno_clean)

geno_char <- as(geno_clean, "character")
head(geno_char)
write.table(geno_char, file = "geno_clean.txt", sep = "\t", quote = FALSE)

geno_char_mk <- makeGenotypes(geno_char)

#maf
maf_values <- c()
for(i in 1:ncol(geno_char_mk)){
  freqs <- summary(geno_char_mk[,i])$allele.freq[,2]
  maf_values[i] <- min(freqs, na.rm=TRUE)
}
maf

plot(maf_values, ylim=c(0,0.6), pch=16, col="darkblue",
     main="Minor Allele Frequency (GIMAP5)",
     xlab="SNP Index", ylab="MAF")
abline(h=0.05, col="red", lwd=2)
maf_cutoff  <- 0.05

#het

HET <- c()
for(i in 1:ncol(geno_char_mk)){
  HET[i] <- summary(geno_char_mk[,i])$Hu
}
plot(HET, ylim=c(0,1), pch=16, col="darkgreen",
     main="Heterozygosity (GIMAP5)",
     xlab="SNP Index", ylab="Heterozygosity (Hu)")
abline(h=0.05, col="red", lwd=2)
HET_cutoff  <- 0.05

# (iii) QC by Polymorphism Information Content (PIC)

PIC_values <- c()
for(i in 1:ncol(geno_char_mk)){
  freqs <- summary(geno_char_mk[,i])$allele.freq[,2]
  p <- freqs[1]
  q <- freqs[2]
  if(!is.na(p) && !is.na(q)){
    PIC_values[i] <- 1 - (p^2 + q^2) - (2 * (p^2) * (q^2))
  } else {
    PIC_values[i] <- NA
  }
}

plot(PIC_values, ylim=c(0,0.5), pch=16, col="yellow",
     main="Polymorphism Information Content (PIC)",
     xlab="SNP Index", ylab="PIC Value")
abline(h=0.1, col="red", lwd=2)
pic_cutoff  <- 0.05

# Identify SNPs that fail QC (e.g., MAF < 0.05)
failed_snps <- which(maf_values < 0.05)
cat("Number of SNPs failing MAF < 0.05:", length(failed_snps), "\n")


#LD Measures 
ld_calc <- LD(geno_char_mk)
r2_matrix <- ld_calc$`R^2`
r2_matrix
d_prime_matrix <- ld_calc$`D'`
d_prime_matrix

LDheatmap(GIMAP5$snp.data, 
          genetic.distances = GIMAP5$snp.support$Position, 
          LDmeasure = "D", 
          title = "Pairwise LD (D') Heatmap",
          add.map = TRUE, text=TRUE)
LDheatmap(GIMAP5$snp.data, 
          genetic.distances = GIMAP5$snp.support$Position, 
          LDmeasure = "r", 
          title = "Pairwise LD (r^2) Heatmap",
          add.map = TRUE, text=TRUE)

#HWE

phwe<-c()
for (i in 1:ncol(geno_char_mk)){
  phwe[i] <- HWE.test(geno_char_mk[,i])$test$p.value
}

phwe
plot(phwe, 
     pch = 16, 
     type = "p", 
     ylim = c(0, 1),
     xlab = "SNP Index",
     ylab = "HWE p-value",
     main = "Hardy-Weinberg Equilibrium Test")

abline(h = 0.05, col = "red", lwd = 2)

#gene_data <- gene_data[phwe>=0.05]
raw_num <- as(GIMAP5$snp.data, "numeric")
AA <- colSums(raw_num == 0, na.rm = TRUE)
AB <- colSums(raw_num == 1, na.rm = TRUE)
BB <- colSums(raw_num == 2, na.rm = TRUE)
geno_counts <- cbind(AA, AB, BB)
geno_counts

HWTernaryPlot(geno_counts, 
              main = "Ternary Plot for HWE")
allp <- matrix(0, nrow(geno_counts), 7)
for(i in 1:nrow(geno_counts)){ 
  r <- HWAlltests(geno_counts[i,]) 
  allp[i,] <- r$`p-value`
}
hwe_cutoff  <- 0.05

### P value List
colnames(allp) <- c("Chi-sq", "LR", "Fisher", "Permutation", "M-Mid-p", "M-Chisq", "M-LR")
rownames(allp) <- colnames(GIMAP5$snp.data)
hwe_p_list <- round(allp, 5)
print(hwe_p_list)
hwe_p_list

# Thresholds for Removal
maf_cutoff  <- 0.05
hwe_cutoff  <- 0.05
pic_cutoff  <- 0.05
HET_cutoff  <- 0.05


hwe_p_df <- as.data.frame(hwe_p_list)

keep_indices <- which(maf_values >= maf_cutoff & 
                        HET >= HET_cutoff &
                        PIC_values >= pic_cutoff & 
                        hwe_p_df$`Chi-sq` >= hwe_cutoff)

SNPs_after_QC <- geno_char_mk[, keep_indices]
SNPs_after_QC
# Safely remove redundant SNPs
redundant_snps <- c("SNP6")
SNPs_final <- SNPs_after_QC[, !(colnames(SNPs_after_QC) %in% redundant_snps)]

cat("Original number of markers:", ncol(geno_char_mk), "\n")
cat("Markers after QC and manual pruning:", ncol(SNPs_final), "\n")

##Assotiation test

set.seed(123)
phenotype <- sample(c(0,1),
                    nrow(SNPs_final),
                    replace=TRUE)
table(phenotype)

assoc_p <- rep(NA, ncol(SNPs_final))
for(i in 1:ncol(SNPs_final)){
  g <- as(SNPs_final[,i], "numeric")
  model <- glm(phenotype ~ g,
               family=binomial)
  assoc_p[i] <- summary(model)$coefficients[2,4]
}
assoc_p

plot(assoc_p,
     pch=16,
     col="darkorange",
     ylim=c(0,1),
     xlab="SNP Index",
     ylab="Association p-value",
     main="SNP Association Results")

abline(h=0.05,col="red",lwd=2)

#############################
# 1. Prepare Genotype Data
# Convert SnpMatrix to numeric (0=Homozygous Ref, 1=Heterozygous, 2=Homozygous Var)
snps_num <- as(GIMAP5$snp.data, "numeric")
n_samples <- nrow(snps_num)
n_snps <- ncol(snps_num)

# Handle Missing Data (Imputation: Slide 93 style)
# Replace NA with the mean genotype to ensure the simulation runs smoothly
for(i in 1:n_snps) {
  snps_num[is.na(snps_num[,i]), i] <- mean(snps_num[,i], na.rm = TRUE)
}


# (i) Phenotype Simulation (As per Lecture Slides 86, 90, 92)

set.seed(123) # For reproducibility

# We assume SNP 1 is the "Causal SNP"
causal_snp <- snps_num[, 1]

# Define parameters for the Genotypic Relative Risk (GRR - Slide 92)
beta_effect <- 1.5  # Effect size (The "strength" of the association)
intercept <- -2.0   # Base prevalence of the disease (Intercept)

# Calculate probabilities using the Logistic Model (Slide 86/90 logic)
# Logit(P) = Intercept + Beta * Genotype
log_odds <- intercept + (beta_effect * causal_snp)
prob_disease <- 1 / (1 + exp(-log_odds)) # Convert Log-odds to Probability

# Generate Binary Phenotype (0 = Healthy Control, 1 = Diseased Case)
# Using rbinom (Computer Simulation)
phenotype <- rbinom(n_samples, 1, prob_disease)
phenotype

cat("Simulation Complete: Generated", sum(phenotype), "Cases and", 
    n_samples - sum(phenotype), "Controls.\n")


# (ii) Association Testing (Suitable Individual Genotype vs Phenotype)

assoc_p_values <- numeric(n_snps)

for(i in 1:n_snps) {
  # Perform Logistic Regression (Standard for Case-Control studies)
  # Model: Disease_Status ~ SNP_Genotype
  model <- glm(phenotype ~ snps_num[, i], family = "binomial")
  model
  
  # Extract the P-value for the SNP (the 2nd coefficient)
  summary_stats <- summary(model)$coefficients
  if(nrow(summary_stats) > 1) {
    assoc_p_values[i] <- summary_stats[2, 4]
  } else {
    assoc_p_values[i] <- NA
  }
}


# (iii) Report Results (g)

# Create a results table
assoc_results <- data.frame(
  SNP = colnames(GIMAP5$snp.data),
  P_Value = assoc_p_values,
  log10P = -log10(assoc_p_values)
)

# Print top significant SNPs
print("--- Top Association Test Results ---")
print(assoc_results[order(assoc_results$P_Value), ])

# Manhattan-style plot for report visualization
plot(assoc_results$log10P, 
     pch = 19, col = "darkgreen",
     main = "Association Test: -log10(P-values)",
     xlab = "SNP Index", ylab = "-log10(P-value)",
     ylim = c(0, max(assoc_results$log10P, na.rm=T) + 1))

# Add a significance threshold line (alpha = 0.05)
abline(h = -log10(0.05), col = "red", lty = 2, lwd = 2)



