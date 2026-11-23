
## ==============================================================================
## Microbiome Classification and Differential Abundance Analysis
## Author: Peter Mangani
## Date: September 2023
## Purpose : Script for taxonomic data
## Project: Msc Bioinformatics Project
# # ==============================================================================

## Initialization
rm(list = ls()) # Uncomment if you need to clear workspace

library(tidyverse)
library(caret)
library(randomForest)
library(pROC)
library(stringr)
library(missForest)
library(logistf)

# path detection for both RStudio and command-line execution
current_dir <- tryCatch({
  dirname(rstudioapi::getSourceEditorContext()$path)
}, error = function(e) {
  getwd()
})

############### Input metadata, ASV and Taxonomy table #################

## import ASV table
asv <- read.table(file.path(current_dir, "/Analysis/table_from_biom.tsv"), sep = "\t", header = TRUE, row.names = 1, stringsAsFactors = TRUE)
dim(asv) ## [1] 4377  529

## Import Sample Metadata
metadata <- read.table(file.path(current_dir, "/Analysis/sample_metadata.tsv"), sep = "\t", header = TRUE, row.names = 1, stringsAsFactors = TRUE)
dim(metadata) ## [1] 536  13

## import taxonomy
taxonomy <- read.table(file.path(current_dir, "/Analysis/taxa_metadata.tsv"), sep = "\t", header = TRUE, row.names = 1, stringsAsFactors = TRUE)
dim(taxonomy) ## [1] 5689  3

## perform inner join on asv with taxonomy 
asv_taxa <- inner_join(asv, taxonomy, by = "asv")
dim(asv_taxa) ## [1] 4377  531


## Binning & Genus-Level Aggregation
tax_table <- str_split_fixed(asv_taxa$Taxon, ";", n = 8)

asv_taxa <- data.frame(genus = tax_table[, 6], asv_taxa)

asv_taxa <- asv_taxa[!(asv_taxa$genus == "g__"), ] 
asv_taxa <- asv_taxa[!(asv_taxa$genus == ""), ] 

txonID <- which(colnames(asv_taxa) == "Taxon") 
asv_taxa <- asv_taxa[, -txonID] 

confID <- which(colnames(asv_taxa) == "Confidence") 
asv_taxa <- asv_taxa[, -confID] 

row.names(asv_taxa) <- asv_taxa[, 2]

otu <- asv_taxa[, -2]
dim(otu) ## [1] 2338  530

otu <- aggregate(otu[, -1], by = list(otu$genus), sum)
dim(otu) ## [1] 329  530

rownames(otu) <- otu[, 1]
otu <- otu[, -1]
dim(otu) ## [1] 329  529

y <- t(otu)

## Identify common samples between metadata and otu table
common_samples <- intersect(rownames(metadata), colnames(otu))
length(common_samples) # 528

otu <- otu[, common_samples]
metadata <- metadata[common_samples, ]

all(rownames(metadata) == colnames(otu)) # TRUE


## Normalization 
#calculate relative abundance of each genus by dividing its value by the total reads per sample
otu <- sweep(otu, 2, colSums(otu), "/")
otu[is.na(otu)] <- 0 

## Prepare for training
x <- data.matrix(otu)
x <- t(x)

metadata[is.na(metadata)] <- 0 
metadata$Identifier <- as.factor(metadata$Identifier)

################ Train and Test ###############

set.seed(1000)
train_index <- createDataPartition(metadata$Identifier, p = 0.8, list = FALSE) 

x.train <- x[train_index, ] 
y.train <- metadata$Identifier[train_index]

x.test <- x[-train_index, ]
y.test <- metadata$Identifier[-train_index]

train_control <- trainControl(
  method = "cv",
  number = 5, 
  summaryFunction = twoClassSummary, 
  classProbs = TRUE 
)

set.seed(1000)
rf_train <- train(
  x = x.train, 
  y = as.factor(y.train),
  method = 'rf',
  metric = "ROC", 
  trControl = train_control
)
rf_train

rf_test <- predict(rf_train, x.test) 
conf_matrix <- confusionMatrix(rf_test, y.test)
conf_matrix$table
conf_matrix$byClass

rf_test <- predict(rf_train, x.test, type = "prob")
rf_test <- rf_test[, 1]

############ Plot ROC curve ############
rf <- roc(y.test, rf_test) 
auc <- rf$auc
cat("Area under the curve:", auc, "\n")

pdf(file.path(current_dir, "ROC_curve_taxonomy.pdf"))
plot(rf, col = "blue", legacy.axes = TRUE, main = "ROC Curve Plot - Bacteria taxa abundances", 
     xlab = "False Positive Rate", ylab = "True Positive Rate", print.auc = TRUE)
legend("bottomright", legend = c("Random Forest", "Reference Line(Random Chance)"), col = c("blue", "grey"), lwd = 2)
dev.off()

########## Feature Importance & Differential Abundance ###########
impVars <- varImp(rf_train) 
ImpMeasure <- data.frame(impVars$importance)
ImpMeasure <- ImpMeasure[order(ImpMeasure$Overall, decreasing = TRUE), , drop = FALSE]
ImpMeasure_top30 <- ImpMeasure[1:nrow(ImpMeasure), , drop = FALSE]

ImpMeasure

healthy_row_names <- row.names(metadata %>% filter(LAZ >= -2))
stunted_row_names <- row.names(metadata %>% filter(LAZ < -2))

stunted_taxa <- as.data.frame(x[row.names(x) %in% stunted_row_names, ])
healthy_taxa <- as.data.frame(x[row.names(x) %in% healthy_row_names, ])

p_values <- vector("numeric", length = ncol(healthy_taxa))
w_stats <-vector("numeric", length = ncol(healthy_taxa))
counter <- 1

for (variable in colnames(healthy_taxa)) {
  healthy_values <- healthy_taxa[variable]
  stunted_values <- stunted_taxa[variable]  
  
  # Perform a Wilcoxon test statistical calculation
  test_result <- wilcox.test(healthy_values[, 1], stunted_values[, 1])
  p_values[counter] <- test_result$p.value
  w_stats[counter] <- test_result$statistic
  counter <- counter + 1 
}

adjusted_p_values <- p.adjust(p_values, method = "BH")

ggplot(ImpMeasure_top30, aes(x = reorder(rownames(ImpMeasure_top30), Overall), y = Overall)) +
  geom_bar(stat = "identity", fill = "blue", width = 0.5) +
  coord_flip() +
  labs(x = "Taxa", y = "Importance", title = "Feature Importance Plot")

########## Compute Odds Ratios (OR), 95% CI & Logit P-values ###########

# Define binary outcome: 1 = Stunted (LAZ < -2), 0 = Healthy (LAZ >= -2)
outcome_binary <- ifelse(metadata$LAZ < -2, 1, 0)

# Scale relative abundance (0-1) to percentage (0-100) so OR reflects a 1% increase
x_zscore <- scale(x)

n_taxa <- nrow(ImpMeasure_top30)
or_values    <- rep(NA_real_, n_taxa)
ci_lower     <- rep(NA_real_, n_taxa)
ci_upper     <- rep(NA_real_, n_taxa)
logit_p_vals <- rep(NA_real_, n_taxa)

for (i in seq_len(n_taxa)) {
  taxon_name <- row.names(ImpMeasure_top30)[i]
  taxon_z <- x_zscore[, taxon_name]

  # Skip genera with zero variance (e.g., all zeros across samples -> NaN after scale())
  if (all(is.na(taxon_z)) || sd(taxon_z, na.rm = TRUE) == 0) next
  
  # Fit Firth's penalized logistic regression on Z-score standardized abundance
  fit <- tryCatch(
    logistf(outcome_binary ~ taxon_z, pl = FALSE),
    error = function(e) NULL
  )
  
  if (!is.null(fit)) {
    est <- fit$coefficients["taxon_z"]
    se  <- sqrt(diag(vcov(fit)))["taxon_z"]
    
    or_values[i]    <- exp(est)
    ci_lower[i]     <- exp(est - 1.96 * se)
    ci_upper[i]     <- exp(est + 1.96 * se)
    logit_p_vals[i] <- fit$prob["taxon_z"]
  }
}

# Compute BH-adjusted p-values specifically for the logistic regression models
logit_adj_p_vals <- p.adjust(logit_p_vals, method = "BH")
# Combine Wilcoxon and Logit metrics into the final results dataframe
results <- cbind(ImpMeasure_top30, W_statistic = w_stats,w_pvalue= p_values,w_pvalue_adj= adjusted_p_values, OR= or_values,
                 CI_95_lower =ci_lower, CI_95_uper =ci_upper, logit_pvalue= logit_p_vals,logit_adj_pvalue= logit_adj_p_vals
)
  
print(results)
results <-results[results$w_pvalue <=0.05,]

print (results)
results <-results[results$w_pvalue_adj <=0.05,]

results

