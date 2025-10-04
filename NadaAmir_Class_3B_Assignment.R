library(GEOquery)             
library(affy)                 
library(arrayQualityMetrics)  
library(dplyr)    


gse_matrix <- getGEO(filename = "GSE42568_series_matrix.txt.gz")
expression_data <- exprs(gse_matrix)    
feature_data    <- fData(gse_matrix)  
phenotype_data  <- pData(gse_matrix)

sum(is.na(phenotype_data$source_name_ch1))

untar("GSE42568_RAW.tar", exdir = "GSE42568/CEL_Files")
raw_data <- ReadAffy(celfile.path = "GSE42568/CEL_Files")
raw_data 

dim(gse_matrix)
eset <- ExpressionSet(assayData = as.matrix(gse_matrix))

batch_size <- 50
n_samples <- ncol(eset)
for (i in seq(1, n_samples, by = batch_size)) {
  batch_samples <- i:min(i + batch_size - 1, n_samples)
  eset_batch <- eset[, batch_samples]
  
  outdir_name <- paste0("Results/QC_batch_", i, "_to_", max(batch_samples))
  arrayQualityMetrics(expressionset = eset_batch,
                      outdir = outdir_name,
                      force = TRUE)
}



normalized_data <- rma(raw_data)

arrayQualityMetrics(expressionset = normalized_data,
                    outdir = "Results/GSE42568_QC_Normalized",
                    force = TRUE)

processed_data <- as.data.frame(exprs(normalized_data))
dim(processed_data) 


library(matrixStats)

row_median <- rowMedians(as.matrix(processed_data))
hist(row_median, breaks = 100, freq = FALSE, main = "Median Intensity Distribution")

threshold <- 3.5
abline(v = threshold, col = "black", lwd = 2)
indx <- row_median > threshold
filtered_data <- processed_data[indx, ]

dim(filtered_data)


colnames(filtered_data) <- rownames(phenotype_data)
processed_data <- filtered_data

groups <- factor(phenotype_data$source_name_ch1,
                 levels = c("breast: normal", "breast: cancer"),
                 labels = c("normal", "cancer"))

class(groups) 
levels(groups)