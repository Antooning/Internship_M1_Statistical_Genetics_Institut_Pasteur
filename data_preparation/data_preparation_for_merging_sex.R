# Lire le fichier initial
data <- read.table(
  "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_from_JASS/harmonized_GWAS_1_file_EUR_8972f56a0c8a0bffc6eee10f85b4b8ce/z_Unknown_Hypertension-F.txt",
  header = TRUE,
  sep = "\t",
  quote = "\"",
  dec = ".",
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8"
)


modified_data <- data


modified_data$N_F <- modified_data$N
modified_data$Z_F <- modified_data$Z
    
SE <- 1/sqrt(modified_data$N_F)
modified_data$SE_F <- c(SE)

beta <- modified_data$Z/sqrt(modified_data$N_F)

modified_data$beta_F <- c(beta)


modified_data$chrom <- NULL
modified_data$pos <- NULL
modified_data$P <- NULL
modified_data$Z <- NULL


write.table(
  modified_data,
  "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_merging_290926/z_Unknown_Hypertension-F_with_beta_SE.txt",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE,
  fileEncoding = "UTF-8"
)