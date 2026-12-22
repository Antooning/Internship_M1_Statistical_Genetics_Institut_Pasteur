library(readr)
library(dplyr)
library(purrr)

files <- c(
  AFR = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_merging_290926/z_MVP_Hypertension-AFR_with_beta_SE.txt",
  AMR = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_merging_290926/z_MVP_Hypertension-AMR_with_beta_SE.txt",
  EAS = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_merging_290926/z_MVP_Hypertension-EAS_with_beta_SE.txt",
  EUR = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_merging_290926/z_MVP_Hypertension-EUR_with_beta_SE.txt"
)

output_file <- "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_merged_290926/z_Hypertension_with_beta_SE_merged_per_ancestry_290926.tsv"


# ============================================================
# 0. Lecture des fichiers
# ============================================================

read_file <- function(file, ancestry) {
  
  data <- read_delim(
    file,
    delim = "\t",
    # chrom en caractère pour éviter des conflits de type entre fichiers (ex. "X")
    col_types = cols(
      .default = col_guess(),
      chrom = col_character(),
      pos   = col_double()
    ),
    show_col_types = FALSE,
    name_repair = "minimal",
    na = c("NA", "")
  )
  
  # Colonnes attendues
  expected_columns <- c(
    "rsID",
    "chrom",
    "pos",
    "A0",
    "A1",
    paste0("N_eff_", ancestry),
    paste0("Z_", ancestry),
    paste0("SE_", ancestry),
    paste0("beta_", ancestry)
  )
  
  # Vérifier les colonnes manquantes
  missing_columns <- setdiff(expected_columns, names(data))
  
  if (length(missing_columns) > 0) {
    stop(
      paste(
        "Missing column in the file", file, ":",
        paste(missing_columns, collapse = ", ")
      )
    )
  }
  
  data
}

# Lire tous les fichiers  <-- c'est ce bloc qui manquait
read_data <- map2(
  .x = unname(files),
  .y = names(files),
  .f = read_file
)

names(read_data) <- names(files)


# ============================================================
# 1. Table de référence (position + allèles)
# ============================================================
# Pour chaque rsID, le premier couple chrom/pos/A0/A1 rencontré sert de référence

table_alleles_reference <- map_dfr(
  read_data,
  function(data) {
    data %>% select(rsID, chrom, pos, A0, A1)
  }
) %>%
  distinct(rsID, .keep_all = TRUE) %>%
  rename(
    chrom_reference = chrom,
    pos_reference   = pos,
    A0_reference    = A0,
    A1_reference    = A1
  )


# ============================================================
# 2. Harmonisation de chaque fichier
# ============================================================

harmonize_file <- function(data, ancestry) {
  
  name_beta <- paste0("beta_", ancestry)
  name_z    <- paste0("Z_", ancestry)
  
  data_harmonized <- data %>%
    left_join(table_alleles_reference, by = "rsID") %>%
    mutate(
      orientation = case_when(
        A0 == A0_reference & A1 == A1_reference ~ "identical",
        A0 == A1_reference & A1 == A0_reference ~ "reverse",
        TRUE ~ "not_compatible"
      )
    )
  
  not_compatible <- data_harmonized %>%
    filter(orientation == "not_compatible")
  
  if (nrow(not_compatible) > 0) {
    print(
      not_compatible %>%
        select(rsID, chrom, pos, A0, A1, A0_reference, A1_reference) %>%
        head(20)
    )
    stop(
      paste0(
        "A0/A1 are not compatible with the reference in the ancestry ",
        ancestry, "."
      )
    )
  }
  
  # Signaler les rsID dont la position diffère de la référence
  diff_pos <- data_harmonized %>%
    filter(chrom != chrom_reference | pos != pos_reference)
  
  if (nrow(diff_pos) > 0) {
    warning(
      nrow(diff_pos),
      " variants with chrom/pos different from reference in ",
      ancestry
    )
  }
  
  data_harmonized %>%
    mutate(
      # Inverser beta ET Z si l'orientation est inversée
      !!name_beta := if_else(orientation == "reverse", -.data[[name_beta]], .data[[name_beta]]),
      !!name_z    := if_else(orientation == "reverse", -.data[[name_z]],    .data[[name_z]])
    ) %>%
    select(
      rsID,
      all_of(paste0("N_eff_", ancestry)),
      all_of(name_z),
      all_of(paste0("SE_", ancestry)),
      all_of(name_beta)
    ) %>%
    distinct(rsID, .keep_all = TRUE)
}

list_gwas <- map2(
  read_data,
  names(files),
  harmonize_file
)


# ============================================================
# 3. Table unique : rsID, chrom, pos, A0, A1
# ============================================================

table_alleles <- table_alleles_reference %>%
  rename(
    chrom = chrom_reference,
    pos   = pos_reference,
    A0    = A0_reference,
    A1    = A1_reference
  )


# ============================================================
# 4. Fusion des fichiers par rsID
# ============================================================

fused_results <- reduce(
  list_gwas,
  full_join,
  by = "rsID"
)


# ============================================================
# 5. Ajout de chrom, pos et des allèles de référence
# ============================================================

fused_results <- table_alleles %>%
  full_join(fused_results, by = "rsID")


# ============================================================
# 6. Ordre des colonnes
# ============================================================

order_of_columns <- c(
  "rsID",
  "chrom",
  "pos",
  "A0",
  "A1",
  paste0("N_eff_", names(files)),
  paste0("Z_", names(files)),
  paste0("SE_", names(files)),
  paste0("beta_", names(files))
)

final_missing_columns <- setdiff(order_of_columns, names(fused_results))

if (length(final_missing_columns) > 0) {
  stop(
    paste(
      "Missing columns in final result:",
      paste(final_missing_columns, collapse = ", ")
    )
  )
}

fused_results <- fused_results %>%
  select(all_of(order_of_columns))

# Optionnel : trier par chromosome puis position
# (suppressWarnings car as.numeric("X") donne NA)
# fused_results <- fused_results %>%
#   arrange(suppressWarnings(as.numeric(chrom)), chrom, pos)


# ============================================================
# 7. Écriture du fichier
# ============================================================

write_delim(
  fused_results,
  output_file,
  delim = "\t",
  na = "NA"
)

cat("Fichier écrit :", output_file, "\n")
cat("Nombre de variants :", nrow(fused_results), "\n")