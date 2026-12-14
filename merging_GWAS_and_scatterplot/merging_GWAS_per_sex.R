
library(readr)
library(dplyr)
library(purrr)

files <- c(
  F = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_merging_290926/z_Unknown_Hypertension-F_with_beta_SE.txt",
  M = "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_prepared_for_merging_290926/z_Unknown_Hypertension-M_with_beta_SE.txt"
)
read_file <- function(file, ancestry) {
  
  data <- read_delim(
    file,
    delim = "\t",
    col_types = cols(.default = col_guess()),
    show_col_types = FALSE,
    name_repair = "minimal",
    na = c("NA", "")
  )
  

  expected_columns <- c(
    "rsID",
    "A0",
    "A1",
    paste0("N_", ancestry),
    paste0("Z_", ancestry),
    paste0("SE_", ancestry),
    paste0("beta_", ancestry)
  )
  
  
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



read_data <- map2(
  .x = unname(files),
  .y = names(files),
  .f = read_file
)

names(read_data) <- names(files)


# ============================================================
# 1. Building reference allele
# ============================================================
# For a specific variants, the first A0/A1 coupled observed will be conserved
# It will work as a reference 


table_alleles_reference <- map_dfr(
  read_data,
  function(data) {
    data %>%
      select(rsID, A0, A1)
  }
) %>%
  distinct(rsID, .keep_all = TRUE) %>%
  rename(
    A0_reference = A0,
    A1_reference = A1
  )


# ============================================================
# 2. Harmonize each file according to the reference allele
# ============================================================

harmonize_file <- function(data, ancestry) {
  
  name_beta <- paste0("beta_", ancestry)
  
 
  data_harmonized <- data %>%
    left_join(
      table_alleles_reference,
      by = "rsID"
    ) %>%
    mutate(
      orientation = case_when(
        
  
        A0 == A0_reference &
          A1 == A1_reference ~ "identical",
   
        A0 == A1_reference &
          A1 == A0_reference ~ "reverse",
        
       
        TRUE ~ "not_compatible"
      )
    )
  

  not_compatible <- data_harmonized %>%
    filter(orientation == "not_compatible")
  
  if (nrow(not_compatible) > 0) {
    
    print(
      not_compatible %>%
        select(
          rsID,
          A0,
          A1,
          A0_reference,
          A1_reference
        ) %>%
        head(20)
    )
    
    stop(
      paste0(
        "A0/A1 are not compatible with the reference in the ancestry ",
        ancestry,
        "."
      )
    )
  }
  

  data_harmonized <- data_harmonized %>%
    mutate(
      !!name_beta := if_else(
        orientation == "reverse",
        - .data[[name_beta]],
        .data[[name_beta]]
      ),
      

      A0 = A0_reference,
      A1 = A1_reference
    ) %>%
    select(
      rsID,
      A0,
      A1,
      all_of(paste0("N_", ancestry)),
      all_of(paste0("Z_", ancestry)),
      all_of(paste0("SE_", ancestry)),
      all_of(paste0("beta_", ancestry))
    )
  

  data_harmonized %>%
    distinct(rsID, .keep_all = TRUE)
}


list_gwas <- map2(
  read_data,
  names(files),
  harmonize_file
)


# ============================================================
# 3.Build a unique table of alleles
# ============================================================

table_alleles <- table_alleles_reference %>%
  rename(
    A0 = A0_reference,
    A1 = A1_reference
  )


# ============================================================
# 4. retrieve A0 and A1 before merging
# ============================================================


list_gwas_for_merge <- map(
  list_gwas,
  function(data) {
    data %>%
      select(
        -A0,
        -A1
      )
  }
)


# ============================================================
# 5. Merge files by rsID
# ============================================================

fused_results <- reduce(
  list_gwas_for_merge,
  full_join,
  by = "rsID"
)


# ============================================================
# 6. Add reference allele
# ============================================================

fused_results <- table_alleles %>%
  full_join(
    fused_results,
    by = "rsID"
  )


# ============================================================
# 7. get columns in order
# ============================================================

order_of_columns <- c(
  "rsID",
  "A0",
  "A1",
  paste0("N_", names(files)),
  paste0("Z_", names(files)),
  paste0("SE_", names(files)),
  paste0("beta_", names(files))
)


final_missing_columns <- setdiff(
  order_of_columns,
  names(fused_results)
)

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




write_delim(
  fused_results,
  "/pasteur/helix/projects/GGS_JASS/WKD_Antonin/test_jass/res_290926/data_merged_290926/z_Hypertension_with_beta_SE_merged_per_sex_290926.tsv",
  delim = "\t",
  na = "NA"
)