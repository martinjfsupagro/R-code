# ============================================================
# VERSION FINALE - AVEC "|" COMME SÉPARATEUR ET NETTOYAGE
# ============================================================

#' Créer un fichier FASTA avec options avancées
create_fasta_advanced <- function(data,
                                  output_file,
                                  id_column = "Specimen_ID",
                                  sequence_column = "Sequence",
                                  taxonomy_cols = c("Phylum", "Class", "Order", 
                                                    "Family", "Genus", "Species"),
                                  separator = "|",  # Changé de "_" à "|"
                                  wrap_sequence = NULL,
                                  filter_ambiguous = FALSE,
                                  max_ambiguous_percent = 5) {
  
  cat("\n")
  cat(rep("=", 60), "\n", sep = "")
  cat("CRÉATION DU FICHIER FASTA\n")
  cat(rep("=", 60), "\n\n")
  
  # Statistiques initiales
  cat("Séquences dans le dataframe:", nrow(data), "\n")
  
  # Filtrer les séquences ambiguës si demandé
  if (filter_ambiguous) {
    cat("\nFiltrage des séquences ambiguës...\n")
    n_before <- nrow(data)
    
    data <- data %>%
      mutate(
        n_count = str_count(!!sym(sequence_column), "[^ATCG]"),
        n_percent = (n_count / nchar(!!sym(sequence_column))) * 100
      ) %>%
      filter(n_percent <= max_ambiguous_percent) %>%
      select(-n_count, -n_percent)
    
    n_removed <- n_before - nrow(data)
    cat("✓ Séquences avec >", max_ambiguous_percent, "% de bases ambiguës supprimées:", 
        n_removed, "\n")
  }
  
  # Construire les en-têtes
  cat("\nConstruction des en-têtes FASTA...\n")
  
  fasta_data <- data %>%
    mutate(
      taxonomy_string = pmap_chr(
        select(., all_of(taxonomy_cols)),
        function(...) {
          tax_values <- c(...)
          # Remplacer les NA, vides ou "NA" par des chaînes vides
          tax_values <- ifelse(
            is.na(tax_values) | tax_values == "" | tax_values == "NA",
            "",
            tax_values
          )
          # NETTOYER les caractères problématiques
          # 1. Remplacer les espaces par des underscores
          tax_values <- gsub(" ", "_", tax_values)
          # 2. Remplacer les points par des underscores
          tax_values <- gsub("\\.", "_", tax_values)
          # 3. Optionnel : supprimer d'autres caractères problématiques
          tax_values <- gsub("[(),;:'\"]", "", tax_values)
          
          # Filtrer les valeurs vides
          tax_values <- tax_values[tax_values != ""]
          if (length(tax_values) == 0) {
            return("")
          } else {
            return(paste(tax_values, collapse = separator))
          }
        }
      ),
      fasta_header = if_else(
        taxonomy_string != "",
        paste0(!!sym(id_column), separator, taxonomy_string),
        as.character(!!sym(id_column))
      )
    )
  
  # Gérer les doublons
  duplicates <- sum(duplicated(fasta_data$fasta_header))
  if (duplicates > 0) {
    warning("⚠️  ", duplicates, " en-têtes dupliqués détectés. Ajout de numéros...")
    fasta_data <- fasta_data %>%
      group_by(fasta_header) %>%
      mutate(
        row_num = row_number(),
        group_size = n(),
        fasta_header = ifelse(
          group_size > 1,
          paste0(fasta_header, separator, row_num),
          fasta_header
        )
      ) %>%
      ungroup() %>%
      select(-row_num, -group_size)
  }
  
  cat("✓ En-têtes créés:", nrow(fasta_data), "\n")
  cat("✓ En-têtes uniques:", n_distinct(fasta_data$fasta_header), "\n")
  
  # Statistiques sur la taxonomie
  cat("\n--- STATISTIQUES TAXONOMIQUES ---\n")
  for (col in taxonomy_cols) {
    n_present <- sum(!is.na(fasta_data[[col]]) & 
                       fasta_data[[col]] != "" & 
                       fasta_data[[col]] != "NA")
    percent <- round((n_present / nrow(fasta_data)) * 100, 1)
    cat(sprintf("%-12s: %5d (%5.1f%%)\n", col, n_present, percent))
  }
  
  # Écrire le fichier
  cat("\n--- ÉCRITURE DU FICHIER ---\n")
  cat("Fichier:", output_file, "\n")
  
  con <- file(output_file, "w")
  
  pb <- txtProgressBar(min = 0, max = nrow(fasta_data), style = 3)
  
  for (i in 1:nrow(fasta_data)) {
    writeLines(paste0(">", fasta_data$fasta_header[i]), con)
    
    seq <- fasta_data[[sequence_column]][i]
    
    if (!is.null(wrap_sequence) && wrap_sequence > 0) {
      seq_length <- nchar(seq)
      for (start in seq(1, seq_length, by = wrap_sequence)) {
        end <- min(start + wrap_sequence - 1, seq_length)
        writeLines(substr(seq, start, end), con)
      }
    } else {
      writeLines(seq, con)
    }
    
    setTxtProgressBar(pb, i)
  }
  
  close(pb)
  close(con)
  
  cat("\n\n✓ Fichier FASTA créé avec succès!\n")
  cat("  Chemin:", output_file, "\n")
  cat("  Nombre de séquences:", nrow(fasta_data), "\n")
  cat("  Taille:", round(file.size(output_file) / 1024^2, 2), "MB\n")
  
  # Aperçu
  cat("\n--- APERÇU DES EN-TÊTES (10 premiers) ---\n")
  for (i in 1:min(10, nrow(fasta_data))) {
    cat(i, ":", fasta_data$fasta_header[i], "\n")
  }
  
  return(invisible(fasta_data))
}

# ============================================================
# UTILISATION
# ============================================================

# Recréer le fichier FASTA avec la bonne nomenclature
output_fasta <- file.path(getwd(), "helmynthes_COI", "all_sequences.fasta")

fasta_result <- create_fasta_advanced(
  data = all_sequences_clean,
  output_file = output_fasta,
  filter_ambiguous = FALSE,
  wrap_sequence = NULL
)



# 1. Lire les premières lignes
readLines("D:/R-code/Helminthes/helmynthes_COI/all_sequences.fasta", n = 20)

# 2. Compter les séquences (nombre de lignes commençant par >)
length(grep("^>", readLines("D:/R-code/Helminthes/helmynthes_COI/all_sequences.fasta")))

# 3. Voir quelques en-têtes
headers <- grep("^>", readLines("D:/R-code/Helminthes/helmynthes_COI/all_sequences.fasta"), value = TRUE)
head(headers, 20)

# 4. Si vous avez Biostrings (Bioconductor)
library(Biostrings)
sequences <- readDNAStringSet("D:/R-code/Helminthes/helmynthes_COI/all_sequences.fasta")
summary(width(sequences))  # Distribution des longueurs
```

## Format des en-têtes

Comme vous pouvez le voir dans l'aperçu, vos en-têtes sont au format :
```
>KF581196_Nematoda_Enoplea_Trichocephalida_Trichosomoididae_Anatrichosoma_Anatrichosoma sp. A65