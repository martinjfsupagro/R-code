# ============================================================
# SCRIPT : Fusion et nettoyage des fichiers CSV BOLD
# Auteur : Jean-François
# Description : Combine tous les CSV de séquences et applique
#               des filtres de qualité
# ============================================================

library(tidyverse)

# ============================================================
# CONFIGURATION
# ============================================================

CLEAN_CONFIG <- list(
  database_dir = file.path(getwd(), "helmynthes_COI", "database"),
  output_dir = file.path(getwd(), "helmynthes_COI"),
  pattern = "Order_.*\\.csv",
  min_seq_length = 200,       # Longueur minimale en bp
  max_seq_length = 1000,      # Longueur maximale en bp (optionnel)
  remove_duplicates = TRUE,   # Supprimer les séquences identiques
  remove_ambiguous = TRUE     # Supprimer les séquences avec trop de N
)

# ============================================================
# FONCTIONS
# ============================================================

#' Combiner et nettoyer les fichiers CSV BOLD
#' @param config Liste de configuration
#' @return Dataframe nettoyé
combine_and_clean_bold_data <- function(config) {
  
  cat("\n")
  cat(rep("=", 60), "\n", sep = "")
  cat("FUSION ET NETTOYAGE DES DONNÉES BOLD\n")
  cat(rep("=", 60), "\n\n")
  
  # Vérifier que le répertoire existe
  if (!dir.exists(config$database_dir)) {
    stop("Le répertoire n'existe pas: ", config$database_dir)
  }
  
  # Lister les fichiers
  csv_files <- list.files(
    path = config$database_dir, 
    pattern = config$pattern, 
    full.names = TRUE
  )
  
  if (length(csv_files) == 0) {
    stop("Aucun fichier trouvé dans ", config$database_dir)
  }
  
  cat("📂 Fichiers CSV trouvés:", length(csv_files), "\n\n")
  
  # Lire tous les fichiers
  cat("--- LECTURE DES FICHIERS ---\n")
  all_data <- map_df(csv_files, function(file) {
    data <- read.csv(file, sep = ";", stringsAsFactors = FALSE)
    taxon_name <- gsub("Order_(.*)\\.csv", "\\1", basename(file))
    data$Source_file <- basename(file)
    data$Taxon_source <- taxon_name
    cat("  ✓", taxon_name, ":", nrow(data), "séquences\n")
    return(data)
  })
  
  cat("\n--- DONNÉES BRUTES ---\n")
  cat("Total séquences importées:", nrow(all_data), "\n")
  cat("Nombre de colonnes:", ncol(all_data), "\n")
  
  # NETTOYAGE
  cat("\n--- NETTOYAGE DES DONNÉES ---\n")
  
  original_count <- nrow(all_data)
  
  # 1. Supprimer les lignes avec séquences manquantes
  n_before <- nrow(all_data)
  all_data <- all_data %>% 
    filter(!is.na(Sequence) & Sequence != "" & Sequence != "NA")
  n_removed <- n_before - nrow(all_data)
  cat("✓ Séquences manquantes supprimées:", n_removed, "\n")
  
  # 2. Filtrer par longueur minimale
  if (!is.null(config$min_seq_length)) {
    n_before <- nrow(all_data)
    all_data <- all_data %>% 
      filter(Seq_length >= config$min_seq_length)
    n_removed <- n_before - nrow(all_data)
    cat("✓ Séquences < ", config$min_seq_length, "bp supprimées:", n_removed, "\n")
  }
  
  # 3. Filtrer par longueur maximale (optionnel)
  if (!is.null(config$max_seq_length)) {
    n_before <- nrow(all_data)
    all_data <- all_data %>% 
      filter(Seq_length <= config$max_seq_length)
    n_removed <- n_before - nrow(all_data)
    cat("✓ Séquences > ", config$max_seq_length, "bp supprimées:", n_removed, "\n")
  }
  
  # 4. Supprimer les séquences avec trop de bases ambiguës (N)
  if (config$remove_ambiguous) {
    n_before <- nrow(all_data)
    all_data <- all_data %>%
      mutate(n_count = str_count(Sequence, "N"),
             n_percent = (n_count / Seq_length) * 100) %>%
      filter(n_percent < 5) %>%  # Moins de 5% de N
      select(-n_count, -n_percent)
    n_removed <- n_before - nrow(all_data)
    cat("✓ Séquences avec >5% de N supprimées:", n_removed, "\n")
  }
  
  # 5. Supprimer les doublons
  if (config$remove_duplicates) {
    n_before <- nrow(all_data)
    all_data <- all_data %>% 
      distinct(Sequence, .keep_all = TRUE)
    n_removed <- n_before - nrow(all_data)
    cat("✓ Séquences dupliquées supprimées:", n_removed, "\n")
  }
  
  # 6. Supprimer les lignes avec taxonomie incomplète (optionnel)
  n_before <- nrow(all_data)
  all_data <- all_data %>%
    filter(!is.na(Genus) & Genus != "" & Genus != "NA")
  n_removed <- n_before - nrow(all_data)
  if (n_removed > 0) {
    cat("✓ Séquences sans genre identifié supprimées:", n_removed, "\n")
  }
  
  # Résumé du nettoyage
  total_removed <- original_count - nrow(all_data)
  percent_removed <- round((total_removed / original_count) * 100, 1)
  
  cat("\n--- RÉSUMÉ DU NETTOYAGE ---\n")
  cat("Séquences originales:", original_count, "\n")
  cat("Séquences supprimées:", total_removed, "(", percent_removed, "%)\n")
  cat("Séquences conservées:", nrow(all_data), "\n")
  
  return(all_data)
}

#' Générer des statistiques détaillées
#' @param data Dataframe des séquences
#' @return Liste de statistiques
generate_statistics <- function(data) {
  cat("\n")
  cat(rep("=", 60), "\n", sep = "")
  cat("STATISTIQUES DESCRIPTIVES\n")
  cat(rep("=", 60), "\n\n")
  
  # Statistiques générales
  cat("--- STATISTIQUES GÉNÉRALES ---\n")
  cat("Total de séquences:", nrow(data), "\n")
  cat("Nombre de taxa:", n_distinct(data$Taxon_source), "\n")
  cat("Nombre de genres:", n_distinct(data$Genus, na.rm = TRUE), "\n")
  cat("Nombre d'espèces:", n_distinct(data$Species, na.rm = TRUE), "\n")
  
  # Distribution des longueurs
  cat("\n--- LONGUEUR DES SÉQUENCES ---\n")
  cat("Moyenne:", round(mean(data$Seq_length, na.rm = TRUE), 1), "bp\n")
  cat("Médiane:", median(data$Seq_length, na.rm = TRUE), "bp\n")
  cat("Écart-type:", round(sd(data$Seq_length, na.rm = TRUE), 1), "bp\n")
  cat("Min:", min(data$Seq_length, na.rm = TRUE), "bp\n")
  cat("Max:", max(data$Seq_length, na.rm = TRUE), "bp\n")
  
  # Par taxon
  cat("\n--- STATISTIQUES PAR TAXON ---\n")
  by_taxon <- data %>%
    group_by(Taxon_source) %>%
    summarise(
      n_seq = n(),
      n_species = n_distinct(Species, na.rm = TRUE),
      mean_length = round(mean(Seq_length, na.rm = TRUE), 1),
      sd_length = round(sd(Seq_length, na.rm = TRUE), 1),
      min_length = min(Seq_length, na.rm = TRUE),
      max_length = max(Seq_length, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(desc(n_seq))
  
  print(by_taxon)
  
  # Par ordre taxonomique
  if ("Order" %in% names(data)) {
    cat("\n--- PAR ORDRE TAXONOMIQUE ---\n")
    by_order <- data %>%
      filter(!is.na(Order) & Order != "") %>%
      group_by(Order) %>%
      summarise(
        n_seq = n(),
        n_genera = n_distinct(Genus, na.rm = TRUE),
        n_species = n_distinct(Species, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      arrange(desc(n_seq))
    print(by_order)
  }
  
  # Par famille
  if ("Family" %in% names(data)) {
    cat("\n--- TOP 10 FAMILLES ---\n")
    by_family <- data %>%
      filter(!is.na(Family) & Family != "") %>%
      group_by(Family) %>%
      summarise(
        n_seq = n(),
        n_genera = n_distinct(Genus, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      arrange(desc(n_seq)) %>%
      head(10)
    print(by_family)
  }
  
  return(list(
    by_taxon = by_taxon,
    summary = data.frame(
      total_sequences = nrow(data),
      n_taxa = n_distinct(data$Taxon_source),
      n_species = n_distinct(data$Species, na.rm = TRUE),
      mean_length = mean(data$Seq_length, na.rm = TRUE),
      median_length = median(data$Seq_length, na.rm = TRUE)
    )
  ))
}

#' Sauvegarder les résultats
#' @param data Dataframe à sauvegarder
#' @param stats Statistiques
#' @param config Configuration
save_results <- function(data, stats, config) {
  cat("\n")
  cat(rep("=", 60), "\n", sep = "")
  cat("SAUVEGARDE DES RÉSULTATS\n")
  cat(rep("=", 60), "\n\n")
  
  # Créer le répertoire de sortie
  dir.create(config$output_dir, showWarnings = FALSE, recursive = TRUE)
  
  # 1. Sauvegarder le dataframe complet en CSV
  csv_file <- file.path(config$output_dir, "all_sequences_clean.csv")
  write.csv(data, csv_file, row.names = FALSE)
  cat("✓ CSV sauvegardé:", csv_file, "\n")
  cat("  Taille:", file.size(csv_file) / 1024^2, "MB\n")
  
  # 2. Sauvegarder en RDS (format R natif, plus rapide)
  rds_file <- file.path(config$output_dir, "all_sequences_clean.rds")
  saveRDS(data, rds_file)
  cat("✓ RDS sauvegardé:", rds_file, "\n")
  cat("  Taille:", file.size(rds_file) / 1024^2, "MB\n")
  
  # 3. Sauvegarder les statistiques par taxon
  stats_file <- file.path(config$output_dir, "statistics_by_taxon.csv")
  write.csv(stats$by_taxon, stats_file, row.names = FALSE)
  cat("✓ Statistiques sauvegardées:", stats_file, "\n")
  
  # 4. Sauvegarder un résumé général
  summary_file <- file.path(config$output_dir, "summary_statistics.txt")
  sink(summary_file)
  cat("RÉSUMÉ DES SÉQUENCES COI - HELMINTHES\n")
  cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  print(stats$summary)
  sink()
  cat("✓ Résumé sauvegardé:", summary_file, "\n")
  
  cat("\n✓ Tous les fichiers ont été sauvegardés dans:", config$output_dir, "\n")
}

# ============================================================
# SCRIPT PRINCIPAL
# ============================================================

main_clean <- function() {
  
  start_time <- Sys.time()
  
  # 1. Combiner et nettoyer
  all_sequences_clean <- combine_and_clean_bold_data(CLEAN_CONFIG)
  
  # 2. Générer les statistiques
  stats <- generate_statistics(all_sequences_clean)
  
  # 3. Sauvegarder les résultats
  save_results(all_sequences_clean, stats, CLEAN_CONFIG)
  
  # Temps d'exécution
  end_time <- Sys.time()
  duration <- difftime(end_time, start_time, units = "secs")
  
  cat("\n")
  cat(rep("=", 60), "\n", sep = "")
  cat("✓ TRAITEMENT TERMINÉ\n")
  cat(rep("=", 60), "\n")
  cat("Temps d'exécution:", round(duration, 2), "secondes\n\n")
  
  return(invisible(all_sequences_clean))
}

# ============================================================
# EXÉCUTION
# ============================================================

# Lancer le nettoyage et la fusion
all_sequences_clean <- main_clean()

# Le dataframe est maintenant disponible dans l'environnement
cat("\n💾 Le dataframe 'all_sequences_clean' est prêt à l'emploi\n")









# Voir un aperçu
head(all_sequences_clean)
View(all_sequences_clean)

# Dimensions
dim(all_sequences_clean)

# Structure
str(all_sequences_clean)

# Filtrer par taxon
trichuris_seq <- all_sequences_clean %>% 
  filter(Taxon_source == "Trichuris")

# Filtrer par longueur
long_seq <- all_sequences_clean %>% 
  filter(Seq_length > 600)

# Compter par espèce
species_counts <- all_sequences_clean %>% 
  count(Species, sort = TRUE)

# Exporter un sous-ensemble
write.csv(
  filter(all_sequences_clean, Genus == "Syphacia"),
  "syphacia_sequences.csv",
  row.names = FALSE
)
