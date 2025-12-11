# ============================================================
# SCRIPT : Téléchargement de séquences COI depuis BOLD
# Auteur : Jean-François
# Description : Récupère les séquences COI de helminthes depuis 
#               la base de données BOLD Systems
# ============================================================

# ============================================================
# 1. CHARGEMENT DES PACKAGES
# ============================================================
library(anyLib)
anyLib(c("bold", "dbplyr", "tidyverse"))

# ============================================================
# 2. CONFIGURATION
# ============================================================

# Paramètres du script
CONFIG <- list(
  output_dir = file.path(getwd(), "helmynthes_COI", "database"),
  log_file = file.path(getwd(), "helmynthes_COI", "download_log.txt"),
  sleep_time = 1,  # Délai entre les requêtes (secondes)
  sep = ";",
  dec = "."
)

# Liste des taxa à télécharger
TAXA_LIST <- c(
  "Moniliformis", "Gongylonema", "Aspiculuris", "Syphacia",
  "Syphatineria", "Oxynema", "Subulura", "Physaloptera",
  "Pseudophysaloptera", "Pterygodermatites", "Mastophorus",
  "Protospirura", "Heterakis", "Heligmonina", "Neoheligmonella",
  "Heligmonella", "Trichostrongylus", "Nippostrongylus",
  "Heligmosomoides", "Capillaria", "Anatrichosoma", "Trichuris",
  "Mathevotaenia", "Skrjabinotaenia", "Raillietina", "Hymenolepis"
)

# Colonnes à supprimer de BOLD
COLS_TO_REMOVE <- c(
  "recordID", "catalognum", "fieldnum", "institution_storing",
  "collection_code", "bin_uri", "phylum_taxID", "class_taxID",
  "order_taxID", "family_taxID", "subfamily_taxID", "subfamily_name",
  "genus_taxID", "subspecies_taxID", "subspecies_name",
  "identification_provided_by", "identification_method",
  "identification_reference", "tax_note", "voucher_status",
  "tissue_type", "collection_event_id", "collectors",
  "collectiondate_start", "collectiondate_end", "collectiontime",
  "collection_note", "site_code", "sampling_protocol", "lifestage",
  "sex", "reproduction", "habitat", "associated_specimens",
  "associated_taxa", "extrainfo", "notes", "lat", "lon", "coord_source",
  "coord_accuracy", "elev", "depth", "elev_accuracy", "depth_accuracy",
  "country", "province_state", "region", "sector", "exactsite",
  "image_ids", "image_urls", "media_descriptors", "captions",
  "copyright_holders", "copyright_years", "copyright_licenses",
  "copyright_institutions", "photographers", "sequenceID",
  "trace_ids", "trace_names", "trace_links", "run_dates",
  "sequencing_centers", "directions", "seq_primers", "marker_codes",
  "genbank_accession"
)

# Colonnes requises pour le traitement
REQUIRED_COLS <- c("processid", "sampleid", "nucleotides", "species_taxID", "markercode")

# ============================================================
# 3. FONCTIONS
# ============================================================

#' Créer les répertoires nécessaires
#' @param config Liste de configuration
setup_directories <- function(config) {
  dir.create(config$output_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(dirname(config$log_file), showWarnings = FALSE, recursive = TRUE)
  cat("✓ Répertoire de sortie:", config$output_dir, "\n")
}

#' Logger un message dans un fichier
#' @param message Message à logger
#' @param log_file Chemin du fichier de log
log_message <- function(message, log_file) {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  log_entry <- paste0("[", timestamp, "] ", message, "\n")
  cat(log_entry, file = log_file, append = TRUE)
}

#' Télécharger les données depuis BOLD
#' @param taxon Nom du taxon
#' @return Dataframe avec les données ou NULL
download_bold_data <- function(taxon) {
  tryCatch({
    data <- bold_seqspec(
      taxon = taxon,
      marker = "COI",
      format = "tsv",
      sepfasta = FALSE
    )
    return(data)
  }, error = function(e) {
    warning("Erreur lors du téléchargement de ", taxon, ": ", conditionMessage(e))
    return(NULL)
  })
}

#' Valider que les colonnes requises sont présentes
#' @param data Dataframe à valider
#' @param required_cols Vecteur des colonnes requises
#' @return Liste avec status (TRUE/FALSE) et missing_cols
validate_columns <- function(data, required_cols) {
  missing <- setdiff(required_cols, names(data))
  list(
    valid = length(missing) == 0,
    missing_cols = missing,
    available_cols = names(data)
  )
}

#' Nettoyer et transformer les données BOLD
#' @param data Dataframe brut de BOLD
#' @param cols_to_remove Colonnes à supprimer
#' @return Dataframe nettoyé
clean_bold_data <- function(data, cols_to_remove) {
  data %>%
    select(-any_of(cols_to_remove)) %>%
    mutate(
      Provenance = "BOLD",
      Molecular_data = paste0(sampleid, "_", markercode),
      Seq_length = nchar(nucleotides)
    ) %>%
    select(-any_of("markercode")) %>%
    rename(
      Specimen_code = processid,
      Specimen_ID = sampleid,
      Class = class_name,
      Phylum = phylum_name,
      Order = order_name,
      Family = family_name,
      Genus = genus_name,
      Species = species_name,
      Sequence = nucleotides,
      Taxon_name_id = species_taxID
    )
}

#' Sauvegarder les données dans un fichier CSV
#' @param data Dataframe à sauvegarder
#' @param taxon Nom du taxon
#' @param output_dir Répertoire de sortie
#' @param sep Séparateur
#' @param dec Décimal
#' @return Chemin du fichier créé
save_data <- function(data, taxon, output_dir, sep = ";", dec = ".") {
  filename <- file.path(output_dir, paste0("Order_", taxon, ".csv"))
  write.table(
    data,
    file = filename,
    sep = sep,
    na = "NA",
    dec = dec,
    row.names = FALSE,
    col.names = TRUE
  )
  return(filename)
}

#' Traiter un taxon complet
#' @param taxon Nom du taxon
#' @param config Configuration
#' @param cols_to_remove Colonnes à supprimer
#' @param required_cols Colonnes requises
#' @return Liste avec status et info
process_taxon <- function(taxon, config, cols_to_remove, required_cols) {
  cat("\n=== Traitement de:", taxon, "===\n")
  log_message(paste("Début traitement:", taxon), config$log_file)
  
  result <- list(
    taxon = taxon,
    status = "failed",
    n_sequences = 0,
    message = "",
    filename = NA_character_
  )
  
  # Téléchargement
  raw_data <- download_bold_data(taxon)
  
  if (is.null(raw_data)) {
    result$message <- "Erreur de téléchargement"
    cat("✗ Erreur de téléchargement\n")
    log_message(paste("ERREUR:", taxon, "- échec téléchargement"), config$log_file)
    return(result)
  }
  
  # Vérification données vides
  if (length(raw_data) == 0 || nrow(as.data.frame(raw_data)) == 0) {
    result$message <- "Aucune donnée disponible"
    cat("⚠️  Aucune donnée disponible\n")
    log_message(paste("WARNING:", taxon, "- aucune donnée"), config$log_file)
    return(result)
  }
  
  # Conversion en dataframe
  data <- as.data.frame(raw_data)
  result$n_sequences <- nrow(data)
  cat("✓", nrow(data), "séquences trouvées\n")
  
  # Validation des colonnes
  validation <- validate_columns(data, required_cols)
  if (!validation$valid) {
    result$message <- paste("Colonnes manquantes:", 
                            paste(validation$missing_cols, collapse = ", "))
    cat("⚠️  Colonnes manquantes:", paste(validation$missing_cols, collapse = ", "), "\n")
    cat("   Colonnes disponibles:", paste(head(validation$available_cols, 10), collapse = ", "), "...\n")
    log_message(paste("WARNING:", taxon, "- colonnes manquantes"), config$log_file)
    return(result)
  }
  
  # Nettoyage
  tryCatch({
    cleaned_data <- clean_bold_data(data, cols_to_remove)
    
    # Sauvegarde
    filename <- save_data(cleaned_data, taxon, config$output_dir, 
                          config$sep, config$dec)
    
    result$status <- "success"
    result$filename <- filename
    result$message <- "Succès"
    
    cat("✓ Fichier sauvegardé:", basename(filename), "\n")
    log_message(paste("SUCCÈS:", taxon, "-", nrow(cleaned_data), "séquences"), 
                config$log_file)
    
  }, error = function(e) {
    result$message <- paste("Erreur traitement:", conditionMessage(e))
    cat("✗ Erreur:", conditionMessage(e), "\n")
    log_message(paste("ERREUR:", taxon, "-", conditionMessage(e)), 
                config$log_file)
  })
  
  return(result)
}

#' Générer un résumé des résultats
#' @param results Liste des résultats
#' @param config Configuration
generate_summary <- function(results, config) {
  cat("\n", rep("=", 60), "\n", sep = "")
  cat("RÉSUMÉ FINAL\n")
  cat(rep("=", 60), "\n", sep = "")
  
  success <- results[sapply(results, function(x) x$status == "success")]
  failed <- results[sapply(results, function(x) x$status == "failed")]
  
  cat("\n✓ Taxa réussis:", length(success), "/", length(results), "\n")
  if (length(success) > 0) {
    total_seq <- sum(sapply(success, function(x) x$n_sequences))
    cat("  Total séquences:", total_seq, "\n")
    cat("  Lista:\n")
    for (r in success) {
      cat("    -", r$taxon, ":", r$n_sequences, "séquences\n")
    }
  }
  
  cat("\n✗ Taxa échoués:", length(failed), "\n")
  if (length(failed) > 0) {
    for (r in failed) {
      cat("    -", r$taxon, ":", r$message, "\n")
    }
  }
  
  cat("\n📁 Fichiers sauvegardés dans:", config$output_dir, "\n")
  cat("📝 Log détaillé dans:", config$log_file, "\n")
  
  # Sauvegarder le résumé - VERSION CORRIGÉE
  summary_file <- file.path(dirname(config$log_file), "summary.csv")
  
  # Créer un dataframe proprement avec toutes les colonnes
  summary_df <- data.frame(
    taxon = sapply(results, function(x) x$taxon),
    status = sapply(results, function(x) x$status),
    n_sequences = sapply(results, function(x) x$n_sequences),
    message = sapply(results, function(x) x$message),
    filename = sapply(results, function(x) {
      if (is.null(x$filename) || is.na(x$filename)) {
        return(NA_character_)
      } else {
        return(as.character(x$filename))
      }
    }),
    stringsAsFactors = FALSE
  )
  
  write.csv(summary_df, summary_file, row.names = FALSE)
  cat("📊 Résumé CSV:", summary_file, "\n")
}

# ============================================================
# 4. SCRIPT PRINCIPAL
# ============================================================

main <- function() {
  cat("\n")
  cat(rep("=", 60), "\n", sep = "")
  cat("TÉLÉCHARGEMENT SÉQUENCES COI DEPUIS BOLD\n")
  cat(rep("=", 60), "\n", sep = "")
  cat("Début:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")
  
  # Initialisation
  setup_directories(CONFIG)
  log_message("=== DÉBUT DU TÉLÉCHARGEMENT ===", CONFIG$log_file)
  log_message(paste("Nombre de taxa:", length(TAXA_LIST)), CONFIG$log_file)
  
  # Traitement de chaque taxon
  results <- list()
  for (i in seq_along(TAXA_LIST)) {
    taxon <- TAXA_LIST[i]
    
    results[[i]] <- process_taxon(
      taxon = taxon,
      config = CONFIG,
      cols_to_remove = COLS_TO_REMOVE,
      required_cols = REQUIRED_COLS
    )
    
    # Délai entre requêtes
    if (i < length(TAXA_LIST)) {
      Sys.sleep(CONFIG$sleep_time)
    }
  }
  
  # Résumé
  generate_summary(results, CONFIG)
  
  cat("\nFin:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
  log_message("=== FIN DU TÉLÉCHARGEMENT ===", CONFIG$log_file)
  
  return(invisible(results))
}

# ============================================================
# 5. EXÉCUTION
# ============================================================

# Lancer le script
results <- main()
