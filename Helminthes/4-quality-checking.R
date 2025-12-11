# ============================================================
# VÉRIFICATION COMPLÈTE DU FASTA (SANS BIOSTRINGS)
# ============================================================

library(tidyverse)

# Chemin vers votre fichier
fasta_file <- file.path(getwd(), "helmynthes_COI", "all_sequences.fasta")

# ============================================================
# ANALYSE RAPIDE
# ============================================================

cat("\n")
cat(rep("=", 60), "\n", sep = "")
cat("VÉRIFICATION DU FICHIER FASTA\n")
cat(rep("=", 60), "\n\n")

# Lire toutes les lignes
lines <- readLines(fasta_file)

# Identifier les en-têtes
header_indices <- grep("^>", lines)
n_sequences <- length(header_indices)
headers <- lines[header_indices]

cat("📄 Fichier:", basename(fasta_file), "\n")
cat("📊 Nombre de séquences:", n_sequences, "\n")
cat("📏 Taille du fichier:", round(file.size(fasta_file) / 1024^2, 2), "MB\n")

# Vérifier les doublons
n_duplicates <- sum(duplicated(headers))
if (n_duplicates > 0) {
  cat("⚠️  En-têtes dupliqués:", n_duplicates, "\n")
} else {
  cat("✓ Tous les en-têtes sont uniques\n")
}

# Vérifier les espaces
n_spaces <- sum(grepl(" ", headers))
if (n_spaces > 0) {
  cat("⚠️  En-têtes avec espaces:", n_spaces, "\n")
  cat("   Exemples:\n")
  print(head(headers[grepl(" ", headers)], 3))
} else {
  cat("✓ Aucun espace dans les en-têtes\n")
}

# Vérifier le séparateur |
n_pipes <- sum(grepl("\\|", headers))
cat("✓ En-têtes avec séparateur '|':", n_pipes, "/", n_sequences, "\n")

# Calculer longueurs de séquences
cat("\n--- LONGUEURS DES SÉQUENCES ---\n")
seq_lengths <- numeric(n_sequences)
for (i in 1:n_sequences) {
  start <- header_indices[i] + 1
  end <- ifelse(i < n_sequences, header_indices[i + 1] - 1, length(lines))
  seq_lines <- lines[start:end]
  seq_lengths[i] <- sum(nchar(seq_lines))
}

cat("Moyenne:", round(mean(seq_lengths), 1), "bp\n")
cat("Médiane:", median(seq_lengths), "bp\n")
cat("Min:", min(seq_lengths), "bp\n")
cat("Max:", max(seq_lengths), "bp\n")

# Aperçu des premiers en-têtes
cat("\n--- APERÇU DES EN-TÊTES (10 premiers) ---\n")
for (i in 1:min(10, length(headers))) {
  cat(sprintf("%2d: %s\n", i, headers[i]))
}

# Vérifier structure taxonomique
if (any(grepl("\\|", headers))) {
  cat("\n--- STRUCTURE TAXONOMIQUE ---\n")
  # Analyser le premier en-tête
  first_header <- gsub("^>", "", headers[1])
  taxonomy <- strsplit(first_header, "\\|")[[1]]
  
  cat("Exemple de parsing:\n")
  cat("  Specimen ID:", taxonomy[1], "\n")
  if (length(taxonomy) > 1) {
    tax_levels <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
    for (i in 2:min(length(taxonomy), 7)) {
      cat(sprintf("  %-12s: %s\n", tax_levels[i-1], taxonomy[i]))
    }
  }
  
  # Compter les niveaux
  n_levels <- sapply(strsplit(gsub("^>", "", headers), "\\|"), length)
  cat("\nDistribution des niveaux taxonomiques:\n")
  print(table(n_levels))
}

# Vérifier les caractères dans les séquences (échantillon)
cat("\n--- VÉRIFICATION DES SÉQUENCES (100 premières) ---\n")
n_to_check <- min(100, n_sequences)
invalid_count <- 0

for (i in 1:n_to_check) {
  start <- header_indices[i] + 1
  end <- ifelse(i < n_sequences, header_indices[i + 1] - 1, length(lines))
  sequence <- paste(lines[start:end], collapse = "")
  
  # Vérifier caractères invalides
  if (grepl("[^ATCGNatcgn]", sequence)) {
    invalid_count <- invalid_count + 1
    if (invalid_count <= 3) {
      invalid_chars <- unique(strsplit(gsub("[ATCGNatcgn]", "", sequence), "")[[1]])
      cat("⚠️  Séquence", i, "- caractères invalides:", 
          paste(invalid_chars, collapse = ", "), "\n")
    }
  }
}

if (invalid_count == 0) {
  cat("✓ Toutes les séquences vérifiées sont valides (ATCGN uniquement)\n")
} else {
  cat("⚠️  ", invalid_count, "séquences avec caractères invalides sur", n_to_check, "vérifiées\n")
}

cat("\n")
cat(rep("=", 60), "\n", sep = "")
cat("✓ VÉRIFICATION TERMINÉE\n")
cat(rep("=", 60), "\n")

