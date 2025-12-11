# ============================================================
# APPLICATION SHINY : Import de séquences COI depuis BOLD
# Basé sur les scripts de Jean-François
# ============================================================

library(shiny)
library(shinydashboard)
library(DT)
library(shinyWidgets)
library(shinyjs)
library(bold)
library(tidyverse)
library(waiter)

# ============================================================
# CONFIGURATION PAR DÉFAUT
# ============================================================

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

REQUIRED_COLS <- c("processid", "sampleid", "nucleotides", "species_taxID", "markercode")

# ============================================================
# FONCTIONS UTILITAIRES
# ============================================================

download_bold_data <- function(taxon, marker = "COI") {
  tryCatch({
    data <- bold_seqspec(
      taxon = taxon,
      marker = marker,
      format = "tsv",
      sepfasta = FALSE
    )
    return(data)
  }, error = function(e) {
    return(NULL)
  })
}

validate_columns <- function(data, required_cols) {
  missing <- setdiff(required_cols, names(data))
  list(
    valid = length(missing) == 0,
    missing_cols = missing,
    available_cols = names(data)
  )
}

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

apply_quality_filters <- function(data, min_length, max_length, 
                                  remove_ambiguous, max_n_percent,
                                  remove_duplicates, require_genus) {
  original_count <- nrow(data)
  filter_log <- list()
  
  # Séquences manquantes
  n_before <- nrow(data)
  data <- data %>% 
    filter(!is.na(Sequence) & Sequence != "" & Sequence != "NA")
  filter_log$missing <- n_before - nrow(data)
  
  # Longueur minimale
  if (!is.null(min_length) && min_length > 0) {
    n_before <- nrow(data)
    data <- data %>% filter(Seq_length >= min_length)
    filter_log$too_short <- n_before - nrow(data)
  }
  
  # Longueur maximale
  if (!is.null(max_length) && max_length > 0) {
    n_before <- nrow(data)
    data <- data %>% filter(Seq_length <= max_length)
    filter_log$too_long <- n_before - nrow(data)
  }
  
  # Bases ambiguës
  if (remove_ambiguous) {
    n_before <- nrow(data)
    data <- data %>%
      mutate(n_count = str_count(Sequence, "N"),
             n_percent = (n_count / Seq_length) * 100) %>%
      filter(n_percent < max_n_percent) %>%
      select(-n_count, -n_percent)
    filter_log$ambiguous <- n_before - nrow(data)
  }
  
  # Doublons
  if (remove_duplicates) {
    n_before <- nrow(data)
    data <- data %>% distinct(Sequence, .keep_all = TRUE)
    filter_log$duplicates <- n_before - nrow(data)
  }
  
  # Genre requis
  if (require_genus) {
    n_before <- nrow(data)
    data <- data %>%
      filter(!is.na(Genus) & Genus != "" & Genus != "NA")
    filter_log$no_genus <- n_before - nrow(data)
  }
  
  filter_log$total_removed <- original_count - nrow(data)
  filter_log$final_count <- nrow(data)
  
  list(data = data, log = filter_log)
}

# ============================================================
# UI
# ============================================================

ui <- dashboardPage(
  skin = "blue",
  
  dashboardHeader(
    title = "BOLD Import Tool",
    titleWidth = 250
  ),
  
  dashboardSidebar(
    width = 250,
    sidebarMenu(
      id = "tabs",
      menuItem("1. Taxa", tabName = "taxa", icon = icon("list")),
      menuItem("2. Configuration", tabName = "config", icon = icon("cog")),
      menuItem("3. Import", tabName = "import", icon = icon("download")),
      menuItem("4. Résultats", tabName = "results", icon = icon("table")),
      menuItem("5. Export", tabName = "export", icon = icon("file-export"))
    ),
    hr(),
    div(style = "padding: 10px;",
        h5("Statut actuel"),
        verbatimTextOutput("status_text", placeholder = TRUE)
    )
  ),
  
  dashboardBody(
    useShinyjs(),
    useWaiter(),
    
    tags$head(
      tags$style(HTML("
        .content-wrapper { background-color: #f4f6f9; }
        .box { border-radius: 8px; }
        .taxa-checkbox { margin: 5px 0; }
        .log-output { 
          background-color: #1e1e1e; 
          color: #00ff00; 
          font-family: 'Consolas', monospace;
          padding: 10px;
          border-radius: 5px;
          max-height: 400px;
          overflow-y: auto;
        }
        .stat-box {
          background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
          color: white;
          padding: 20px;
          border-radius: 10px;
          text-align: center;
          margin: 10px 0;
        }
        .stat-box h3 { margin: 0; font-size: 2em; }
        .stat-box p { margin: 5px 0 0 0; opacity: 0.8; }
      "))
    ),
    
    tabItems(
      # --- TAB 1: TAXA ---
      tabItem(
        tabName = "taxa",
        fluidRow(
          box(
            title = "Charger la liste de taxons",
            status = "primary",
            solidHeader = TRUE,
            width = 6,
            fileInput("taxa_file", "Fichier de taxons (txt ou csv)",
                      accept = c(".txt", ".csv"),
                      placeholder = "Sélectionner un fichier..."),
            helpText("Format attendu: un taxon par ligne, ou CSV avec colonne 'taxon'"),
            hr(),
            h4("Ou saisie manuelle:"),
            textAreaInput("taxa_manual", "Liste de taxons (un par ligne)", 
                          rows = 5,
                          placeholder = "Moniliformis\nGongylonema\nAspiculuris\n..."),
            actionButton("load_manual", "Charger la liste manuelle", 
                         class = "btn-info", icon = icon("plus"))
          ),
          
          box(
            title = "Sélection des taxons à importer",
            status = "success",
            solidHeader = TRUE,
            width = 6,
            div(
              actionButton("select_all", "Tout sélectionner", class = "btn-sm"),
              actionButton("deselect_all", "Tout désélectionner", class = "btn-sm"),
              actionButton("invert_selection", "Inverser", class = "btn-sm")
            ),
            hr(),
            div(style = "max-height: 400px; overflow-y: auto;",
                uiOutput("taxa_checkboxes")
            ),
            hr(),
            verbatimTextOutput("taxa_summary")
          )
        )
      ),
      
      # --- TAB 2: CONFIGURATION ---
      tabItem(
        tabName = "config",
        fluidRow(
          box(
            title = "Paramètres d'import BOLD",
            status = "primary",
            solidHeader = TRUE,
            width = 6,
            selectInput("marker", "Marqueur génétique",
                        choices = c("COI-5P" = "COI", "ITS" = "ITS", 
                                    "rbcL" = "rbcL", "matK" = "matK"),
                        selected = "COI"),
            sliderInput("sleep_time", "Délai entre requêtes (sec)",
                        min = 0.5, max = 5, value = 1, step = 0.5),
            helpText("Un délai plus long réduit le risque de blocage par BOLD")
          ),
          
          box(
            title = "Filtres de qualité",
            status = "warning",
            solidHeader = TRUE,
            width = 6,
            sliderInput("min_length", "Longueur minimale (bp)",
                        min = 0, max = 500, value = 200, step = 10),
            sliderInput("max_length", "Longueur maximale (bp)",
                        min = 500, max = 2000, value = 1000, step = 50),
            hr(),
            checkboxInput("remove_ambiguous", "Supprimer séquences avec bases ambiguës", TRUE),
            conditionalPanel(
              condition = "input.remove_ambiguous == true",
              sliderInput("max_n_percent", "Pourcentage max de N autorisé",
                          min = 1, max = 20, value = 5, step = 1)
            ),
            checkboxInput("remove_duplicates", "Supprimer les séquences dupliquées", TRUE),
            checkboxInput("require_genus", "Exiger une identification au genre", TRUE)
          )
        ),
        
        fluidRow(
          box(
            title = "Colonnes à conserver",
            status = "info",
            solidHeader = TRUE,
            width = 12,
            collapsible = TRUE,
            collapsed = TRUE,
            helpText("Les colonnes suivantes seront conservées après nettoyage:"),
            verbatimTextOutput("columns_info")
          )
        )
      ),
      
      # --- TAB 3: IMPORT ---
      tabItem(
        tabName = "import",
        fluidRow(
          box(
            title = "Lancement de l'import",
            status = "primary",
            solidHeader = TRUE,
            width = 12,
            fluidRow(
              column(4,
                     actionButton("start_import", "Démarrer l'import", 
                                  class = "btn-lg btn-success", 
                                  icon = icon("play"),
                                  style = "width: 100%; height: 60px; font-size: 18px;")
              ),
              column(4,
                     actionButton("stop_import", "Arrêter", 
                                  class = "btn-lg btn-danger", 
                                  icon = icon("stop"),
                                  style = "width: 100%; height: 60px; font-size: 18px;")
              ),
              column(4,
                     actionButton("reset_import", "Réinitialiser", 
                                  class = "btn-lg btn-warning", 
                                  icon = icon("refresh"),
                                  style = "width: 100%; height: 60px; font-size: 18px;")
              )
            )
          )
        ),
        
        fluidRow(
          box(
            title = "Progression",
            status = "info",
            solidHeader = TRUE,
            width = 12,
            progressBar(id = "import_progress", value = 0, 
                        status = "primary", display_pct = TRUE),
            verbatimTextOutput("current_taxon"),
            hr(),
            h4("Journal d'import"),
            div(class = "log-output",
                verbatimTextOutput("import_log")
            )
          )
        ),
        
        fluidRow(
          box(
            title = "Résumé en temps réel",
            status = "success",
            solidHeader = TRUE,
            width = 12,
            DTOutput("progress_table")
          )
        )
      ),
      
      # --- TAB 4: RÉSULTATS ---
      tabItem(
        tabName = "results",
        fluidRow(
          valueBoxOutput("total_sequences", width = 3),
          valueBoxOutput("total_taxa", width = 3),
          valueBoxOutput("total_species", width = 3),
          valueBoxOutput("avg_length", width = 3)
        ),
        
        fluidRow(
          box(
            title = "Filtres de visualisation",
            status = "primary",
            solidHeader = TRUE,
            width = 12,
            collapsible = TRUE,
            fluidRow(
              column(3,
                     selectInput("filter_taxon", "Filtrer par taxon source",
                                 choices = c("Tous" = ""), 
                                 multiple = TRUE)
              ),
              column(3,
                     selectInput("filter_family", "Filtrer par famille",
                                 choices = c("Toutes" = ""),
                                 multiple = TRUE)
              ),
              column(3,
                     sliderInput("filter_length", "Longueur des séquences",
                                 min = 0, max = 2000, value = c(0, 2000))
              ),
              column(3,
                     actionButton("apply_filters", "Appliquer les filtres",
                                  class = "btn-primary", icon = icon("filter"),
                                  style = "margin-top: 25px;")
              )
            )
          )
        ),
        
        fluidRow(
          box(
            title = "Table des séquences",
            status = "success",
            solidHeader = TRUE,
            width = 12,
            DTOutput("results_table")
          )
        ),
        
        fluidRow(
          box(
            title = "Statistiques par taxon",
            status = "info",
            solidHeader = TRUE,
            width = 6,
            DTOutput("stats_by_taxon")
          ),
          box(
            title = "Distribution des longueurs",
            status = "info",
            solidHeader = TRUE,
            width = 6,
            plotOutput("length_histogram")
          )
        )
      ),
      
      # --- TAB 5: EXPORT ---
      tabItem(
        tabName = "export",
        fluidRow(
          box(
            title = "Options d'export",
            status = "warning",
            solidHeader = TRUE,
            width = 12,
            fluidRow(
              column(6,
                     radioButtons("export_scope", "Données à exporter:",
                                  choices = c("Données filtrées (selon filtres Résultats)" = "filtered",
                                              "Toutes les données importées" = "all"),
                                  selected = "filtered",
                                  inline = TRUE)
              ),
              column(6,
                     div(style = "padding: 10px; background-color: #f8f9fa; border-radius: 5px;",
                         uiOutput("export_scope_info")
                     )
              )
            )
          )
        ),
        
        fluidRow(
          box(
            title = "Export des données",
            status = "primary",
            solidHeader = TRUE,
            width = 6,
            h4("Format CSV"),
            downloadButton("download_csv", "Télécharger CSV", class = "btn-success btn-lg"),
            hr(),
            h4("Format RDS (R)"),
            downloadButton("download_rds", "Télécharger RDS", class = "btn-info btn-lg"),
            hr(),
            h4("Format FASTA"),
            downloadButton("download_fasta", "Télécharger FASTA", class = "btn-warning btn-lg")
          ),
          
          box(
            title = "Export des statistiques",
            status = "success",
            solidHeader = TRUE,
            width = 6,
            h4("Résumé d'import"),
            downloadButton("download_summary", "Télécharger le résumé", class = "btn-primary btn-lg"),
            hr(),
            h4("Statistiques par taxon"),
            downloadButton("download_stats", "Télécharger les statistiques", class = "btn-info btn-lg")
          )
        ),
        
        fluidRow(
          box(
            title = "Rappel des filtres actifs",
            status = "info",
            solidHeader = TRUE,
            width = 6,
            uiOutput("active_filters_summary")
          ),
          box(
            title = "Aperçu de l'export",
            status = "info",
            solidHeader = TRUE,
            width = 6,
            verbatimTextOutput("export_preview")
          )
        )
      )
    )
  )
)

# ============================================================
# SERVER
# ============================================================

server <- function(input, output, session) {
  
  # --- REACTIVE VALUES ---
  rv <- reactiveValues(
    taxa_list = character(0),
    selected_taxa = character(0),
    import_results = list(),
    all_data = NULL,
    filtered_data = NULL,
    import_log = character(0),
    is_importing = FALSE,
    stop_requested = FALSE,
    progress_data = data.frame(
      Taxon = character(0),
      Status = character(0),
      Sequences = integer(0),
      Message = character(0),
      stringsAsFactors = FALSE
    )
  )
  
  # --- CHARGEMENT DES TAXA ---
  observeEvent(input$taxa_file, {
    req(input$taxa_file)
    
    file_ext <- tools::file_ext(input$taxa_file$name)
    
    if (file_ext == "csv") {
      data <- read.csv(input$taxa_file$datapath, stringsAsFactors = FALSE)
      if ("taxon" %in% tolower(names(data))) {
        col_name <- names(data)[tolower(names(data)) == "taxon"][1]
        taxa <- unique(trimws(data[[col_name]]))
      } else {
        taxa <- unique(trimws(data[[1]]))
      }
    } else {
      taxa <- unique(trimws(readLines(input$taxa_file$datapath)))
    }
    
    taxa <- taxa[taxa != "" & !is.na(taxa)]
    rv$taxa_list <- taxa
    rv$selected_taxa <- taxa
    
    showNotification(paste(length(taxa), "taxons chargés"), type = "message")
  })
  
  observeEvent(input$load_manual, {
    req(input$taxa_manual)
    taxa <- unique(trimws(unlist(strsplit(input$taxa_manual, "\n"))))
    taxa <- taxa[taxa != "" & !is.na(taxa)]
    
    if (length(taxa) > 0) {
      rv$taxa_list <- taxa
      rv$selected_taxa <- taxa
      showNotification(paste(length(taxa), "taxons chargés"), type = "message")
    }
  })
  
  # --- CHECKBOXES DES TAXA ---
  output$taxa_checkboxes <- renderUI({
    req(length(rv$taxa_list) > 0)
    
    checkboxGroupInput("taxa_selection", NULL,
                       choices = rv$taxa_list,
                       selected = rv$selected_taxa)
  })
  
  observeEvent(input$taxa_selection, {
    rv$selected_taxa <- input$taxa_selection
  }, ignoreNULL = FALSE)
  
  observeEvent(input$select_all, {
    updateCheckboxGroupInput(session, "taxa_selection", selected = rv$taxa_list)
    rv$selected_taxa <- rv$taxa_list
  })
  
  observeEvent(input$deselect_all, {
    updateCheckboxGroupInput(session, "taxa_selection", selected = character(0))
    rv$selected_taxa <- character(0)
  })
  
  observeEvent(input$invert_selection, {
    current <- rv$selected_taxa
    new_selection <- setdiff(rv$taxa_list, current)
    updateCheckboxGroupInput(session, "taxa_selection", selected = new_selection)
    rv$selected_taxa <- new_selection
  })
  
  output$taxa_summary <- renderText({
    paste0("Taxons sélectionnés: ", length(rv$selected_taxa), " / ", length(rv$taxa_list))
  })
  
  # --- STATUS ---
  output$status_text <- renderText({
    n_taxa <- length(rv$selected_taxa)
    n_seq <- if (!is.null(rv$all_data)) nrow(rv$all_data) else 0
    
    paste0(
      "Taxa: ", n_taxa, "\n",
      "Séquences: ", n_seq, "\n",
      "Import: ", ifelse(rv$is_importing, "En cours...", "Prêt")
    )
  })
  
  output$columns_info <- renderText({
    paste0(
      "Colonnes conservées après import:\n",
      "- Specimen_code (processid)\n",
      "- Specimen_ID (sampleid)\n",
      "- Phylum, Class, Order, Family, Genus, Species\n",
      "- Sequence (nucleotides)\n",
      "- Seq_length\n",
      "- Taxon_name_id (species_taxID)\n",
      "- Provenance\n",
      "- Molecular_data"
    )
  })
  
  # --- IMPORT ---
  observeEvent(input$start_import, {
    req(length(rv$selected_taxa) > 0)
    
    rv$is_importing <- TRUE
    rv$stop_requested <- FALSE
    rv$import_log <- character(0)
    rv$progress_data <- data.frame(
      Taxon = character(0),
      Status = character(0),
      Sequences = integer(0),
      Message = character(0),
      stringsAsFactors = FALSE
    )
    rv$all_data <- NULL
    
    taxa <- rv$selected_taxa
    n_taxa <- length(taxa)
    all_results <- list()
    
    add_log <- function(msg) {
      timestamp <- format(Sys.time(), "%H:%M:%S")
      rv$import_log <- c(rv$import_log, paste0("[", timestamp, "] ", msg))
    }
    
    add_log(paste("=== DÉBUT DE L'IMPORT ==="))
    add_log(paste("Nombre de taxons:", n_taxa))
    add_log(paste("Marqueur:", input$marker))
    
    withProgress(message = "Import en cours...", value = 0, {
      for (i in seq_along(taxa)) {
        if (rv$stop_requested) {
          add_log(">>> IMPORT ARRÊTÉ PAR L'UTILISATEUR <<<")
          break
        }
        
        taxon <- taxa[i]
        
        updateProgressBar(session, "import_progress", 
                          value = round((i-1) / n_taxa * 100))
        
        add_log(paste("Téléchargement:", taxon, "..."))
        
        incProgress(1/n_taxa, detail = paste("Taxon:", taxon))
        
        # Téléchargement
        raw_data <- download_bold_data(taxon, input$marker)
        
        result <- list(
          taxon = taxon,
          status = "failed",
          n_sequences = 0,
          message = ""
        )
        
        if (is.null(raw_data)) {
          result$message <- "Erreur de téléchargement"
          add_log(paste("  ✗ Erreur de téléchargement pour", taxon))
        } else if (length(raw_data) == 0 || nrow(as.data.frame(raw_data)) == 0) {
          result$message <- "Aucune donnée"
          add_log(paste("  ⚠ Aucune donnée pour", taxon))
        } else {
          data <- as.data.frame(raw_data)
          
          validation <- validate_columns(data, REQUIRED_COLS)
          
          if (!validation$valid) {
            result$message <- paste("Colonnes manquantes:", 
                                    paste(validation$missing_cols, collapse = ", "))
            add_log(paste("  ⚠ Colonnes manquantes pour", taxon))
          } else {
            tryCatch({
              cleaned_data <- clean_bold_data(data, COLS_TO_REMOVE)
              cleaned_data$Taxon_source <- taxon
              
              result$status <- "success"
              result$n_sequences <- nrow(cleaned_data)
              result$message <- "OK"
              result$data <- cleaned_data
              
              add_log(paste("  ✓", taxon, ":", nrow(cleaned_data), "séquences"))
              
            }, error = function(e) {
              result$message <- paste("Erreur:", conditionMessage(e))
              add_log(paste("  ✗ Erreur traitement:", taxon))
            })
          }
        }
        
        all_results[[i]] <- result
        
        # Mise à jour de la table de progression
        rv$progress_data <- rbind(rv$progress_data, data.frame(
          Taxon = result$taxon,
          Status = ifelse(result$status == "success", "✓", "✗"),
          Sequences = result$n_sequences,
          Message = result$message,
          stringsAsFactors = FALSE
        ))
        
        # Pause entre les requêtes
        if (i < n_taxa && !rv$stop_requested) {
          Sys.sleep(input$sleep_time)
        }
      }
    })
    
    # Combinaison des données
    success_results <- all_results[sapply(all_results, function(x) x$status == "success")]
    
    if (length(success_results) > 0) {
      combined_data <- bind_rows(lapply(success_results, function(x) x$data))
      
      add_log(paste("=== APPLICATION DES FILTRES ==="))
      add_log(paste("Séquences brutes:", nrow(combined_data)))
      
      # Application des filtres
      filtered_result <- apply_quality_filters(
        combined_data,
        min_length = input$min_length,
        max_length = input$max_length,
        remove_ambiguous = input$remove_ambiguous,
        max_n_percent = ifelse(input$remove_ambiguous, input$max_n_percent, 100),
        remove_duplicates = input$remove_duplicates,
        require_genus = input$require_genus
      )
      
      rv$all_data <- filtered_result$data
      
      add_log(paste("Séquences après filtrage:", nrow(rv$all_data)))
      add_log(paste("  - Manquantes supprimées:", filtered_result$log$missing))
      if (!is.null(filtered_result$log$too_short)) 
        add_log(paste("  - Trop courtes:", filtered_result$log$too_short))
      if (!is.null(filtered_result$log$too_long)) 
        add_log(paste("  - Trop longues:", filtered_result$log$too_long))
      if (!is.null(filtered_result$log$ambiguous)) 
        add_log(paste("  - Ambiguës:", filtered_result$log$ambiguous))
      if (!is.null(filtered_result$log$duplicates)) 
        add_log(paste("  - Dupliquées:", filtered_result$log$duplicates))
      
      # Mise à jour des filtres de visualisation
      updateSelectInput(session, "filter_taxon",
                        choices = c("Tous" = "", unique(rv$all_data$Taxon_source)))
      updateSelectInput(session, "filter_family",
                        choices = c("Toutes" = "", unique(rv$all_data$Family[!is.na(rv$all_data$Family)])))
      
      if (nrow(rv$all_data) > 0) {
        updateSliderInput(session, "filter_length",
                          min = min(rv$all_data$Seq_length, na.rm = TRUE),
                          max = max(rv$all_data$Seq_length, na.rm = TRUE),
                          value = c(min(rv$all_data$Seq_length, na.rm = TRUE),
                                    max(rv$all_data$Seq_length, na.rm = TRUE)))
      }
    }
    
    rv$import_results <- all_results
    
    updateProgressBar(session, "import_progress", value = 100)
    
    n_success <- sum(sapply(all_results, function(x) x$status == "success"))
    add_log(paste("=== FIN DE L'IMPORT ==="))
    add_log(paste("Taxa réussis:", n_success, "/", length(all_results)))
    add_log(paste("Total séquences:", ifelse(!is.null(rv$all_data), nrow(rv$all_data), 0)))
    
    rv$is_importing <- FALSE
    
    showNotification(
      paste("Import terminé:", n_success, "taxons,", 
            ifelse(!is.null(rv$all_data), nrow(rv$all_data), 0), "séquences"),
      type = "message",
      duration = 10
    )
  })
  
  observeEvent(input$stop_import, {
    rv$stop_requested <- TRUE
    showNotification("Arrêt demandé...", type = "warning")
  })
  
  observeEvent(input$reset_import, {
    rv$import_results <- list()
    rv$all_data <- NULL
    rv$filtered_data <- NULL
    rv$import_log <- character(0)
    rv$progress_data <- data.frame(
      Taxon = character(0),
      Status = character(0),
      Sequences = integer(0),
      Message = character(0),
      stringsAsFactors = FALSE
    )
    updateProgressBar(session, "import_progress", value = 0)
    showNotification("Données réinitialisées", type = "message")
  })
  
  output$import_log <- renderText({
    paste(rv$import_log, collapse = "\n")
  })
  
  output$current_taxon <- renderText({
    if (rv$is_importing) {
      n_done <- nrow(rv$progress_data)
      n_total <- length(rv$selected_taxa)
      paste("Progression:", n_done, "/", n_total, "taxons traités")
    } else if (nrow(rv$progress_data) > 0) {
      "Import terminé"
    } else {
      "En attente de lancement..."
    }
  })
  
  output$progress_table <- renderDT({
    datatable(rv$progress_data,
              options = list(
                pageLength = 10,
                order = list(list(0, 'desc')),
                dom = 'tip'
              ),
              rownames = FALSE)
  })
  
  # --- RÉSULTATS ---
  output$total_sequences <- renderValueBox({
    n <- if (!is.null(rv$all_data)) nrow(rv$all_data) else 0
    valueBox(n, "Séquences totales", icon = icon("dna"), color = "blue")
  })
  
  output$total_taxa <- renderValueBox({
    n <- if (!is.null(rv$all_data)) n_distinct(rv$all_data$Taxon_source) else 0
    valueBox(n, "Taxa importés", icon = icon("list"), color = "green")
  })
  
  output$total_species <- renderValueBox({
    n <- if (!is.null(rv$all_data)) n_distinct(rv$all_data$Species, na.rm = TRUE) else 0
    valueBox(n, "Espèces", icon = icon("leaf"), color = "yellow")
  })
  
  output$avg_length <- renderValueBox({
    avg <- if (!is.null(rv$all_data) && nrow(rv$all_data) > 0) {
      round(mean(rv$all_data$Seq_length, na.rm = TRUE))
    } else 0
    valueBox(paste(avg, "bp"), "Longueur moyenne", icon = icon("ruler"), color = "purple")
  })
  
  # Filtres de visualisation
  filtered_data <- reactive({
    req(rv$all_data)
    data <- rv$all_data
    
    if (length(input$filter_taxon) > 0 && !("" %in% input$filter_taxon)) {
      data <- data %>% filter(Taxon_source %in% input$filter_taxon)
    }
    
    if (length(input$filter_family) > 0 && !("" %in% input$filter_family)) {
      data <- data %>% filter(Family %in% input$filter_family)
    }
    
    data <- data %>% 
      filter(Seq_length >= input$filter_length[1] & Seq_length <= input$filter_length[2])
    
    data
  })
  
  observeEvent(input$apply_filters, {
    rv$filtered_data <- filtered_data()
  })
  
  output$results_table <- renderDT({
    req(rv$all_data)
    
    data <- if (!is.null(rv$filtered_data)) rv$filtered_data else rv$all_data
    
    # Sélection des colonnes à afficher (sans la séquence complète)
    display_data <- data %>%
      select(Specimen_code, Taxon_source, Phylum, Class, Order, Family, 
             Genus, Species, Seq_length, Provenance) %>%
      head(5000)  # Limiter pour les performances
    
    datatable(display_data,
              filter = 'top',
              options = list(
                pageLength = 25,
                scrollX = TRUE,
                dom = 'Bfrtip',
                buttons = c('copy', 'csv', 'excel')
              ),
              extensions = 'Buttons',
              rownames = FALSE)
  })
  
  output$stats_by_taxon <- renderDT({
    req(rv$all_data)
    
    stats <- rv$all_data %>%
      group_by(Taxon_source) %>%
      summarise(
        `N séquences` = n(),
        `N espèces` = n_distinct(Species, na.rm = TRUE),
        `Long. moy.` = round(mean(Seq_length, na.rm = TRUE)),
        `Long. min` = min(Seq_length, na.rm = TRUE),
        `Long. max` = max(Seq_length, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      arrange(desc(`N séquences`))
    
    datatable(stats, options = list(pageLength = 10), rownames = FALSE)
  })
  
  output$length_histogram <- renderPlot({
    req(rv$all_data)
    
    ggplot(rv$all_data, aes(x = Seq_length)) +
      geom_histogram(bins = 50, fill = "#3498db", alpha = 0.7, color = "white") +
      labs(x = "Longueur (bp)", y = "Nombre de séquences",
           title = "Distribution des longueurs de séquences") +
      theme_minimal() +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        panel.grid.minor = element_blank()
      )
  })
  
  # --- EXPORT ---
  
  
  # Données à exporter selon le choix utilisateur
  export_data <- reactive({
    req(rv$all_data)
    
    if (input$export_scope == "filtered") {
      # Appliquer les filtres actuels
      data <- rv$all_data
      
      if (length(input$filter_taxon) > 0 && !("" %in% input$filter_taxon)) {
        data <- data %>% filter(Taxon_source %in% input$filter_taxon)
      }
      
      if (length(input$filter_family) > 0 && !("" %in% input$filter_family)) {
        data <- data %>% filter(Family %in% input$filter_family)
      }
      
      data <- data %>% 
        filter(Seq_length >= input$filter_length[1] & Seq_length <= input$filter_length[2])
      
      data
    } else {
      rv$all_data
    }
  })
  
  # Info sur le scope d'export
  output$export_scope_info <- renderUI({
    req(rv$all_data)
    
    n_all <- nrow(rv$all_data)
    n_filtered <- nrow(export_data())
    
    if (input$export_scope == "filtered") {
      div(
        icon("filter"), " ",
        strong(n_filtered), " séquences seront exportées",
        br(),
        tags$small(paste0("(", round(n_filtered/n_all*100, 1), "% des ", n_all, " séquences totales)"))
      )
    } else {
      div(
        icon("database"), " ",
        strong(n_all), " séquences seront exportées",
        br(),
        tags$small("(toutes les données importées)")
      )
    }
  })
  
  # Résumé des filtres actifs
  output$active_filters_summary <- renderUI({
    req(rv$all_data)
    
    filters <- list()
    
    if (length(input$filter_taxon) > 0 && !("" %in% input$filter_taxon)) {
      filters$taxon <- paste("Taxa:", paste(input$filter_taxon, collapse = ", "))
    }
    
    if (length(input$filter_family) > 0 && !("" %in% input$filter_family)) {
      filters$family <- paste("Familles:", paste(input$filter_family, collapse = ", "))
    }
    
    filters$length <- paste("Longueur:", input$filter_length[1], "-", input$filter_length[2], "bp")
    
    if (length(filters) == 1 && !is.null(filters$length)) {
      div(
        icon("check-circle", style = "color: green;"), " ",
        "Aucun filtre actif (toutes les longueurs)",
        br(), br(),
        tags$em("Utilisez l'onglet Résultats pour définir des filtres")
      )
    } else {
      tagList(
        div(icon("filter", style = "color: orange;"), strong(" Filtres actifs:")),
        tags$ul(
          lapply(filters, function(f) tags$li(f))
        )
      )
    }
  })
  
  output$download_csv <- downloadHandler(
    filename = function() {
      suffix <- if (input$export_scope == "filtered") "_filtered" else "_all"
      paste0("bold_sequences", suffix, "_", format(Sys.Date(), "%Y%m%d"), ".csv")
    },
    content = function(file) {
      data <- export_data()
      req(nrow(data) > 0)
      write.csv(data, file, row.names = FALSE)
    }
  )
  
  output$download_rds <- downloadHandler(
    filename = function() {
      suffix <- if (input$export_scope == "filtered") "_filtered" else "_all"
      paste0("bold_sequences", suffix, "_", format(Sys.Date(), "%Y%m%d"), ".rds")
    },
    content = function(file) {
      data <- export_data()
      req(nrow(data) > 0)
      saveRDS(data, file)
    }
  )
  
  output$download_fasta <- downloadHandler(
    filename = function() {
      suffix <- if (input$export_scope == "filtered") "_filtered" else "_all"
      paste0("bold_sequences", suffix, "_", format(Sys.Date(), "%Y%m%d"), ".fasta")
    },
    content = function(file) {
      data <- export_data()
      req(nrow(data) > 0)
      
      fasta_lines <- character()
      for (i in 1:nrow(data)) {
        header <- paste0(">", data$Specimen_code[i], "|",
                         data$Genus[i], "_", data$Species[i], "|",
                         data$Seq_length[i], "bp")
        fasta_lines <- c(fasta_lines, header, data$Sequence[i])
      }
      
      writeLines(fasta_lines, file)
    }
  )
  
  output$download_summary <- downloadHandler(
    filename = function() {
      suffix <- if (input$export_scope == "filtered") "_filtered" else "_all"
      paste0("bold_import_summary", suffix, "_", format(Sys.Date(), "%Y%m%d"), ".txt")
    },
    content = function(file) {
      data <- export_data()
      req(nrow(data) > 0)
      
      # Construire le résumé des filtres
      filter_info <- c()
      if (input$export_scope == "filtered") {
        filter_info <- c(filter_info, "=== FILTRES APPLIQUÉS ===")
        if (length(input$filter_taxon) > 0 && !("" %in% input$filter_taxon)) {
          filter_info <- c(filter_info, paste("Taxa:", paste(input$filter_taxon, collapse = ", ")))
        }
        if (length(input$filter_family) > 0 && !("" %in% input$filter_family)) {
          filter_info <- c(filter_info, paste("Familles:", paste(input$filter_family, collapse = ", ")))
        }
        filter_info <- c(filter_info, paste("Longueur:", input$filter_length[1], "-", input$filter_length[2], "bp"))
        filter_info <- c(filter_info, "")
      }
      
      lines <- c(
        "=== RÉSUMÉ DE L'EXPORT BOLD ===",
        paste("Date:", Sys.time()),
        paste("Type d'export:", ifelse(input$export_scope == "filtered", "Données filtrées", "Toutes les données")),
        "",
        filter_info,
        "=== STATISTIQUES DES DONNÉES EXPORTÉES ===",
        paste("Total séquences:", nrow(data)),
        paste("Nombre de taxa sources:", n_distinct(data$Taxon_source)),
        paste("Nombre d'espèces:", n_distinct(data$Species, na.rm = TRUE)),
        paste("Nombre de genres:", n_distinct(data$Genus, na.rm = TRUE)),
        "",
        "=== PARAMÈTRES D'IMPORT ORIGINAUX ===",
        paste("Marqueur:", input$marker),
        paste("Longueur min config:", input$min_length, "bp"),
        paste("Longueur max config:", input$max_length, "bp"),
        "",
        "=== STATISTIQUES DE LONGUEUR ===",
        paste("Longueur moyenne:", round(mean(data$Seq_length, na.rm = TRUE)), "bp"),
        paste("Longueur médiane:", median(data$Seq_length, na.rm = TRUE), "bp"),
        paste("Longueur min observée:", min(data$Seq_length, na.rm = TRUE), "bp"),
        paste("Longueur max observée:", max(data$Seq_length, na.rm = TRUE), "bp"),
        "",
        "=== JOURNAL D'IMPORT ===",
        rv$import_log
      )
      
      writeLines(lines, file)
    }
  )
  
  output$download_stats <- downloadHandler(
    filename = function() {
      suffix <- if (input$export_scope == "filtered") "_filtered" else "_all"
      paste0("bold_statistics", suffix, "_", format(Sys.Date(), "%Y%m%d"), ".csv")
    },
    content = function(file) {
      data <- export_data()
      req(nrow(data) > 0)
      
      stats <- data %>%
        group_by(Taxon_source) %>%
        summarise(
          n_sequences = n(),
          n_species = n_distinct(Species, na.rm = TRUE),
          n_genera = n_distinct(Genus, na.rm = TRUE),
          mean_length = round(mean(Seq_length, na.rm = TRUE), 1),
          sd_length = round(sd(Seq_length, na.rm = TRUE), 1),
          min_length = min(Seq_length, na.rm = TRUE),
          max_length = max(Seq_length, na.rm = TRUE),
          .groups = "drop"
        )
      
      write.csv(stats, file, row.names = FALSE)
    }
  )
  
  output$export_preview <- renderText({
    if (is.null(rv$all_data)) {
      "Aucune donnée à exporter. Lancez d'abord un import."
    } else {
      data <- export_data()
      
      paste0(
        "Données prêtes pour l'export:\n",
        "- ", nrow(data), " séquences\n",
        "- ", ncol(data), " colonnes\n",
        "- ", n_distinct(data$Taxon_source), " taxa sources\n",
        "- ", n_distinct(data$Species, na.rm = TRUE), " espèces\n",
        "\nColonnes disponibles:\n",
        paste(names(data), collapse = ", ")
      )
    }
  })
}

# ============================================================
# LANCEMENT
# ============================================================

shinyApp(ui = ui, server = server)
