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
          # Colonne gauche : Sources de taxons
          column(
            width = 6,
            
            # Box 1: Fichier
            box(
              title = "Charger depuis un fichier",
              status = "primary",
              solidHeader = TRUE,
              width = 12,
              collapsible = TRUE,
              fileInput("taxa_file", "Fichier de taxons (txt ou csv)",
                        accept = c(".txt", ".csv"),
                        placeholder = "Sélectionner un fichier..."),
              helpText("Format: un taxon par ligne, ou CSV avec colonne 'taxon'"),
              fluidRow(
                column(6, actionButton("load_file_replace", "Remplacer la liste", 
                                       class = "btn-warning btn-sm", icon = icon("refresh"),
                                       style = "width: 100%;")),
                column(6, actionButton("load_file_add", "Ajouter à la liste", 
                                       class = "btn-success btn-sm", icon = icon("plus"),
                                       style = "width: 100%;"))
              )
            ),
            
            # Box 2: Saisie manuelle
            box(
              title = "Saisie manuelle",
              status = "info",
              solidHeader = TRUE,
              width = 12,
              collapsible = TRUE,
              textAreaInput("taxa_manual", "Taxons (un par ligne)", 
                            rows = 4,
                            placeholder = "Moniliformis\nGongylonema\nAspiculuris\n..."),
              fluidRow(
                column(6, actionButton("load_manual_replace", "Remplacer la liste", 
                                       class = "btn-warning btn-sm", icon = icon("refresh"),
                                       style = "width: 100%;")),
                column(6, actionButton("load_manual_add", "Ajouter à la liste", 
                                       class = "btn-success btn-sm", icon = icon("plus"),
                                       style = "width: 100%;"))
              )
            ),
            
            # Box 3: Explorateur BOLD
            box(
              title = "Explorateur taxonomique BOLD",
              status = "success",
              solidHeader = TRUE,
              width = 12,
              collapsible = TRUE,
              collapsed = FALSE,
              fluidRow(
                column(6,
                       textInput("bold_search", "Rechercher un taxon dans BOLD",
                                 placeholder = "Ex: Nematoda, Hymenolepis, Trichuris...")
                ),
                column(3,
                       selectInput("bold_search_type", "Type de recherche",
                                   choices = c("Nom exact" = "exact",
                                               "Contient" = "contains"),
                                   selected = "exact")
                ),
                column(3,
                       div(style = "margin-top: 25px;",
                           actionButton("search_bold", "Rechercher", 
                                        class = "btn-primary", icon = icon("search"))
                       )
                )
              ),
              helpText("Recherchez un groupe taxonomique (genre, famille, ordre...) pour l'ajouter à votre liste"),
              hr(),
              uiOutput("bold_search_status"),
              conditionalPanel(
                condition = "output.bold_search_done",
                h5(icon("list"), " Résultats de la recherche:"),
                div(style = "max-height: 250px; overflow-y: auto; border: 1px solid #eee; border-radius: 5px;",
                    DTOutput("bold_search_results")
                ),
                hr(),
                fluidRow(
                  column(6,
                         actionButton("add_selected_bold", "Ajouter les sélectionnés", 
                                      class = "btn-success", icon = icon("plus"),
                                      style = "width: 100%;")
                  ),
                  column(6,
                         actionButton("add_all_bold", "Ajouter tous les résultats", 
                                      class = "btn-warning", icon = icon("plus-circle"),
                                      style = "width: 100%;")
                  )
                )
              )
            )
          ),
          
          # Colonne droite : Liste et sélection
          column(
            width = 6,
            
            box(
              title = "Liste des taxons à importer",
              status = "success",
              solidHeader = TRUE,
              width = 12,
              fluidRow(
                column(3, actionButton("select_all", "Tout", class = "btn-sm btn-default", 
                                       icon = icon("check-square"), style = "width: 100%;")),
                column(3, actionButton("deselect_all", "Aucun", class = "btn-sm btn-default", 
                                       icon = icon("square"), style = "width: 100%;")),
                column(3, actionButton("invert_selection", "Inverser", class = "btn-sm btn-default", 
                                       icon = icon("exchange-alt"), style = "width: 100%;")),
                column(3, actionButton("clear_all_taxa", "Vider", class = "btn-sm btn-danger", 
                                       icon = icon("trash"), style = "width: 100%;"))
              ),
              hr(),
              div(style = "max-height: 400px; overflow-y: auto; border: 1px solid #ddd; padding: 10px; border-radius: 5px;",
                  uiOutput("taxa_checkboxes")
              ),
              hr(),
              fluidRow(
                column(6, 
                       div(class = "stat-box", style = "background: linear-gradient(135deg, #11998e 0%, #38ef7d 100%); padding: 10px;",
                           h4(style = "margin: 0;", textOutput("n_selected_taxa")),
                           p(style = "margin: 0; font-size: 12px;", "sélectionnés")
                       )
                ),
                column(6,
                       div(class = "stat-box", style = "background: linear-gradient(135deg, #667eea 0%, #764ba2 100%); padding: 10px;",
                           h4(style = "margin: 0;", textOutput("n_total_taxa")),
                           p(style = "margin: 0; font-size: 12px;", "dans la liste")
                       )
                )
              )
            ),
            
            # Box pour supprimer des taxons individuels
            box(
              title = "Gestion de la liste",
              status = "warning",
              solidHeader = TRUE,
              width = 12,
              collapsible = TRUE,
              collapsed = TRUE,
              selectInput("taxa_to_remove", "Supprimer des taxons de la liste:",
                          choices = NULL, multiple = TRUE),
              actionButton("remove_selected_taxa", "Supprimer de la liste", 
                           class = "btn-danger", icon = icon("minus"))
            )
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
    ),
    bold_search_results = NULL,
    bold_search_done = FALSE
  )
  
  # --- FONCTIONS HELPER POUR TAXA ---
  
  # Parser un fichier de taxons
  parse_taxa_file <- function(file_path, file_name) {
    file_ext <- tools::file_ext(file_name)
    
    if (file_ext == "csv") {
      data <- read.csv(file_path, stringsAsFactors = FALSE)
      if ("taxon" %in% tolower(names(data))) {
        col_name <- names(data)[tolower(names(data)) == "taxon"][1]
        taxa <- unique(trimws(data[[col_name]]))
      } else {
        taxa <- unique(trimws(data[[1]]))
      }
    } else {
      taxa <- unique(trimws(readLines(file_path)))
    }
    
    taxa <- taxa[taxa != "" & !is.na(taxa)]
    return(taxa)
  }
  
  # Parser une saisie manuelle
  parse_taxa_manual <- function(text) {
    taxa <- unique(trimws(unlist(strsplit(text, "\n"))))
    taxa <- taxa[taxa != "" & !is.na(taxa)]
    return(taxa)
  }
  
  # --- CHARGEMENT DES TAXA DEPUIS FICHIER ---
  
  # Remplacer la liste depuis fichier
  observeEvent(input$load_file_replace, {
    req(input$taxa_file)
    
    taxa <- parse_taxa_file(input$taxa_file$datapath, input$taxa_file$name)
    
    if (length(taxa) > 0) {
      rv$taxa_list <- taxa
      rv$selected_taxa <- taxa
      updateSelectInput(session, "taxa_to_remove", choices = rv$taxa_list)
      showNotification(paste(length(taxa), "taxons chargés (liste remplacée)"), type = "message")
    } else {
      showNotification("Aucun taxon trouvé dans le fichier", type = "warning")
    }
  })
  
  # Ajouter depuis fichier
  observeEvent(input$load_file_add, {
    req(input$taxa_file)
    
    new_taxa <- parse_taxa_file(input$taxa_file$datapath, input$taxa_file$name)
    
    if (length(new_taxa) > 0) {
      # Compter les nouveaux
      already_present <- sum(new_taxa %in% rv$taxa_list)
      truly_new <- setdiff(new_taxa, rv$taxa_list)
      
      rv$taxa_list <- unique(c(rv$taxa_list, new_taxa))
      rv$selected_taxa <- unique(c(rv$selected_taxa, truly_new))
      updateSelectInput(session, "taxa_to_remove", choices = rv$taxa_list)
      
      showNotification(
        paste(length(truly_new), "nouveaux taxons ajoutés,", already_present, "déjà présents"), 
        type = "message"
      )
    }
  })
  
  # --- CHARGEMENT DES TAXA DEPUIS SAISIE MANUELLE ---
  
  # Remplacer depuis saisie manuelle
  observeEvent(input$load_manual_replace, {
    req(input$taxa_manual)
    
    taxa <- parse_taxa_manual(input$taxa_manual)
    
    if (length(taxa) > 0) {
      rv$taxa_list <- taxa
      rv$selected_taxa <- taxa
      updateSelectInput(session, "taxa_to_remove", choices = rv$taxa_list)
      updateTextAreaInput(session, "taxa_manual", value = "")
      showNotification(paste(length(taxa), "taxons chargés (liste remplacée)"), type = "message")
    } else {
      showNotification("Aucun taxon valide dans la saisie", type = "warning")
    }
  })
  
  # Ajouter depuis saisie manuelle
  observeEvent(input$load_manual_add, {
    req(input$taxa_manual)
    
    new_taxa <- parse_taxa_manual(input$taxa_manual)
    
    if (length(new_taxa) > 0) {
      already_present <- sum(new_taxa %in% rv$taxa_list)
      truly_new <- setdiff(new_taxa, rv$taxa_list)
      
      rv$taxa_list <- unique(c(rv$taxa_list, new_taxa))
      rv$selected_taxa <- unique(c(rv$selected_taxa, truly_new))
      updateSelectInput(session, "taxa_to_remove", choices = rv$taxa_list)
      updateTextAreaInput(session, "taxa_manual", value = "")
      
      showNotification(
        paste(length(truly_new), "nouveaux taxons ajoutés,", already_present, "déjà présents"), 
        type = "message"
      )
    }
  })
  
  # --- EXPLORATEUR BOLD ---
  
  output$bold_search_done <- reactive({
    rv$bold_search_done
  })
  outputOptions(output, "bold_search_done", suspendWhenHidden = FALSE)
  
  observeEvent(input$search_bold, {
    req(input$bold_search)
    
    search_term <- trimws(input$bold_search)
    
    if (nchar(search_term) < 2) {
      showNotification("Veuillez entrer au moins 2 caractères", type = "warning")
      return()
    }
    
    # Afficher un message de chargement
    rv$bold_search_done <- FALSE
    showNotification("Recherche en cours dans BOLD...", type = "message", id = "bold_search_notif", duration = NULL)
    
    tryCatch({
      # Recherche dans BOLD - utiliser fuzzy si "contient"
      if (input$bold_search_type == "contains") {
        results <- bold_tax_name(name = search_term, fuzzy = TRUE)
      } else {
        results <- bold_tax_name(name = search_term, fuzzy = FALSE)
      }
      
      removeNotification("bold_search_notif")
      
      if (is.null(results) || length(results) == 0) {
        rv$bold_search_results <- NULL
        rv$bold_search_done <- FALSE
        showNotification("Aucun résultat trouvé pour cette recherche", type = "warning")
        return()
      }
      
      # Convertir en dataframe si nécessaire
      if (!is.data.frame(results)) {
        results <- tryCatch({
          as.data.frame(results, stringsAsFactors = FALSE)
        }, error = function(e) NULL)
      }
      
      if (is.null(results) || nrow(results) == 0) {
        rv$bold_search_results <- NULL
        rv$bold_search_done <- FALSE
        showNotification("Aucun résultat exploitable", type = "warning")
        return()
      }
      
      # Colonnes possibles selon la doc BOLD
      possible_cols <- c("taxid", "taxon", "tax_rank", "tax_division", 
                         "parentid", "parentname", "taxonrep", 
                         "specimenrecords", "input")
      
      # Garder seulement les colonnes qui existent
      existing_cols <- intersect(possible_cols, names(results))
      
      if (length(existing_cols) == 0) {
        # Si aucune colonne standard, garder tout
        results_clean <- results
      } else {
        results_clean <- results[, existing_cols, drop = FALSE]
      }
      
      # S'assurer que 'taxon' existe (colonne essentielle)
      if (!"taxon" %in% names(results_clean)) {
        # Chercher une colonne qui pourrait contenir le nom
        name_cols <- grep("name|taxon|tax", names(results), value = TRUE, ignore.case = TRUE)
        if (length(name_cols) > 0) {
          results_clean$taxon <- results[[name_cols[1]]]
        } else {
          results_clean$taxon <- paste("Taxon", seq_len(nrow(results)))
        }
      }
      
      results_clean <- distinct(results_clean)
      
      rv$bold_search_results <- results_clean
      rv$bold_search_done <- TRUE
      
      showNotification(paste(nrow(results_clean), "taxons trouvés"), type = "message")
      
    }, error = function(e) {
      removeNotification("bold_search_notif")
      rv$bold_search_results <- NULL
      rv$bold_search_done <- FALSE
      showNotification(paste("Erreur de recherche:", conditionMessage(e)), type = "error")
    })
  })
  
  output$bold_search_results <- renderDT({
    req(rv$bold_search_results)
    req(nrow(rv$bold_search_results) > 0)
    
    data <- rv$bold_search_results
    
    # Créer des noms de colonnes lisibles pour celles qui existent
    col_labels <- c(
      "taxid" = "ID",
      "taxon" = "Taxon", 
      "tax_rank" = "Rang",
      "tax_division" = "Division",
      "parentid" = "Parent ID",
      "parentname" = "Parent",
      "taxonrep" = "Représentatif",
      "specimenrecords" = "Spécimens",
      "input" = "Recherche"
    )
    
    # Appliquer les labels seulement pour les colonnes présentes
    new_names <- sapply(names(data), function(col) {
      if (col %in% names(col_labels)) col_labels[col] else col
    })
    names(data) <- new_names
    
    datatable(
      data,
      selection = 'multiple',
      options = list(
        pageLength = 5,
        dom = 'tip',
        scrollX = TRUE,
        autoWidth = TRUE,
        language = list(
          emptyTable = "Aucune donnée disponible",
          info = "Affichage de _START_ à _END_ sur _TOTAL_ taxons",
          paginate = list(previous = "Précédent", `next` = "Suivant")
        )
      ),
      rownames = FALSE
    )
  })
  
  output$bold_search_status <- renderUI({
    if (!rv$bold_search_done) {
      if (is.null(rv$bold_search_results)) {
        div(style = "color: #888; font-style: italic; padding: 10px;",
            icon("info-circle"), " Entrez un nom de taxon (genre, famille, ordre...) et cliquez sur 'Rechercher'")
      }
    }
  })
  
  # Ajouter les taxons BOLD sélectionnés
  observeEvent(input$add_selected_bold, {
    req(rv$bold_search_results)
    
    selected_rows <- input$bold_search_results_rows_selected
    
    if (length(selected_rows) == 0) {
      showNotification("Veuillez d'abord sélectionner des taxons dans le tableau (cliquez sur les lignes)", type = "warning")
      return()
    }
    
    # Récupérer la colonne taxon
    new_taxa <- get_taxa_from_results(rv$bold_search_results, selected_rows)
    
    if (length(new_taxa) == 0) {
      showNotification("Aucun taxon valide sélectionné", type = "warning")
      return()
    }
    
    truly_new <- setdiff(new_taxa, rv$taxa_list)
    already_present <- length(new_taxa) - length(truly_new)
    
    rv$taxa_list <- unique(c(rv$taxa_list, new_taxa))
    rv$selected_taxa <- unique(c(rv$selected_taxa, truly_new))
    updateSelectInput(session, "taxa_to_remove", choices = rv$taxa_list)
    
    if (already_present > 0) {
      showNotification(paste(length(truly_new), "taxons ajoutés,", already_present, "déjà présents"), type = "message")
    } else {
      showNotification(paste(length(truly_new), "taxons ajoutés à la liste"), type = "message")
    }
  })
  
  # Ajouter tous les taxons des résultats
  observeEvent(input$add_all_bold, {
    req(rv$bold_search_results)
    req(nrow(rv$bold_search_results) > 0)
    
    # Récupérer tous les taxons
    all_rows <- seq_len(nrow(rv$bold_search_results))
    new_taxa <- get_taxa_from_results(rv$bold_search_results, all_rows)
    
    if (length(new_taxa) == 0) {
      showNotification("Aucun taxon valide dans les résultats", type = "warning")
      return()
    }
    
    truly_new <- setdiff(new_taxa, rv$taxa_list)
    already_present <- length(new_taxa) - length(truly_new)
    
    rv$taxa_list <- unique(c(rv$taxa_list, new_taxa))
    rv$selected_taxa <- unique(c(rv$selected_taxa, truly_new))
    updateSelectInput(session, "taxa_to_remove", choices = rv$taxa_list)
    
    if (already_present > 0) {
      showNotification(paste(length(truly_new), "taxons ajoutés,", already_present, "déjà présents"), type = "message")
    } else {
      showNotification(paste(length(truly_new), "taxons ajoutés à la liste"), type = "message")
    }
  })
  
  # Fonction helper pour extraire les taxons des résultats
  get_taxa_from_results <- function(results, rows) {
    # Chercher la colonne taxon (peut avoir été renommée)
    taxon_col <- NULL
    for (col_name in c("taxon", "Taxon", "name", "Name")) {
      if (col_name %in% names(results)) {
        taxon_col <- col_name
        break
      }
    }
    
    if (is.null(taxon_col)) {
      # Prendre la première colonne non-numérique
      for (i in seq_along(results)) {
        if (is.character(results[[i]])) {
          taxon_col <- names(results)[i]
          break
        }
      }
    }
    
    if (is.null(taxon_col)) {
      return(character(0))
    }
    
    taxa <- results[[taxon_col]][rows]
    taxa <- unique(trimws(as.character(taxa)))
    taxa <- taxa[!is.na(taxa) & taxa != ""]
    return(taxa)
  }
  
  # --- GESTION DE LA LISTE ---
  
  # Supprimer des taxons sélectionnés de la liste
  observeEvent(input$remove_selected_taxa, {
    req(input$taxa_to_remove)
    
    taxa_to_remove <- input$taxa_to_remove
    n_remove <- length(taxa_to_remove)
    
    rv$taxa_list <- setdiff(rv$taxa_list, taxa_to_remove)
    rv$selected_taxa <- setdiff(rv$selected_taxa, taxa_to_remove)
    
    updateSelectInput(session, "taxa_to_remove", choices = rv$taxa_list, selected = NULL)
    
    showNotification(paste(n_remove, "taxons supprimés de la liste"), type = "message")
  })
  
  # Vider toute la liste
  observeEvent(input$clear_all_taxa, {
    rv$taxa_list <- character(0)
    rv$selected_taxa <- character(0)
    updateSelectInput(session, "taxa_to_remove", choices = NULL)
    showNotification("Liste vidée", type = "message")
  })
  
  # --- CHECKBOXES DES TAXA ---
  output$taxa_checkboxes <- renderUI({
    if (length(rv$taxa_list) == 0) {
      div(style = "color: #888; font-style: italic; text-align: center; padding: 40px;",
          icon("info-circle"), br(),
          "Aucun taxon dans la liste.", br(),
          "Utilisez les options à gauche pour ajouter des taxons.")
    } else {
      checkboxGroupInput("taxa_selection", NULL,
                         choices = rv$taxa_list,
                         selected = rv$selected_taxa)
    }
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
  
  output$n_selected_taxa <- renderText({
    length(rv$selected_taxa)
  })
  
  output$n_total_taxa <- renderText({
    length(rv$taxa_list)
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
