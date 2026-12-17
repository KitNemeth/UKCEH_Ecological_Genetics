# List of required packages
packages <- c(
  "shiny",
  "ggplot2",
  "plotly",
  "data.table",
  "scales",
  "reshape2",
  "dplyr",
  "leaflet",
  "leaflet.minicharts",
  "RColorBrewer"
)

# Install any packages that are not already installed
installed <- packages %in% rownames(installed.packages())
if(any(!installed)) {
  install.packages(packages[!installed])
}

# Load all packages
lapply(packages, library, character.only = TRUE)

# --- Data prep ---
df <- read.table("C:/Users/krinem/OneDrive - UKCEH/UKCEH_Ecological_Genetics/Native pine shiny/data/PC_17032025_genotypes_filter_nosib.txt", header = TRUE, sep = "\t")
Keyfile <- read.table("C:/Users/krinem/OneDrive - UKCEH/UKCEH_Ecological_Genetics/Native pine shiny/workfiles/Keyfile_17032025_genotypes_filter_nosib.txt", header = TRUE, sep = "\t", quote = "")
merged_data <- merge(df, Keyfile, by.x = "FID", by.y = "Taxa", row.names = FALSE)

# Provenance
merged_data$Provenance <- factor(
  merged_data$Provenance,
  levels = as.character(sort(as.numeric(levels(factor(merged_data$Provenance)))))
)

# Seed Zone
merged_data$Seed.Zone <- factor(
  merged_data$Seed.Zone,
  levels = as.character(sort(as.numeric(levels(factor(merged_data$Seed.Zone)))))
)


eigenvalues <- read.table("C:/Users/krinem/OneDrive - UKCEH/UKCEH_Ecological_Genetics/Native pine shiny/data/Eigenvalues_17032025_genotypes_filter_nosib.txt", header = TRUE, sep = "\t")
pc1_var <- round(eigenvalues$proportion.of.total[1] * 100, 2)
pc2_var <- round(eigenvalues$proportion.of.total[2] * 100, 2)

df2 <- read.table("C:/Users/krinem/OneDrive - UKCEH/UKCEH_Ecological_Genetics/Native pine shiny/data/PC_Merged_Europe_UK_Filter_noSib.txt", header = TRUE, sep = "\t")
Keyfile2 <- read.table("C:/Users/krinem/OneDrive - UKCEH/UKCEH_Ecological_Genetics/Native pine shiny/workfiles/Keyfile_Merged_Europe_UK_Filter_noSib.txt", header = TRUE, sep = "\t", quote = "")
merged_data2 <- merge(df2, Keyfile2, by.x = "FID", by.y = "Taxa", row.names = FALSE)

eigenvalues2 <- read.table("C:/Users/krinem/OneDrive - UKCEH/UKCEH_Ecological_Genetics/Native pine shiny/data/Eigenvalues_Merged_Europe_UK_Filter_noSib.txt", header = TRUE, sep = "\t")
pc1_var2 <- round(eigenvalues2$proportion.of.total[1] * 100, 2)
pc2_var2 <- round(eigenvalues2$proportion.of.total[2] * 100, 2)



# Admixture input
#GB
Q <- read.table("C:/Users/krinem/OneDrive - UKCEH/UKCEH_Ecological_Genetics/Native pine shiny/data/17032025_genotypes_filter_nosib.6.meanQ", header = FALSE)
Populations_data <- read.table("C:/Users/krinem/OneDrive - UKCEH/UKCEH_Ecological_Genetics/Native pine shiny/workfiles/pop_Mother_Native_Filter.txt", header = TRUE, sep = "\t", quote = "", fill = TRUE)
tbl <- cbind(Populations_data, Q)

K <- ncol(Q)
colnames(tbl)[(ncol(tbl) - K + 1):ncol(tbl)] <- paste0("K", 1:K)

tbl_long <- reshape2::melt(tbl, id.vars = c("Taxa", "pop"), measure.vars = paste0("K", 1:K),
                           variable.name = "Cluster", value.name = "Proportion")

#Europe
Q2 <- read.table("C:/Users/krinem/OneDrive - UKCEH/UKCEH_Ecological_Genetics/Native pine shiny/data/Merged_Europe_UK_Filter_noSib.7.meanQ", header = FALSE)
Populations_data2 <- read.table("C:/Users/krinem/OneDrive - UKCEH/UKCEH_Ecological_Genetics/Native pine shiny/workfiles/pop_Merged_Europe_UK_Filtered_Keyfile.txt", header = TRUE, sep = "\t", quote = "", fill = TRUE)
tbl2 <- cbind(Populations_data2, Q2)

K2 <- ncol(Q2)
colnames(tbl2)[(ncol(tbl2) - K2 + 1):ncol(tbl2)] <- paste0("K", 1:K2)

tbl_long2 <- reshape2::melt(
  tbl2,
  id.vars = c("Taxa", "Source", "pop", "lat", "lon"),   # keep ALL metadata
  measure.vars = paste0("K", 1:7),                      # explicitly list 7 Ks
  variable.name = "Cluster",
  value.name = "Proportion"
)



# --- Shiny UI ---
ui <- fluidPage(
  titlePanel("Population structure of British Pinus sylvestris"),
  
  tabsetPanel(
    tabPanel(
      "PCA GB",
      sidebarLayout(
        sidebarPanel(
          actionButton("select_all_gb", "Select All"),
          actionButton("deselect_all_gb", "Deselect All"),
          selectInput(
            "pca_column_gb", 
            "Choose data column for PCA grouping:",
            choices = c("Provenance", "Seed.Zone", "Source"), 
            selected = "Provenance", 
            multiple = FALSE
          ),
          checkboxGroupInput(
            "populations_gb", 
            "Select groups to highlight:",
            choices = unique(merged_data$Source),
            selected = unique(merged_data$Source)
          )
        ),
        mainPanel(
          fluidRow(
            column(
              6,
              plotlyOutput("pcaPlot_gb")
            ),
            column(
              6,
              tags$img(
                src = "Regions_of_provenance_and_seed_zone_map.jpg",
                width = "100%",
                style = "border:1px solid #ccc;"
              ),
              tags$figcaption("Map of provenance and seed zones")
            )
          )
        )
      )
    ),
    
    tabPanel("Admixture GB",
             fluidRow(
               plotlyOutput("admixturePlot_gb")
             )
    ),
    
    tabPanel("Admixture Map GB",
             fluidRow(
               leafletOutput("admixtureMap_gb", height = "600px")
             )
    ),
    
    tabPanel("PCA Eurasia",
             sidebarLayout(
               sidebarPanel(
                 actionButton("select_all_eur", "Select All"),
                 actionButton("deselect_all_eur", "Deselect All"),
                 selectInput("pca_column_eur", "Choose data column for PCA grouping:",
                             choices = c("Source", "Provenance"), 
                             selected = "Source", multiple = FALSE),
                 checkboxGroupInput("populations_eur", "Select groups to highlight:",
                                    choices = unique(merged_data$Source),
                                    selected = unique(merged_data$Source))
               ),
               mainPanel(plotlyOutput("pcaPlot_eur"))
             )
    ),
    
    tabPanel("Admixture Eurasia",
             fluidRow(
               plotlyOutput("admixturePlot_eur")
             )
    ),
    
    tabPanel("Admixture Map Eurasia",
             fluidRow(
               leafletOutput("admixtureMap_eur", height = "600px")
             )
    )
  )
)


# --- Server ---
server <- function(input, output, session) {
  
  # --- PCA GB ---
  observeEvent(input$pca_column_gb, {
    col_values <- merged_data[[input$pca_column_gb]]
    updateCheckboxGroupInput(session, "populations_gb",
                             choices = unique(col_values),
                             selected = unique(col_values))
  })
  
  observeEvent(input$deselect_all_gb, {
    updateCheckboxGroupInput(session, "populations_gb", selected = character(0))
  })
  
  observeEvent(input$select_all_gb, {
    col_values <- merged_data[[input$pca_column_gb]]
    updateCheckboxGroupInput(session, "populations_gb", selected = unique(col_values))
  })
  
  output$pcaPlot_gb <- renderPlotly({
    merged_data$Population <- merged_data$Source
    merged_data$highlight <- ifelse(
      merged_data[[input$pca_column_gb]] %in% input$populations_gb,
      as.character(merged_data[[input$pca_column_gb]]),  # keep original as string
      "Other"
    )
    
    # Force factor with "Other" first
    merged_data$highlight <- factor(
      merged_data$highlight,
      levels = c("Other", as.character(unique(merged_data[[input$pca_column_gb]])))
    )
    
    # Build palette (distinct colors for provenances, grey for Other)
    provenance_levels <- as.character(unique(merged_data[[input$pca_column_gb]]))
    palette_vals <- c("Other" = "grey",
                      setNames(hue_pal()(length(provenance_levels)), provenance_levels))
    
    p <- ggplot(merged_data, aes(
      x = PC1, y = PC2,
      color = highlight,
      text = paste("Sample:", FID,
                   "<br>", input$pca_column_gb, ":", merged_data[[input$pca_column_gb]])
    )) +
      geom_point(size = 3, alpha = 0.8) +
      scale_color_manual(values = palette_vals, drop = FALSE) +
      labs(x = paste0("PC1 (", pc1_var, "%)"),
           y = paste0("PC2 (", pc2_var, "%)"),
           title = "Interactive PCA of British Pinus sylvestris populations") +
      theme_minimal()
    
    ggplotly(p, tooltip = "text") 
    #%>%
      #layout(showlegend = FALSE)   # hide legend in Plotly
  })
  
  # --- Admixture Barplot GB ---
  output$admixturePlot_gb <- renderPlotly({
    tbl_long$idx <- 1:nrow(tbl)
    rle_pops <- rle(as.character(tbl$pop))
    breaks <- cumsum(rle_pops$lengths)
    breaks <- breaks[-length(breaks)]
    pop_midpoints <- cumsum(rle_pops$lengths) - rle_pops$lengths / 2
    pop_labels <- rle_pops$values
    
    p2 <- ggplot(tbl_long, aes(x = idx, y = Proportion, fill = Cluster,
                               text = paste("Sample:", Taxa,
                                            "<br>Population:", pop,
                                            "<br>Cluster:", Cluster,
                                            "<br>Proportion:", round(Proportion, 3)))) +
      geom_bar(stat = "identity", width = 1) +
      scale_fill_brewer(palette = "Set2") +
      geom_vline(xintercept = breaks + 0.5, color = "white", size = 0.5) +
      labs(title = paste("Admixture proportions (K=", K, ")", sep = ""),
           y = "Ancestry proportion", x = NULL) +
      theme_minimal() +
      theme(panel.grid = element_blank())
    
    ggplotly(p2, tooltip = "text") %>%
      layout(
        xaxis = list(
          tickmode = "array",
          tickvals = pop_midpoints,
          ticktext = pop_labels,
          tickangle = -90,
          tickfont = list(size = 10),
          automargin = TRUE
        )
      )
  })
  
  # --- Interactive Admixture Map GB ---
  output$admixtureMap_gb <- renderLeaflet({
    avg_qmatrix <- tbl %>%
      group_by(pop) %>%
      summarise(
        lat = as.numeric(first(lat)),
        lon = as.numeric(first(lon)),
        across(starts_with("K"), ~as.numeric(mean(.)))
      ) %>%
      ungroup()
    
    # Create popup column as character
    avg_qmatrix <- tbl %>%
      group_by(pop) %>%
      summarise(
        lat = first(lat),
        lon = first(lon),
        across(starts_with("K"), mean),
        .groups = "drop"
      )
    
    # Number of ancestries (K)
    K <- sum(startsWith(colnames(avg_qmatrix), "K"))
    
    # Color palette
    pal <- brewer.pal(K, "Set2")
    
    # Prepare chart data as matrix
    chart_matrix <- as.matrix(avg_qmatrix[, paste0("K", 1:K)])
    
    # Create popup text
    popups <- sapply(1:nrow(avg_qmatrix), function(i) {
      paste0(
        "<b>", avg_qmatrix$pop[i], "</b><br>",
        paste0(
          paste0("K", 1:K, ": ", round(chart_matrix[i, ], 3)),
          collapse = "<br>"
        )
      )
    })
    
    # Create leaflet map
    leaflet(avg_qmatrix) %>%
      addTiles() %>%
      setView(lng = -1.5, lat = 53, zoom = 6) %>%  # centered on UK
      addMinicharts(
        lng = avg_qmatrix$lon,
        lat = avg_qmatrix$lat,
        chartdata = chart_matrix,
        type = "pie",
        colorPalette = pal,
        width = 30,
        height = 30
      ) %>%
      # Invisible points for popups
      addCircleMarkers(
        lng = avg_qmatrix$lon,
        lat = avg_qmatrix$lat,
        radius = 25,            # match or slightly exceed pie radius
        color = "transparent",
        fillOpacity = 0,
        popup = popups
      )
  })
  
  
  # --- PCA EUR ---
  observeEvent(input$pca_column_eur, {
    col_values <- merged_data2[[input$pca_column_eur]]
    updateCheckboxGroupInput(session, "populations_eur",
                             choices = unique(col_values),
                             selected = unique(col_values))
  })
  
  observeEvent(input$deselect_all_eur, {
    updateCheckboxGroupInput(session, "populations_eur", selected = character(0))
  })
  
  observeEvent(input$select_all_eur, {
    col_values <- merged_data2[[input$pca_column_eur]]
    updateCheckboxGroupInput(session, "populations_eur", selected = unique(col_values))
  })
  
  output$pcaPlot_eur <- renderPlotly({
    merged_data2$Population <- merged_data2$Source
    merged_data2$highlight <- ifelse(merged_data2[[input$pca_column_eur]] %in% input$populations_eur,
                                     merged_data2[[input$pca_column_eur]], "Other")
    
    p <- ggplot(merged_data2, aes(x = PC1, y = PC2,
                                  color = highlight,
                                  text = paste("Sample:", FID,
                                               "<br>", input$pca_column_eur, ":", merged_data2[[input$pca_column_eur]]))) +
      geom_point(size = 3, alpha = 0.8) +
      scale_color_manual(values = c("Other" = "grey",
                                    setNames(hue_pal()(length(unique(merged_data2[[input$pca_column_eur]]))),
                                             unique(merged_data2[[input$pca_column_eur]])))) +
      labs(x = paste0("PC1 (", pc1_var2, "%)"),
           y = paste0("PC2 (", pc2_var2, "%)"),
           title = "Interactive PCA of Eurasian Pinus sylvestris populations") +
      theme_minimal() +
      theme(legend.position = "none")
    
    ggplotly(p, tooltip = "text") %>% layout(showlegend = FALSE)
  })

    # --- Admixture Barplot EUR ---
  output$admixturePlot_eur <- renderPlotly({
    tbl_long2$idx <- 1:nrow(tbl2)
    rle_pops <- rle(as.character(tbl2$pop))
    breaks <- cumsum(rle_pops$lengths)
    breaks <- breaks[-length(breaks)]
    pop_midpoints <- cumsum(rle_pops$lengths) - rle_pops$lengths / 2
    pop_labels <- rle_pops$values
    
    p2 <- ggplot(tbl_long2, aes(x = idx, y = Proportion, fill = Cluster,
                               text = paste("Sample:", Taxa,
                                            "<br>Population:", pop,
                                            "<br>Cluster:", Cluster,
                                            "<br>Proportion:", round(Proportion, 3)))) +
      geom_bar(stat = "identity", width = 1) +
      scale_fill_brewer(palette = "Set2") +
      geom_vline(xintercept = breaks + 0.5, color = "white", size = 0.5) +
      labs(title = paste("Admixture proportions (K=", K2, ")", sep = ""),
           y = "Ancestry proportion", x = NULL) +
      theme_minimal() +
      theme(panel.grid = element_blank())
    
    ggplotly(p2, tooltip = "text") %>%
      layout(
        xaxis = list(
          tickmode = "array",
          tickvals = pop_midpoints,
          ticktext = pop_labels,
          tickangle = -90,
          tickfont = list(size = 10),
          automargin = TRUE
        )
      )
  })
  
  # --- Interactive Admixture Map EUR ---
  output$admixtureMap_eur <- renderLeaflet({
    
    # Ensure Source is character
    tbl2$Source <- as.character(tbl2$Source)
    
    # Group by Source and compute averages
    avg_qmatrix <- tbl2 %>%
      group_by(Source) %>%
      summarise(
        lat = first(lat),
        lon = first(lon),
        across(starts_with("K"), mean),
        .groups = "drop"
      )
    
    # Number of ancestries (K)
    K <- sum(startsWith(colnames(avg_qmatrix), "K"))
    
    # Color palette
    pal <- brewer.pal(max(K, 3), "Set2")  # ensure at least 3 colors
    
    # Prepare chart data
    chart_matrix <- as.matrix(avg_qmatrix[, paste0("K", 1:K)])
    
    # Create popup text
    popups <- sapply(1:nrow(avg_qmatrix), function(i) {
      paste0(
        "<b>", avg_qmatrix$Source[i], "</b><br>",
        paste0(
          paste0("K", 1:K, ": ", round(chart_matrix[i, ], 3)),
          collapse = "<br>"
        )
      )
    })
    
    # Create leaflet map
    leaflet(avg_qmatrix) %>%
      addTiles() %>%
      setView(lng = -1.5, lat = 53, zoom = 6) %>%  # center map
      addMinicharts(
        lng = avg_qmatrix$lon,
        lat = avg_qmatrix$lat,
        chartdata = chart_matrix,
        type = "pie",
        colorPalette = pal,
        width = 30,
        height = 30
      ) %>%
      addCircleMarkers(
        lng = avg_qmatrix$lon,
        lat = avg_qmatrix$lat,
        radius = 25,
        color = "transparent",
        fillOpacity = 0,
        popup = popups
      )
  })
  
  
}

shinyApp(ui = ui, server = server)
