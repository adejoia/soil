# app.R Soil
library(shiny)
library(sf)
library(soilDB)
library(dplyr)
library(units)
library(tidyr)
library(readr)
library(leaflet)

ui <- fluidPage(
  titlePanel("SSURGO Soil Summary from Boundary"),
  
  sidebarLayout(
    sidebarPanel(
      h3("Boundary Input"),
      fileInput(
        "boundary",
        "Upload boundary (KML, Shapefile .shp, or zipped Shapefile .zip)",
        accept = c(".kml", ".shp", ".zip")
      ),
      helpText("For shapefiles, upload a zipped folder containing .shp, .shx, .dbf, etc."),
      
      hr(),
      h3("Projection & Output"),
      textInput(
        "crs_out",
        "Output EPSG code for area calculation",
        value = "4326" # same as your previous script
      ),
      textInput(
        "outfile",
        "Output shapefile base name",
        value = "RC_Soil_Score"
      ),
      
      hr(),
      actionButton("run", "Run SSURGO Query"),
      br(), br(),
      downloadButton("download_shp", "Download Result (zipped Shapefile)")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("Map", leafletOutput("map_leaflet", height = "500px")),
        tabPanel("Farmland Class", tableOutput("tbl_farmlndcl")),
        tabPanel("Non-Irr Capability", tableOutput("tbl_nirrcapcl")),
        tabPanel("Hydrologic Group", tableOutput("tbl_hydgrp")),
        tabPanel("Drainage Class", tableOutput("tbl_drainagecl")),
        tabPanel("Corn Suitability (Iacornsr)", tableOutput("tbl_Iacornsr")),
        tabPanel("Weighted Iacornsr", tableOutput("tbl_weighted_Iacornsr"))
      )
    )
  )
)

server <- function(input, output, session) {
  
  soil_data <- eventReactive(input$run, {
    req(input$boundary)
    
    # --- 1. Read boundary (KML, Shapefile, or zip) ---
    boundary_path <- input$boundary$datapath
    
    # sf::st_read can directly read .kml, .shp, and many zipped vector sources
    boundary <- st_read(boundary_path, quiet = TRUE)
    
    validate(
      need(
        any(grepl("POLYGON", sf::st_geometry_type(boundary))),
        "Boundary file must contain polygon geometry."
      )
    )
    
    # --- 2. Query SSURGO within bounding box, clip to boundary ---
    bbox      <- st_bbox(boundary)
    bbox_sfc  <- st_as_sfc(bbox)
    bbox_sf   <- st_sf(geometry = bbox_sfc)
    
    ssurgo <- SDA_spatialQuery(bbox_sf, what = "mupolygon")
    validate(need(nrow(ssurgo) > 0, "No SSURGO mapunits found in this extent."))
    
    clipped_soils <- st_intersection(ssurgo, boundary)
    validate(need(nrow(clipped_soils) > 0, "No SSURGO polygons intersect the boundary."))
    
    # --- 3. Pull component and mapunit data for intersecting mukeys ---
    mukeys <- unique(clipped_soils$mukey)
    
    mukey_clause <- paste0(
      "mukey IN (",
      paste(shQuote(mukeys), collapse = ","),
      ")"
    )
    
    # Component query
    q_comp <- paste0("
      SELECT mukey, cokey, compname, comppct_r, majcompflag, drainagecl,
             hydgrp, nirrcapcl, slope_r
      FROM component
      WHERE ", mukey_clause, "
    ")
    comp_data <- SDA_query(q_comp)
    
    # Mapunit query
    q_mu <- paste0("
      SELECT mukey, musym, muname, farmlndcl, Iacornsr
      FROM mapunit
      WHERE ", mukey_clause, "
    ")
    mapunit_data <- SDA_query(q_mu)
    
    validate(need(nrow(comp_data) > 0, "No component records returned."))
    validate(need(nrow(mapunit_data) > 0, "No mapunit records returned."))
    
    # --- 4. Dominant component per mapunit (by comppct_r) ---
    dominant_comp <- comp_data %>%
      group_by(mukey) %>%
      slice_max(order_by = comppct_r, n = 1, with_ties = FALSE) %>%
      ungroup()
    
    mergedSoil <- merge(mapunit_data, dominant_comp, by = "mukey")
    
    # --- 5. Join attributes back to clipped polygons ---
    comp_sf <- left_join(clipped_soils, mergedSoil, by = "mukey")
    
    # Output CRS for area
    crs_out <- suppressWarnings(as.numeric(input$crs_out))
    if (is.na(crs_out)) crs_out <- 4326
    
    comp_sf_aea <- st_transform(comp_sf, crs = crs_out)
    
    # --- 6. Area in acres ---
    comp_sf_aea$area_m2    <- st_area(comp_sf_aea)
    comp_sf_aea$area_acres <- as.numeric(set_units(comp_sf_aea$area_m2, "acres"))
    comp_sf_aea$acres      <- as.numeric(format(comp_sf_aea$area_acres, scientific = FALSE))
    
    # Numeric Iacornsr for mapping and weighting
    comp_sf_aea$Iacornsr_num <- readr::parse_number(as.character(comp_sf_aea$Iacornsr))
    
    dat <- comp_sf_aea
    
    # --- 7. Summaries ---
    # Use Name if present, otherwise just group by the category
    # Farmland class
    summary_farmlndcl <- dat %>%
      st_drop_geometry() %>%
      group_by(across(any_of("Name")), farmlndcl) %>%
      summarise(total_acres = sum(acres, na.rm = TRUE), .groups = "drop") %>%
      pivot_wider(
        names_from  = farmlndcl,
        values_from = total_acres,
        values_fill = 0
      )
    
    # Non-irrigated capability class
    summary_nirrcapcl <- dat %>%
      st_drop_geometry() %>%
      group_by(across(any_of("Name")), nirrcapcl) %>%
      summarise(total_acres = sum(acres, na.rm = TRUE), .groups = "drop") %>%
      pivot_wider(
        names_from  = nirrcapcl,
        values_from = total_acres,
        values_fill = 0
      )
    
    # Hydrologic group
    summary_hydgrp <- dat %>%
      st_drop_geometry() %>%
      group_by(across(any_of("Name")), hydgrp) %>%
      summarise(total_acres = sum(acres, na.rm = TRUE), .groups = "drop") %>%
      pivot_wider(
        names_from  = hydgrp,
        values_from = total_acres,
        values_fill = 0
      )
    
    # Drainage class
    summary_drainagecl <- dat %>%
      st_drop_geometry() %>%
      group_by(across(any_of("Name")), drainagecl) %>%
      summarise(total_acres = sum(acres, na.rm = TRUE), .groups = "drop") %>%
      pivot_wider(
        names_from  = drainagecl,
        values_from = total_acres,
        values_fill = 0
      )
    
    # Iacornsr summary (acres by Iacornsr)
    summary_Iacornsr <- dat %>%
      st_drop_geometry() %>%
      group_by(across(any_of("Name")), Iacornsr) %>%
      summarise(total_acres = sum(acres, na.rm = TRUE), .groups = "drop") %>%
      pivot_wider(
        names_from  = Iacornsr,
        values_from = total_acres,
        values_fill = 0
      )
    
    # Weighted Iacornsr by P_Name (if present)
    weighted_Iacornsr <- dat %>%
      st_drop_geometry() %>%
      group_by(across(any_of("P_Name")), Iacornsr) %>%
      summarise(acres = sum(acres, na.rm = TRUE), .groups = "drop") %>%
      mutate(Iacornsr_num = readr::parse_number(as.character(Iacornsr))) %>%
      group_by(across(any_of("P_Name"))) %>%
      summarise(
        acre_weighted_Iacornsr = sum(Iacornsr_num * acres, na.rm = TRUE) /
          sum(acres, na.rm = TRUE),
        .groups = "drop"
      )
    
    list(
      comp_sf_aea        = dat,
      summary_farmlndcl  = summary_farmlndcl,
      summary_nirrcapcl  = summary_nirrcapcl,
      summary_hydgrp     = summary_hydgrp,
      summary_drainagecl = summary_drainagecl,
      summary_Iacornsr   = summary_Iacornsr,
      weighted_Iacornsr  = weighted_Iacornsr
    )
  })
  
  # --- 8. Leaflet Map ---
  output$map_leaflet <- renderLeaflet({
    dat <- soil_data()$comp_sf_aea
    req(nrow(dat) > 0)
    
    # Transform to WGS84 for leaflet
    dat_ll <- st_transform(dat, 4326)
    
    # Check if we have any usable numeric Iacornsr values
    has_vals <- any(is.finite(dat_ll$Iacornsr_num))
    
    if (!has_vals) {
      # Fallback: just plot polygons in a neutral color
      leaflet(dat_ll) %>%
        addTiles() %>%
        addPolygons(
          fillColor   = "#BDBDBD",
          fillOpacity = 0.5,
          color       = "#444444",
          weight      = 1,
          popup = ~paste0(
            "<strong>mukey: </strong>", mukey, "<br>",
            if ("Name" %in% names(dat_ll)) paste0("<strong>Name: </strong>", Name, "<br>") else "",
            "<strong>Acres: </strong>", round(acres, 1), "<br>",
            if ("farmlndcl" %in% names(dat_ll)) paste0("<strong>Farmland class: </strong>", farmlndcl, "<br>") else ""
          )
        )
    } else {
      # Normal case: color by numeric Iacornsr
      rng <- range(dat_ll$Iacornsr_num, na.rm = TRUE)
      
      pal <- colorNumeric(
        palette  = "YlOrRd",
        domain   = rng,
        na.color = "#BDBDBD"
      )
      
      leaflet(dat_ll) %>%
        addTiles() %>%
        addPolygons(
          fillColor   = ~pal(Iacornsr_num),
          fillOpacity = 0.7,
          color       = "#444444",
          weight      = 1,
          popup = ~paste0(
            "<strong>mukey: </strong>", mukey, "<br>",
            if ("Name" %in% names(dat_ll)) paste0("<strong>Name: </strong>", Name, "<br>") else "",
            "<strong>Acres: </strong>", round(acres, 1), "<br>",
            if ("farmlndcl" %in% names(dat_ll)) paste0("<strong>Farmland class: </strong>", farmlndcl, "<br>") else "",
            "<strong>Iacornsr: </strong>", Iacornsr
          )
        ) %>%
        addLegend(
          "bottomright",
          pal      = pal,
          values   = dat_ll$Iacornsr_num,
          title    = "Iacornsr (numeric)",
          opacity  = 0.7
        )
    }
  })
  
  # --- 9. Tables ---
  output$tbl_farmlndcl <- renderTable({
    soil_data()$summary_farmlndcl
  }, rownames = TRUE)
  
  output$tbl_nirrcapcl <- renderTable({
    soil_data()$summary_nirrcapcl
  }, rownames = TRUE)
  
  output$tbl_hydgrp <- renderTable({
    soil_data()$summary_hydgrp
  }, rownames = TRUE)
  
  output$tbl_drainagecl <- renderTable({
    soil_data()$summary_drainagecl
  }, rownames = TRUE)
  
  output$tbl_Iacornsr <- renderTable({
    soil_data()$summary_Iacornsr
  }, rownames = TRUE)
  
  output$tbl_weighted_Iacornsr <- renderTable({
    soil_data()$weighted_Iacornsr
  }, rownames = TRUE)
  
  # --- 10. Download handler for zipped shapefile ---
  output$download_shp <- downloadHandler(
    filename = function() {
      paste0(input$outfile %||% "RC_Soil_Score", ".zip")
    },
    content = function(file) {
      dat <- soil_data()$comp_sf_aea
      out_base <- input$outfile %||% "RC_Soil_Score"
      
      # Temp directory for shapefile pieces
      tmpdir <- tempdir()
      shpdir <- file.path(tmpdir, out_base)
      
      if (dir.exists(shpdir)) {
        unlink(shpdir, recursive = TRUE, force = TRUE)
      }
      dir.create(shpdir)
      
      # Write shapefile (creates .shp/.dbf/.shx/.prj, etc.)
      shp_path <- file.path(shpdir, paste0(out_base, ".shp"))
      st_write(dat, shp_path, driver = "ESRI Shapefile", delete_dsn = TRUE, quiet = TRUE)
      
      # Zip all shapefile components
      owd <- setwd(shpdir)
      on.exit(setwd(owd), add = TRUE)
      files_to_zip <- list.files(".", full.names = FALSE)
      zipfile <- file.path(tmpdir, paste0(out_base, ".zip"))
      utils::zip(zipfile, files_to_zip)
      
      file.copy(zipfile, file, overwrite = TRUE)
    }
  )
}

shinyApp(ui = ui, server = server)