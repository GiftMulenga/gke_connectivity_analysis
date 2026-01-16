# =============================================================================
# LANDSCAPE FRAGMENTATION ANALYSIS
# =============================================================================
#
# Purpose:
#   Compute FRAGSTATS-equivalent landscape metrics for the Greater Kafue
#   Ecosystem (GKE) across 1984-2024, including GMA-level natural habitat
#   metrics and statistical trend tests.
#
# Features:
#   - Memory-efficient terra operations
#   - Paper-aligned metrics (16 total)
#   - GMA pre-check for empty areas
#   - Robust CRS handling
#   - Publication-ready outputs
#
# Author: Gift Mulenga
# Institution: Copperbelt University, Department of Plant and Environmental Sciences
# Date: 2024
#
# Expected runtime: ~1-2 hours for 5 years + 9 GMAs
# =============================================================================


# =============================================================================
# 1. CONFIGURATION - UPDATE PATHS TO MATCH YOUR SYSTEM
# =============================================================================

# Input raster paths
RASTER_1984 <- "D:/Publication/Habitat Loss in the Greater Kafue Ecosystem/Papers/Updated papers/Paper 5/data/rasters/GKE_1984.tif"
RASTER_1994 <- "D:/Publication/Habitat Loss in the Greater Kafue Ecosystem/Papers/Updated papers/Paper 5/data/rasters/GKE_1994.tif"
RASTER_2004 <- "D:/Publication/Habitat Loss in the Greater Kafue Ecosystem/Papers/Updated papers/Paper 5/data/rasters/GKE_2004.tif"
RASTER_2014 <- "D:/Publication/Habitat Loss in the Greater Kafue Ecosystem/Papers/Updated papers/Paper 5/data/rasters/GKE_2014.tif"
RASTER_2024 <- "D:/Publication/Habitat Loss in the Greater Kafue Ecosystem/Papers/Updated papers/Paper 5/data/rasters/GKE_2024.tif"

# GMA boundaries shapefile
GMA_BOUNDARIES <- "D:/Publication/Habitat Loss in the Greater Kafue Ecosystem/Papers/Updated papers/Paper 5/data/vectors/GMA.shp"

# Output directory
OUTPUT_DIR <- "D:/Publication/Habitat Loss in the Greater Kafue Ecosystem/Papers/Updated papers/Paper 5/output/fragmentation_r_final"

# Raster list for iteration
RASTER_LIST <- list(
  "1984" = RASTER_1984,
  "1994" = RASTER_1994,
  "2004" = RASTER_2004,
  "2014" = RASTER_2014,
  "2024" = RASTER_2024
)


# =============================================================================
# 2. ANALYSIS PARAMETERS
# =============================================================================

# Land cover class definitions
NATURAL_HABITAT_CLASSES <- c(1, 2)  # Forest + Grassland/Wetland
FOREST_CLASS <- 1

# Statistical significance threshold
ALPHA <- 0.05

# Terra temporary directory (use fast disk if available)
terra_temp <- file.path(OUTPUT_DIR, "terra_temp")
dir.create(terra_temp, recursive = TRUE, showWarnings = FALSE)


# =============================================================================
# 3. PACKAGE INSTALLATION AND LOADING
# =============================================================================

required_packages <- c(
  "landscapemetrics", "terra", "sf",
  "dplyr", "tidyr", "ggplot2", "readr",
  "Kendall", "broom"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

suppressPackageStartupMessages({
  library(landscapemetrics)
  library(terra)
  library(sf)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(Kendall)
  library(broom)
})

# Configure terra memory settings
terraOptions(tempdir = terra_temp, memfrac = 0.60)


# =============================================================================
# 4. METRIC DEFINITIONS
# =============================================================================

# Class metrics for full land cover raster
CLASS_METRICS <- c(
  "lsm_c_np",        # Number of Patches
  "lsm_c_pd",        # Patch Density
  "lsm_c_area_mn",   # Mean Patch Area
  "lsm_c_lpi",       # Largest Patch Index
  "lsm_c_te",        # Total Edge
  "lsm_c_ed",        # Edge Density
  "lsm_c_mesh",      # Effective Mesh Size
  "lsm_c_ai"         # Aggregation Index
)

# Landscape-level metrics
LANDSCAPE_METRICS <- c(
  "lsm_l_np",        # Number of Patches
  "lsm_l_pd"         # Patch Density
)

# Natural habitat and GMA-level metrics
HABITAT_METRICS <- c(
  "lsm_c_np",        # Patch proliferation
  "lsm_c_pd",        # Patch density
  "lsm_c_area_mn",   # Mean patch size
  "lsm_c_ed",        # Edge density
  "lsm_c_mesh",      # Effective mesh size
  "lsm_c_ai"         # Aggregation Index
)


# =============================================================================
# 5. OUTPUT DIRECTORY SETUP
# =============================================================================

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTPUT_DIR, "gma_analysis"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTPUT_DIR, "statistical_tests"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTPUT_DIR, "figures"), recursive = TRUE, showWarnings = FALSE)


# =============================================================================
# 6. HELPER FUNCTIONS
# =============================================================================

#' Convert landscapemetrics long format to wide format
#'
#' @param df Data frame in long format
#' @param id_cols Character vector of ID columns to preserve
#' @return Data frame in wide format with metrics as columns
to_wide <- function(df, id_cols) {
  if (is.null(df) || nrow(df) == 0) return(NULL)
  
  df %>%
    dplyr::select(all_of(id_cols), metric, value) %>%
    dplyr::mutate(metric = as.character(metric)) %>%
    tidyr::pivot_wider(names_from = metric, values_from = value)
}


#' Run trend tests for a given metric across years
#'
#' @param df_wide Data frame in wide format with year column
#' @param metric_col Name of the metric column to test
#' @return Data frame with Mann-Kendall and linear regression results
run_trend_tests <- function(df_wide, metric_col) {
  if (is.null(df_wide) || !(metric_col %in% names(df_wide))) return(NULL)
  
  dat <- df_wide %>%
    dplyr::select(year, !!sym(metric_col)) %>%
    dplyr::rename(value = !!sym(metric_col)) %>%
    dplyr::arrange(year) %>%
    tidyr::drop_na()
  
  if (nrow(dat) < 3) return(NULL)
  
  # Mann-Kendall test
  mk <- tryCatch(MannKendall(dat$value), error = function(e) NULL)
  mk_row <- if (!is.null(mk)) {
    tibble(
      metric = metric_col,
      test = "Mann-Kendall",
      tau = mk$tau,
      p_value = mk$sl,
      n = nrow(dat),
      significant = mk$sl < ALPHA,
      trend_direction = ifelse(mk$tau > 0, "increasing", "decreasing")
    )
  } else NULL
  
  # Linear regression
  lm_fit <- tryCatch(lm(value ~ year, data = dat), error = function(e) NULL)
  lm_row <- if (!is.null(lm_fit)) {
    s <- summary(lm_fit)
    tibble(
      metric = metric_col,
      test = "Linear_Regression",
      slope = coef(lm_fit)[2],
      r_squared = s$r.squared,
      p_value = coef(s)[2, 4],
      n = nrow(dat),
      significant = coef(s)[2, 4] < ALPHA,
      trend_direction = ifelse(coef(lm_fit)[2] > 0, "increasing", "decreasing")
    )
  } else NULL
  
  dplyr::bind_rows(mk_row, lm_row)
}


#' Get unique class values from raster without loading full array
#'
#' @param r Terra SpatRaster object
#' @return Character string of comma-separated class values
print_classes_fast <- function(r) {
  fr <- terra::freq(r)
  if (is.null(fr) || nrow(fr) == 0) return("none")
  fr <- fr[!is.na(fr$value), ]
  if (nrow(fr) == 0) return("none")
  paste(sort(fr$value), collapse = ", ")
}


# =============================================================================
# 7. ECOSYSTEM-LEVEL ANALYSIS FUNCTION
# =============================================================================

#' Analyze landscape metrics for a single raster
#'
#' @param raster_path Path to classified raster file
#' @param year Year of the classification
#' @param region_name Name of the study region
#' @return List containing class, landscape, habitat, and forest metrics
analyze_landscape <- function(raster_path, year, region_name = "GKE") {
  cat("\n   Processing:", basename(raster_path), "\n")
  
  r <- rast(raster_path)
  
  cat("      Dimensions:", nrow(r), "x", ncol(r), "\n")
  cat("      Classes:", print_classes_fast(r), "\n")
  
  # Class metrics on original multi-class raster
  cat("      Calculating class metrics...\n")
  class_metrics <- tryCatch(
    calculate_lsm(r, what = CLASS_METRICS),
    error = function(e) {
      cat("      WARNING (class metrics):", conditionMessage(e), "\n")
      NULL
    }
  )
  
  if (!is.null(class_metrics)) {
    class_metrics <- class_metrics %>%
      dplyr::mutate(year = year, region = region_name, metric_type = "class")
  }
  
  # Landscape-level metrics
  cat("      Calculating landscape metrics...\n")
  landscape_metrics <- tryCatch(
    calculate_lsm(r, what = LANDSCAPE_METRICS),
    error = function(e) {
      cat("      WARNING (landscape metrics):", conditionMessage(e), "\n")
      NULL
    }
  )
  if (!is.null(landscape_metrics)) {
    landscape_metrics <- landscape_metrics %>%
      dplyr::mutate(year = year, region = region_name, metric_type = "landscape")
  }
  
  # Natural habitat binary raster
  cat("      Calculating natural habitat metrics...\n")
  habitat_r <- terra::ifel(r %in% NATURAL_HABITAT_CLASSES, 1, 0)
  
  habitat_metrics <- tryCatch(
    calculate_lsm(habitat_r, what = HABITAT_METRICS),
    error = function(e) {
      cat("      WARNING (habitat metrics):", conditionMessage(e), "\n")
      NULL
    }
  )
  if (!is.null(habitat_metrics)) {
    habitat_metrics <- habitat_metrics %>%
      dplyr::filter(class == 1) %>%
      dplyr::mutate(
        year = year,
        region = region_name,
        metric_type = "natural_habitat",
        class = "natural_habitat"
      )
  }
  
  # Forest-only binary raster
  cat("      Calculating forest metrics...\n")
  forest_r <- terra::ifel(r == FOREST_CLASS, 1, 0)
  
  forest_metrics <- tryCatch(
    calculate_lsm(forest_r, what = HABITAT_METRICS),
    error = function(e) {
      cat("      WARNING (forest metrics):", conditionMessage(e), "\n")
      NULL
    }
  )
  if (!is.null(forest_metrics)) {
    forest_metrics <- forest_metrics %>%
      dplyr::filter(class == 1) %>%
      dplyr::mutate(
        year = year,
        region = region_name,
        metric_type = "forest",
        class = "forest"
      )
  }
  
  list(
    class_metrics = class_metrics,
    landscape_metrics = landscape_metrics,
    habitat_metrics = habitat_metrics,
    forest_metrics = forest_metrics
  )
}


# =============================================================================
# 8. GMA-LEVEL ANALYSIS FUNCTION
# =============================================================================

#' Analyze natural habitat metrics for each GMA
#'
#' @param raster_path Path to classified raster file
#' @param gma_sf SF object containing GMA polygons
#' @param year Year of the classification
#' @return Data frame with metrics for all GMAs
analyze_gmas <- function(raster_path, gma_sf, year) {
  cat("\n   GMA-level analysis for year", year, "...\n")
  
  r <- rast(raster_path)
  
  # Identify name field in GMA shapefile
  gma_name_field <- intersect(names(gma_sf), c("GMA_NAME", "NAME", "gma", "GMA"))[1]
  if (is.na(gma_name_field)) gma_name_field <- NULL
  
  all <- list()
  
  for (i in seq_len(nrow(gma_sf))) {
    nm <- if (!is.null(gma_name_field)) {
      as.character(gma_sf[[gma_name_field]][i])
    } else {
      paste0("GMA_", i)
    }
    cat("      Processing:", nm, "\n")
    
    # Transform polygon to raster CRS
    gpoly <- gma_sf[i, ]
    gpoly <- tryCatch(
      st_transform(gpoly, crs(r)),
      error = function(e) gpoly
    )
    
    # Crop and mask raster to GMA extent
    v <- vect(gpoly)
    rr <- tryCatch(crop(r, v), error = function(e) NULL)
    if (is.null(rr)) {
      cat("         Skipping - crop failed\n")
      next
    }
    rr <- tryCatch(mask(rr, v), error = function(e) NULL)
    if (is.null(rr)) {
      cat("         Skipping - mask failed\n")
      next
    }
    
    # Create binary natural habitat raster
    hab <- terra::ifel(rr %in% NATURAL_HABITAT_CLASSES, 1, 0)
    
    # Quick pixel count check
    pix <- tryCatch(
      global(hab == 1, "sum", na.rm = TRUE)[1, 1],
      error = function(e) 0
    )
    if (is.na(pix) || pix < 1000) {
      cat("         Skipping - insufficient habitat pixels\n")
      next
    }
    
    # Calculate metrics
    m <- tryCatch(
      calculate_lsm(hab, what = HABITAT_METRICS),
      error = function(e) {
        cat("         WARNING:", conditionMessage(e), "\n")
        NULL
      }
    )
    if (!is.null(m)) {
      m <- m %>%
        dplyr::filter(class == 1) %>%
        dplyr::mutate(
          year = year,
          gma = nm,
          metric_type = "gma_natural_habitat",
          class = "natural_habitat"
        )
      all[[length(all) + 1]] <- m
    }
  }
  
  if (length(all) > 0) dplyr::bind_rows(all) else NULL
}


# =============================================================================
# 9. MAIN ANALYSIS EXECUTION
# =============================================================================

cat("======================================================================\n")
cat("LANDSCAPE FRAGMENTATION ANALYSIS\n")
cat("======================================================================\n\n")

# Verify input files
cat("Checking input files...\n")
for (yr in names(RASTER_LIST)) {
  p <- RASTER_LIST[[yr]]
  cat(sprintf("  %s: %s\n", yr, ifelse(file.exists(p), "FOUND", "NOT FOUND")))
}
cat(sprintf("  GMA shapefile: %s\n",
            ifelse(file.exists(GMA_BOUNDARIES), "FOUND", "NOT FOUND")))
cat("\n")

# Load GMA boundaries
gma_sf <- NULL
if (file.exists(GMA_BOUNDARIES)) {
  gma_sf <- st_read(GMA_BOUNDARIES, quiet = TRUE)
  cat("Loaded", nrow(gma_sf), "GMAs\n\n")
}

# Initialize result containers
all_class <- list()
all_land  <- list()
all_hab   <- list()
all_for   <- list()
all_gma   <- list()

total_t0 <- Sys.time()

# Process each year
for (yr in names(RASTER_LIST)) {
  p <- RASTER_LIST[[yr]]
  if (!file.exists(p)) {
    cat("Skipping", yr, "- raster not found\n")
    next
  }
  
  cat("\n--------------------------------------------------\n")
  cat("ANALYZING YEAR:", yr, "\n")
  cat("--------------------------------------------------\n")
  
  # Ecosystem-level analysis
  t0 <- Sys.time()
  res <- analyze_landscape(p, as.integer(yr), "GKE")
  cat("   Ecosystem-level time:",
      round(difftime(Sys.time(), t0, units = "mins"), 2), "mins\n")
  
  if (!is.null(res$class_metrics)) {
    all_class[[length(all_class) + 1]] <- res$class_metrics
  }
  if (!is.null(res$landscape_metrics)) {
    all_land[[length(all_land) + 1]] <- res$landscape_metrics
  }
  if (!is.null(res$habitat_metrics)) {
    all_hab[[length(all_hab) + 1]] <- res$habitat_metrics
  }
  if (!is.null(res$forest_metrics)) {
    all_for[[length(all_for) + 1]] <- res$forest_metrics
  }
  
  # GMA-level analysis
  if (!is.null(gma_sf)) {
    t1 <- Sys.time()
    gma_res <- analyze_gmas(p, gma_sf, as.integer(yr))
    cat("   GMA-level time:",
        round(difftime(Sys.time(), t1, units = "mins"), 2), "mins\n")
    if (!is.null(gma_res)) {
      all_gma[[length(all_gma) + 1]] <- gma_res
    }
  }
}

cat("\n==================================================\n")
cat("All years finished.\n")
cat("Total time:",
    round(difftime(Sys.time(), total_t0, units = "mins"), 2), "mins\n")
cat("==================================================\n\n")


# =============================================================================
# 10. SAVE RAW OUTPUTS
# =============================================================================

class_df <- if (length(all_class) > 0) dplyr::bind_rows(all_class) else NULL
land_df  <- if (length(all_land) > 0) dplyr::bind_rows(all_land) else NULL
hab_df   <- if (length(all_hab) > 0) dplyr::bind_rows(all_hab) else NULL
for_df   <- if (length(all_for) > 0) dplyr::bind_rows(all_for) else NULL
gma_df   <- if (length(all_gma) > 0) dplyr::bind_rows(all_gma) else NULL

if (!is.null(class_df)) {
  write_csv(class_df, file.path(OUTPUT_DIR, "class_metrics_all_years.csv"))
}
if (!is.null(land_df)) {
  write_csv(land_df, file.path(OUTPUT_DIR, "landscape_metrics_all_years.csv"))
}
if (!is.null(hab_df)) {
  write_csv(hab_df, file.path(OUTPUT_DIR, "natural_habitat_metrics_all_years.csv"))
}
if (!is.null(for_df)) {
  write_csv(for_df, file.path(OUTPUT_DIR, "forest_metrics_all_years.csv"))
}
if (!is.null(gma_df)) {
  write_csv(gma_df, file.path(OUTPUT_DIR, "gma_analysis/gma_natural_habitat_metrics_all_years.csv"))
}


# =============================================================================
# 11. CREATE PUBLICATION TABLES
# =============================================================================

# GMA comparison table for 2024
if (!is.null(gma_df)) {
  gma_wide <- to_wide(gma_df, id_cols = c("year", "gma", "class"))
  
  if (!is.null(gma_wide)) {
    gma_2024 <- gma_wide %>%
      dplyr::filter(year == 2024) %>%
      dplyr::select(gma, np, pd, area_mn, ed, mesh, ai) %>%
      dplyr::arrange(desc(np))
    
    write_csv(gma_2024, file.path(OUTPUT_DIR, "gma_analysis/Table5_GMA_Metrics_2024.csv"))
    
    gma_all_wide <- gma_wide %>%
      dplyr::select(year, gma, np, pd, area_mn, ed, mesh, ai) %>%
      dplyr::arrange(gma, year)
    
    write_csv(gma_all_wide, file.path(OUTPUT_DIR, "gma_analysis/GMA_Metrics_AllYears_Wide.csv"))
  }
}

# Ecosystem-level natural habitat trends table
if (!is.null(hab_df)) {
  hab_wide <- to_wide(
    hab_df %>% dplyr::mutate(unit = "GKE"),
    id_cols = c("year", "unit", "class")
  )
  
  if (!is.null(hab_wide)) {
    hab_table <- hab_wide %>%
      dplyr::select(year, np, pd, area_mn, ed, mesh, ai) %>%
      dplyr::arrange(year)
    
    write_csv(hab_table, file.path(OUTPUT_DIR, "Table3_NaturalHabitat_Metrics_GKE.csv"))
  }
}


# =============================================================================
# 12. STATISTICAL TREND TESTS
# =============================================================================

if (!is.null(hab_df)) {
  hab_wide <- to_wide(
    hab_df %>% dplyr::mutate(unit = "GKE"),
    id_cols = c("year", "unit", "class")
  )
  
  if (!is.null(hab_wide)) {
    key_metrics <- c("np", "pd", "area_mn", "ed", "mesh", "ai")
    
    trend_rows <- lapply(key_metrics, function(m) run_trend_tests(hab_wide, m))
    trend_df <- dplyr::bind_rows(trend_rows)
    
    if (!is.null(trend_df) && nrow(trend_df) > 0) {
      write_csv(
        trend_df,
        file.path(OUTPUT_DIR, "statistical_tests/Trend_Tests_NaturalHabitat_GKE.csv")
      )
      
      cat("\n--------------------------------------------------\n")
      cat("TREND TEST SUMMARY (Natural Habitat - GKE)\n")
      cat("--------------------------------------------------\n")
      trend_df %>%
        dplyr::filter(test == "Mann-Kendall") %>%
        dplyr::mutate(sig = ifelse(significant, "*", "")) %>%
        dplyr::select(metric, tau, p_value, trend_direction, sig) %>%
        print(n = Inf)
    }
  }
}


# =============================================================================
# 13. PUBLICATION FIGURES
# =============================================================================

# Figure: Natural habitat fragmentation trends
if (!is.null(hab_df)) {
  hab_plot_df <- hab_df %>%
    dplyr::filter(metric %in% c("np", "area_mn", "ed", "mesh")) %>%
    dplyr::mutate(
      metric_label = case_when(
        metric == "np" ~ "Number of Patches",
        metric == "area_mn" ~ "Mean Patch Area (ha)",
        metric == "ed" ~ "Edge Density (m/ha)",
        metric == "mesh" ~ "Effective Mesh Size (ha)"
      ),
      metric_label = factor(metric_label, levels = c(
        "Number of Patches", "Mean Patch Area (ha)",
        "Edge Density (m/ha)", "Effective Mesh Size (ha)"
      ))
    )
  
  p1 <- ggplot(hab_plot_df, aes(x = year, y = value)) +
    geom_line(linewidth = 1, color = "steelblue") +
    geom_point(size = 3, color = "steelblue") +
    facet_wrap(~ metric_label, scales = "free_y", ncol = 2) +
    theme_bw() +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      strip.text = element_text(face = "bold", size = 11),
      axis.title = element_text(size = 11)
    ) +
    labs(
      title = "Natural Habitat Fragmentation Trends (1984-2024)",
      subtitle = "Greater Kafue Ecosystem",
      x = "Year",
      y = "Value"
    )
  
  ggsave(
    filename = file.path(OUTPUT_DIR, "figures/Figure2_Fragmentation_Trends.png"),
    plot = p1,
    width = 10,
    height = 8,
    dpi = 300
  )
  cat("\nSaved: figures/Figure2_Fragmentation_Trends.png\n")
}

# Figure: GMA comparison
if (!is.null(gma_df)) {
  gma_2024_plot <- gma_df %>%
    dplyr::filter(year == 2024, metric %in% c("np", "area_mn", "ed", "mesh")) %>%
    dplyr::mutate(
      metric_label = case_when(
        metric == "np" ~ "Number of Patches",
        metric == "area_mn" ~ "Mean Patch Area (ha)",
        metric == "ed" ~ "Edge Density (m/ha)",
        metric == "mesh" ~ "Effective Mesh Size (ha)"
      )
    )
  
  p2 <- ggplot(gma_2024_plot, aes(x = reorder(gma, -value), y = value, fill = gma)) +
    geom_col(show.legend = FALSE) +
    facet_wrap(~ metric_label, scales = "free", ncol = 2) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      plot.title = element_text(face = "bold", size = 14),
      strip.text = element_text(face = "bold", size = 11)
    ) +
    labs(
      title = "Fragmentation Metrics by GMA (2024)",
      subtitle = "Greater Kafue Ecosystem",
      x = "Game Management Area",
      y = "Value"
    )
  
  ggsave(
    filename = file.path(OUTPUT_DIR, "figures/Figure4_GMA_Comparison_2024.png"),
    plot = p2,
    width = 12,
    height = 10,
    dpi = 300
  )
  cat("Saved: figures/Figure4_GMA_Comparison_2024.png\n")
}


# =============================================================================
# 14. FINAL SUMMARY
# =============================================================================

cat("\n======================================================================\n")
cat("ANALYSIS COMPLETE\n")
cat("======================================================================\n\n")

cat("Output directory:", OUTPUT_DIR, "\n\n")

cat("KEY OUTPUT FILES:\n")
cat("  Tables:\n")
cat("    - Table3_NaturalHabitat_Metrics_GKE.csv\n")
cat("    - gma_analysis/Table5_GMA_Metrics_2024.csv\n")
cat("    - gma_analysis/GMA_Metrics_AllYears_Wide.csv\n\n")

cat("  Raw data:\n")
cat("    - class_metrics_all_years.csv\n")
cat("    - natural_habitat_metrics_all_years.csv\n")
cat("    - forest_metrics_all_years.csv\n")
cat("    - gma_analysis/gma_natural_habitat_metrics_all_years.csv\n\n")

cat("  Statistics:\n")
cat("    - statistical_tests/Trend_Tests_NaturalHabitat_GKE.csv\n\n")

cat("  Figures:\n")
cat("    - figures/Figure2_Fragmentation_Trends.png\n")
cat("    - figures/Figure4_GMA_Comparison_2024.png\n")

cat("\n======================================================================\n")
