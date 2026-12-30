#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(magrittr)
  library(deldir)
})

# Load the same in-memory Synora functions without installing the full package.
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
synora_dir <- file.path(dirname(normalizePath(script_file)), "..", "synora")
source(file.path(synora_dir, "GetBoundary.R"))
source(file.path(synora_dir, "GetDist2Boundary.R"))

args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  index <- match(flag, args)
  if (is.na(index) || index == length(args)) {
    return(default)
  }
  args[[index + 1L]]
}

input_dir <- get_arg("--input-dir")
input_file <- get_arg("--input-file")
output_dir <- get_arg("--out-dir")
max_slides <- as.integer(get_arg("--max-slides", "0"))
default_mpp <- as.numeric(get_arg("--default-mpp-um", NA_real_))
skip_existing <- tolower(get_arg("--skip-existing", "false")) == "true"
config_path <- get_arg("--thresholds")
profile <- "study"
if (!is.null(config_path)) {
  cfg <- fread(config_path)
  if ("spatial_profile" %in% names(cfg)) profile <- unique(cfg$spatial_profile)
}
if (length(profile) != 1L || !profile %in% c("study", "scanner"))
  stop("Expected one spatial_profile of study or scanner")
study <- profile == "study"

boundary_radius_um <- as.numeric(get_arg("--boundary-radius-um", "20"))
nest_specificity <- as.numeric(get_arg("--nest-specificity", "0.25"))
boundary_specificity <- as.numeric(get_arg("--boundary-specificity", "0.05"))

tile_length_um <- as.numeric(get_arg("--tile-length-um", "500"))
tile_overlap_um <- as.numeric(get_arg("--tile-overlap-um", "50"))
lymphoid_edge_um <- as.numeric(get_arg("--lymphoid-edge-um", "10"))
min_component_size <- as.integer(get_arg("--min-component-size", "10"))

caf_prob_threshold <- as.numeric(get_arg("--caf-prob-threshold", "0.5"))
min_le_fraction <- as.numeric(get_arg("--min-le-fraction", "0.01"))
insufficient_le_value <- as.numeric(get_arg("--insufficient-le-value", "0"))

if ((is.null(input_dir) && is.null(input_file)) || is.null(output_dir)) {
  stop("Required: --input-dir or --input-file, and --out-dir <output root>")
}
if (!is.null(input_dir) && !dir.exists(input_dir)) {
  stop("Input directory not found: ", input_dir)
}
if (!is.null(input_file) && !file.exists(input_file)) {
  stop("Input file not found: ", input_file)
}

if (lymphoid_edge_um != 10 || caf_prob_threshold != 0.5 || min_component_size != 10L)
  stop("Expected a 10 um edge limit, minimum size 10 and confidence threshold 0.5.")

safe_div <- function(numerator, denominator, unavailable = NA_real_) {
  ifelse(
    is.na(denominator) | denominator == 0,
    unavailable,
    numerator / denominator
  )
}

atomic_fwrite <- function(dt, path, sep = ",") {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- file.path(
    dirname(path),
    sprintf(".%s.tmp.%d", basename(path), Sys.getpid())
  )
  on.exit(unlink(temporary), add = TRUE)
  fwrite(dt, temporary, sep = sep, compress = if (endsWith(path, ".gz")) "gzip" else "none")
  if (file.exists(path)) {
    unlink(path)
  }
  if (!file.rename(temporary, path)) {
    stop("Could not publish output: ", path)
  }
  path
}

resolve_numeric_value <- function(values, default, label) {
  values <- suppressWarnings(as.numeric(values))
  values <- values[is.finite(values)]
  if (length(values) == 0) {
    return(default)
  }
  unique_values <- unique(values)
  if (length(unique_values) > 1) {
    stop(
      "Multiple ", label, " values found in one slide table: ",
      paste(unique_values, collapse = ", ")
    )
  }
  unique_values[[1]]
}

make_unique_coordinates <- function(dt, x_col, y_col) {
  out <- copy(dt)
  out[, coordinate_n := .N, by = c(x_col, y_col)]
  out[, coordinate_rank := seq_len(.N), by = c(x_col, y_col)]
  out[coordinate_n > 1L, `:=`(
    offset = (coordinate_rank - (coordinate_n + 1) / 2) * 1e-4
  )]
  out[is.na(offset), offset := 0]
  out[, (x_col) := get(x_col) + offset]
  out[, (y_col) := get(y_col) - offset]
  out[, c("coordinate_n", "coordinate_rank", "offset") := NULL]
  out
}

normalize_annotation <- function(x) {
  out <- as.character(x)
  out[out %in% c("Boundary_Inner", "Boundary_Outer")] <- "Boundary"
  out
}

prepare_cells <- function(path) {
  dt <- fread(path, keepLeadingZeros = TRUE)

  required <- c("slide_id", "x", "y", "pannuke_raw_type", "pannuke_probability", "final_cell_group")
  missing_columns <- setdiff(required, names(dt))
  if (length(missing_columns) > 0) {
    stop(
      "Missing required columns in ", path, ": ",
      paste(missing_columns, collapse = ", ")
    )
  }

  id_column <- intersect(
    c("pannuke_annotation_id", "annotation_id", "Cell_ID"),
    names(dt)
  )
  if (length(id_column) == 0) {
    dt[, Cell_ID := sprintf("cell_%09d", .I)]
  } else {
    setnames(dt, id_column[[1]], "Cell_ID")
  }

  dt[, slide_id := as.character(slide_id)]
  if (uniqueN(dt$slide_id) != 1L || anyNA(dt$slide_id) ||
      any(dt$slide_id %in% c("", ".", "..")) || any(grepl("[/\\\\]",dt$slide_id))) {
    stop("Expected exactly one slide_id in ", path)
  }
  dt[, Cell_ID := as.character(Cell_ID)]
  if (anyNA(dt$Cell_ID) || any(!nzchar(dt$Cell_ID)) || anyDuplicated(dt$Cell_ID)) {
    stop("Cell_ID must be unique in ", path)
  }
  dt[, x := as.numeric(x)]
  dt[, y := as.numeric(y)]
  dt[, pannuke_probability := as.numeric(pannuke_probability)]
  dt[, final_cell_group := as.character(final_cell_group)]
  dt[final_cell_group == "stromal_like", final_cell_group := "caf_like_stroma"]
  if (any(!is.finite(dt$x) | !is.finite(dt$y))) stop("Invalid cell coordinates")
  if (any(!is.finite(dt$pannuke_probability[dt$final_cell_group == "caf_like_stroma"])))
    stop("Stromal cells require PanNuke probabilities")

  mpp_columns <- intersect(
    c("slide_mpp_um_per_px", "slide_mpp_used", "slide_mpp"),
    names(dt)
  )
  mpp <- default_mpp
  if (length(mpp_columns) > 0) {
    mpp <- resolve_numeric_value(dt[[mpp_columns[[1]]]], default_mpp, "MPP")
  }
  if (!is.finite(mpp) || mpp <= 0) {
    stop("Invalid slide MPP in ", path, ": ", mpp)
  }

  dt[, x_um := x * mpp]
  dt[, y_um := y * mpp]
  dt[, tumor_binary := as.integer(final_cell_group == "tumor")]
  dt[, slide_mpp_um_per_px := mpp]
  dt
}

compute_synora_tables <- function(dt) {
  boundary_input <- copy(dt)[
    ,
    .(Cell_ID, X_work = x_um, Y_work = y_um, CT = tumor_binary)
  ]
  boundary_input <- make_unique_coordinates(boundary_input, "X_work", "Y_work")

  boundary <- tryCatch(
    as.data.table(
      GetBoundary(
        INPUT = as.data.frame(boundary_input),
        CELL_ID_COLUMN = "Cell_ID",
        X_POSITION = "X_work",
        Y_POSITION = "Y_work",
        INPUT_COLUMN = "CT",
        RADIUS = boundary_radius_um,
        NEST_SPECIFICITY = nest_specificity,
        BOUNDARY_SPECIFICITY = boundary_specificity,
        NEST_MIN_SIZE = 5, DENOISE = TRUE, STRATIFY_BOUNDARY = !study
      )
    ),
    error = function(error) stop("GetBoundary failed: ", conditionMessage(error))
  )
  if (!"SynoraAnnotation" %in% names(boundary) || nrow(boundary) != nrow(dt))
    stop("Invalid Synora output")
  boundary[, SynoraAnnotationNormalized := normalize_annotation(SynoraAnnotation)]
  if (sum(boundary$SynoraAnnotationNormalized == "Boundary", na.rm = TRUE) < 5L) {
    distance <- copy(boundary)
    distance[, Distance2Boundary := NA_real_]
    return(
      list(
        boundary = boundary,
        distance = distance,
        distance_status = "unavailable_fewer_than_five_boundary_cells"
      )
    )
  }
  distance_status <- "ok"
  distance_input <- make_unique_coordinates(
    copy(boundary)[, .(Cell_ID, X_work, Y_work, SynoraAnnotationNormalized)],
    "X_work",
    "Y_work"
  )
  distance <- tryCatch(
    as.data.table(
      GetDist2Boundary(
        INPUT = as.data.frame(distance_input),
        CELL_ID_COLUMN = "Cell_ID",
        X_POSITION = "X_work",
        Y_POSITION = "Y_work",
        COMPARTMENT_COLUMN = "SynoraAnnotationNormalized",
        ANNO_OF_BOUNDARY = "Boundary", K = 5
      )
    ),
    error = function(error) {
      distance_status <<- paste0("unavailable: ", conditionMessage(error))
      fallback <- copy(boundary)
      fallback[, Distance2Boundary := NA_real_]
      fallback
    }
  )

  list(boundary = boundary, distance = distance, distance_status = distance_status)
}

assign_compartments <- function(boundary, distance) {
  distance_lookup <- distance[
    ,
    .(Cell_ID, Distance2Boundary = as.numeric(Distance2Boundary))
  ]
  out <- merge(
    copy(boundary),
    distance_lookup,
    by = "Cell_ID",
    all.x = TRUE,
    sort = FALSE
  )
  out[, SynoraAnnotation := normalize_annotation(SynoraAnnotation)]
  out[, Layer := fifelse(
    is.finite(Distance2Boundary) & Distance2Boundary >= 0,
    pmin(Distance2Boundary %/% 10, 10),
    fifelse(
      is.finite(Distance2Boundary) & Distance2Boundary < 0,
      pmax(Distance2Boundary %/% 10 + 1, -10),
      NA_real_
    )
  )]
  out[SynoraAnnotation == "Noise", Layer := NA_real_]
  out[, SA := fcase(
    SynoraAnnotation == "Noise", "Noise",
    is.finite(Layer) & Layer %in% c(-1, 0, 1), "LE",
    is.finite(Layer) & Layer > 1, "Tumor",
    is.finite(Layer) & Layer < -1, "Stroma",
    SynoraAnnotation == "Nest", "Tumor",
    SynoraAnnotation == "Outside", "Stroma",
    default = NA_character_
  )]
  out[]
}

compute_le_caf_metrics <- function(compartment_table, dt, input_n=nrow(dt)) {
  lookup <- dt[
    ,
    .(
      Cell_ID,
      final_cell_group,
      pannuke_probability
    )
  ]
  out <- merge(compartment_table, lookup, by = "Cell_ID", all.x = TRUE, sort = FALSE)
  le_fraction <- safe_div(sum(out$SA == "LE", na.rm = TRUE), input_n, 0)
  le_cell_n <- sum(out$SA == "LE", na.rm = TRUE)
  caf_in_le_n <- sum(
    out$SA == "LE" &
      out$final_cell_group == "caf_like_stroma" &
      is.finite(out$pannuke_probability) &
      out$pannuke_probability >= caf_prob_threshold,
    na.rm = TRUE
  )
  le_caf_raw <- safe_div(caf_in_le_n, le_cell_n, 0)
  stromal_n <- sum(out$SA == "LE" & out$final_cell_group == "caf_like_stroma", na.rm = TRUE)
  stromal_fraction <- safe_div(stromal_n, le_cell_n, 0)
  le_caf_score <- fifelse(
    is.na(le_fraction) | le_fraction < min_le_fraction,
    insufficient_le_value,
    if (study) stromal_fraction else le_caf_raw
  )

  list(
    table = out,
    metrics = data.table(
      LE_fraction = le_fraction,
      LE_cell_n = le_cell_n,
      CAF_in_LE_n = stromal_n,
      LE_CAF_Raw = stromal_fraction,
      CAF_in_LE_n_conf_0p5 = caf_in_le_n,
      LE_CAF_conf_0p5 = le_caf_raw,
      LE_CAF_Enrichment = le_caf_score,
      LE_metric_status = fifelse(
        is.na(le_fraction) | le_fraction < min_le_fraction,
        "insufficient_leading_edge",
        "ok"
      )
    )
  )
}

find_components <- function(node_ids, edge_table) {
  n <- length(node_ids)
  parent <- seq_len(n)
  rank <- integer(n)

  find_root <- function(index) {
    while (parent[[index]] != index) {
      parent[[index]] <<- parent[[parent[[index]]]]
      index <- parent[[index]]
    }
    index
  }

  union_nodes <- function(a, b) {
    root_a <- find_root(a)
    root_b <- find_root(b)
    if (root_a == root_b) {
      return(invisible(NULL))
    }
    if (rank[[root_a]] < rank[[root_b]]) {
      parent[[root_a]] <<- root_b
    } else if (rank[[root_a]] > rank[[root_b]]) {
      parent[[root_b]] <<- root_a
    } else {
      parent[[root_b]] <<- root_a
      rank[[root_a]] <<- rank[[root_a]] + 1L
    }
    invisible(NULL)
  }

  if (nrow(edge_table) > 0L) {
    from_ids <- match(edge_table$from, node_ids)
    to_ids <- match(edge_table$to, node_ids)
    if (anyNA(from_ids) || anyNA(to_ids)) stop("Unexpected graph endpoint")
    for (row_index in seq_len(nrow(edge_table))) {
      union_nodes(from_ids[[row_index]], to_ids[[row_index]])
    }
  }

  roots <- vapply(seq_len(n), find_root, integer(1))
  component_id <- match(roots, unique(roots))
  component_size <- tabulate(component_id, nbins = max(component_id))
  data.table(
    Cell_ID = node_ids,
    component_id = component_id,
    component_size = component_size[component_id]
  )
}

compute_lymphoid_metrics <- function(dt, edge_threshold_um, output_tag) {
  lymphocytes <- dt[
    final_cell_group == "lymphocyte" &
      is.finite(x_um) &
      is.finite(y_um),
    .(Cell_ID, x = x_um, y = y_um)
  ]
  if (nrow(lymphocytes)) lymphocytes <- make_unique_coordinates(lymphocytes, "x", "y")
  # In the study, other nuclei constrain Delaunay adjacency before edge filtering.
  sites <- if (study) dt[, .(Cell_ID, x=x_um, y=y_um)] else lymphocytes

  empty_result <- function() {
    nodes <- copy(lymphocytes)
    nodes[, `:=`(
      component_id = NA_integer_,
      component_size = 0L,
      reticulated = FALSE
    )]
    list(
      metrics = data.table(
        LSS = 0,
        LRI = if (nrow(nodes) > 0L) 0 else NA_real_,
        LymAbund = safe_div(nrow(nodes), nrow(dt), 0),
        lymphoid_component_cells = 0L,
        lymphoid_component_count = 0L
      ),
      nodes = nodes,
      edges = data.table(
        from = character(),
        to = character(),
        distance_um = numeric()
      )
    )
  }

  if (nrow(lymphocytes) < 3L) {
    result <- empty_result()
    setnames(
      result$metrics,
      c(
        paste0("LSS_", output_tag),
        paste0("LRI_", output_tag),
        "LymAbund",
        paste0("lymphoid_component_cells_", output_tag),
        paste0("lymphoid_component_count_", output_tag)
      )
    )
    return(result)
  }

  bbox <- sites[
    ,
    .(
      xmin = min(x),
      xmax = max(x),
      ymin = min(y),
      ymax = max(y)
    )
  ]
  step <- tile_length_um - tile_overlap_um
  if (step <= 0) {
    stop("tile-length-um must be greater than tile-overlap-um")
  }
  x_centers <- seq(
    bbox$xmin + tile_length_um / 2,
    bbox$xmax + tile_length_um / 2,
    by = step
  )
  y_centers <- seq(
    bbox$ymin + tile_length_um / 2,
    bbox$ymax + tile_length_um / 2,
    by = step
  )
  tiles <- CJ(x_center = x_centers, y_center = y_centers)
  tiles[, `:=`(
    tile_id = .I,
    xmin = x_center - tile_length_um / 2 - tile_overlap_um / 2,
    xmax = x_center + tile_length_um / 2 + tile_overlap_um / 2,
    ymin = y_center - tile_length_um / 2 - tile_overlap_um / 2,
    ymax = y_center + tile_length_um / 2 + tile_overlap_um / 2
  )]

  edge_list <- vector("list", nrow(tiles))
  for (tile_index in seq_len(nrow(tiles))) {
    tile <- tiles[tile_index]
    subset <- sites[
      x >= tile$xmin &
        x <= tile$xmax &
        y >= tile$ymin &
        y <= tile$ymax
    ]
    if (nrow(subset) < 3L) {
      next
    }
    result <- tryCatch(
      deldir::deldir(
        x = subset$x,
        y = subset$y,
        rw = c(tile$xmin, tile$xmax, tile$ymin, tile$ymax)
      ),
      error = function(error) stop("Delaunay calculation failed: ", conditionMessage(error))
    )
    if (is.null(result) || is.null(result$delsgs) || nrow(result$delsgs) == 0L) {
      next
    }
    edges <- as.data.table(result$delsgs)[
      ,
      .(
        from = subset$Cell_ID[ind1],
        to = subset$Cell_ID[ind2],
        x1,
        y1,
        x2,
        y2
      )
    ]
    edges[, edge_a := pmin(from, to)]
    edges[, edge_b := pmax(from, to)]
    edges[, distance_um := sqrt((x1 - x2)^2 + (y1 - y2)^2)]
    edges <- edges[distance_um < edge_threshold_um]
    if (study) edges <- edges[from %chin% lymphocytes$Cell_ID & to %chin% lymphocytes$Cell_ID]
    edges <- unique(edges, by = c("edge_a", "edge_b"))
    if (nrow(edges) > 0L) {
      edge_list[[tile_index]] <- edges[
        ,
        .(from = edge_a, to = edge_b, distance_um)
      ]
    }
  }

  edges <- rbindlist(edge_list, use.names = TRUE, fill = TRUE)
  if (nrow(edges) > 0L) {
    edges <- unique(edges, by = c("from", "to"))
  } else {
    edges <- data.table(from = character(), to = character(), distance_um = numeric())
  }

  components <- find_components(lymphocytes$Cell_ID, edges)
  nodes <- merge(
    lymphocytes,
    components,
    by = "Cell_ID",
    all.x = TRUE,
    sort = FALSE
  )
  nodes[, reticulated := is.finite(component_size) & component_size >= min_component_size]

  reticulated_n <- sum(nodes$reticulated, na.rm = TRUE)
  lymphocyte_n <- nrow(nodes)
  metrics <- data.table(
    LSS_10 = safe_div(reticulated_n, nrow(dt), 0),
    LRI_10 = safe_div(reticulated_n, lymphocyte_n, NA_real_),
    LymAbund = safe_div(lymphocyte_n, nrow(dt), 0),
    lymphoid_component_cells_10 = reticulated_n,
    lymphoid_component_count_10 = uniqueN(
      nodes$component_id[nodes$reticulated & is.finite(nodes$component_id)]
    )
  )
  list(metrics = metrics, nodes = nodes, edges = edges)
}

process_slide <- function(path, output_root) {
  dt <- prepare_cells(path)
  input_n <- nrow(dt)
  if (study) dt <- unique(dt, by=c("x_um","y_um"))
  slide_id <- unique(dt$slide_id)[[1]]
  slide_output_dir <- file.path(output_root, "slides", slide_id)
  dir.create(slide_output_dir, recursive = TRUE, showWarnings = FALSE)

  synora <- compute_synora_tables(dt)
  compartments <- assign_compartments(synora$boundary, synora$distance)
  le_caf <- compute_le_caf_metrics(compartments, dt, input_n)
  lymphoid_10 <- compute_lymphoid_metrics(dt, lymphoid_edge_um, "10")

  total_cells <- nrow(dt)
  lymphocyte_n <- sum(dt$final_cell_group == "lymphocyte", na.rm = TRUE)
  caf_like_n <- sum(dt$final_cell_group == "caf_like_stroma", na.rm = TRUE)
  tumor_n <- sum(dt$final_cell_group == "tumor", na.rm = TRUE)
  other_cell_n <- total_cells - lymphocyte_n - caf_like_n - tumor_n

  metrics <- data.table(
    slide_id = slide_id,
    source_cell_table = normalizePath(path, winslash = "/", mustWork = TRUE),
    slide_mpp_um_per_px = unique(dt$slide_mpp_um_per_px),
    n_cells = total_cells,
    n_input_cells = input_n,
    duplicate_centroids_removed = input_n - total_cells,
    spatial_profile = profile,
    n_lymphocytes = lymphocyte_n,
    n_caf_like_stroma = caf_like_n,
    n_tumor = tumor_n,
    n_other_cells = other_cell_n,
    distance_status = synora$distance_status
  )
  metrics <- cbind(metrics, lymphoid_10$metrics, le_caf$metrics)
  if (synora$distance_status != "ok" || metrics$LE_cell_n == 0L)
    metrics[, `:=`(LE_CAF_conf_0p5 = NA_real_, LE_CAF_Raw = NA_real_, LE_CAF_Enrichment = NA_real_)]
  metrics[, lymphoid_network_score_10 := LSS_10]
  metrics[, `:=`(synora_version = "1.3.0", boundary_k = 5L, nest_min_size = 5L,
                denoise = TRUE, tile_length_um = tile_length_um, tile_overlap_um = tile_overlap_um)]
  metrics[, lymphoid_edge_um_10 := lymphoid_edge_um]
  metrics[, min_lymphoid_component_size := min_component_size]
  metrics[, boundary_radius_um := boundary_radius_um]
  metrics[, nest_specificity := nest_specificity]
  metrics[, boundary_specificity := boundary_specificity]
  metrics[, caf_probability_threshold := caf_prob_threshold]
  metrics[, min_le_fraction := min_le_fraction]

  boundary_path <- file.path(
    slide_output_dir,
    paste0(slide_id, "_synora_boundary.csv.gz")
  )
  distance_path <- file.path(
    slide_output_dir,
    paste0(slide_id, "_synora_dist2boundary.csv.gz")
  )
  lymphoid_nodes_path <- file.path(
    slide_output_dir,
    paste0(slide_id, "_lymphoid_nodes_10um.csv.gz")
  )
  lymphoid_edges_path <- file.path(
    slide_output_dir,
    paste0(slide_id, "_lymphoid_edges_10um.csv.gz")
  )
  metrics_path <- file.path(
    slide_output_dir,
    paste0(slide_id, "_slide_metrics.csv")
  )

  atomic_fwrite(as.data.table(synora$boundary), boundary_path)
  atomic_fwrite(as.data.table(synora$distance), distance_path)
  atomic_fwrite(as.data.table(lymphoid_10$nodes), lymphoid_nodes_path)
  atomic_fwrite(as.data.table(lymphoid_10$edges), lymphoid_edges_path)
  atomic_fwrite(metrics, metrics_path)
  metrics
}

if (!is.null(input_file)) {
  cell_tables <- input_file
} else {
  cell_tables <- list.files(
    input_dir,
    pattern = "(_kongnet_anchored_single_cells|_pannuke_anchored_refined_cells|_selected_subset)\\.csv$",
    recursive = TRUE,
    full.names = TRUE
  )
}
cell_tables <- sort(normalizePath(cell_tables, winslash = "/", mustWork = TRUE))
if (length(cell_tables) == 0L) {
  stop("No supported cell tables found under ", input_dir)
}
if (max_slides > 0L) {
  cell_tables <- head(cell_tables, max_slides)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
metrics_list <- vector("list", length(cell_tables))
for (index in seq_along(cell_tables)) {
  message(sprintf("[%d/%d] %s", index, length(cell_tables), basename(cell_tables[[index]])))
  detected_slide_id <- sub(
    "(_kongnet_anchored_single_cells|_pannuke_anchored_refined_cells|_selected_subset)\\.csv$",
    "",
    basename(cell_tables[[index]])
  )
  existing_metrics_path <- file.path(
    output_dir,
    "slides",
    detected_slide_id,
    paste0(detected_slide_id, "_slide_metrics.csv")
  )
  if (skip_existing && file.exists(existing_metrics_path) && file.info(existing_metrics_path)$size > 0L) {
    message("  Reusing existing metrics: ", existing_metrics_path)
    metrics_list[[index]] <- fread(existing_metrics_path)
    if (!identical(metrics_list[[index]]$spatial_profile, profile))
      stop("Cached metrics have a different or unknown spatial profile. Choose a fresh directory.")
    next
  }
  metrics_list[[index]] <- tryCatch(
    process_slide(cell_tables[[index]], output_dir),
    error = function(error) {
      data.table(
        slide_id = sub(
          "(_kongnet_anchored_single_cells|_pannuke_anchored_refined_cells|_selected_subset)\\.csv$",
          "",
          basename(cell_tables[[index]])
        ),
        source_cell_table = cell_tables[[index]],
        status = "failed",
        error = conditionMessage(error)
      )
    }
  )
}

batch_metrics <- rbindlist(metrics_list, use.names = TRUE, fill = TRUE)
combined_path <- file.path(output_dir, "he2ct_slide_metrics.csv")
atomic_fwrite(batch_metrics, combined_path)
cat("Combined metrics:", combined_path, "\n")


if ("status" %in% names(batch_metrics) && any(batch_metrics$status == "failed",na.rm = TRUE))
  stop("One or more slides failed. Review the error column in ", combined_path)
if (anyDuplicated(batch_metrics$slide_id)) stop("Duplicate slide ID in batch")
