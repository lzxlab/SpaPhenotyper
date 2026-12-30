#!/usr/bin/env Rscript
# A synthetic study. All temporary outputs stay under the requested directory.
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
dest <- if (length(args)) args[1] else "out/demo"
config <- if (length(args)>1) args[2] else "configs/study_he.csv"
if (dir.exists(dest) && length(list.files(dest))) stop("Choose a new output folder")
cells <- file.path(dest, "cells")
dir.create(cells, recursive=TRUE, showWarnings=FALSE)
set.seed(1701)
for (slide in c("network", "myeloid", "stromal")) {
  d <- CJ(i=-16:16, j=-16:16)
  d[, `:=`(slide_id=slide, Cell_ID=sprintf("C%04d",.I),
           x=4*((i+17)*7+runif(.N,-0.15,0.15)),
           y=4*((j+17)*7+runif(.N,-0.15,0.15)),
           pannuke_probability=0.91)]
  background <- switch(slide, network="lymphocyte", stromal="caf_like_stroma", myeloid="other_immune")
  d[, final_cell_group:=ifelse(i^2+j^2<=90,"tumor",background)]
  d[i == -14 & j %between% c(-7,7), final_cell_group:="lymphocyte"]
  d[, pannuke_raw_type:=fcase(final_cell_group=="tumor","Neoplastic",
     final_cell_group=="caf_like_stroma","Connective",default="Inflammatory")]
  d[, slide_mpp_um_per_px:=0.25]
  # Include a duplicate anchor and one low-confidence stromal population.
  if (slide=="stromal") d[final_cell_group=="caf_like_stroma" & i<0, pannuke_probability:=0.4]
  d <- rbind(d,copy(d[1])[, Cell_ID:="duplicate_position"])
  d[, c("i","j"):=NULL]
  fwrite(d,file.path(cells,paste0(slide,"_kongnet_anchored_single_cells.csv")))
}
run <- function(script, ...) {
  rc <- system2(file.path(R.home("bin"), "Rscript"), shQuote(c(file.path("scripts", script),...)))
  if(rc != 0) stop("Failed: ",script)
}
metrics <- file.path(dest,"spatial")
run("compute_he2ct_spatial_metrics.R","--input-dir",cells,"--out-dir",metrics,"--thresholds",config)
run("assign_final_spatial_phenotypes.R","--input",file.path(metrics,"he2ct_slide_metrics.csv"),
    "--thresholds",config,"--out",file.path(dest,"phenotypes.csv"))
ans <- fread(file.path(dest,"phenotypes.csv"))
print(ans[,.(slide_id,spatial_profile,LSS_10,LRI_10,LE_CAF_Enrichment,LE_CAF_conf_0p5,spatial_phenotype)])
expect <- c(network="SP1_lymphoid", myeloid="SP2_myeloid", stromal="SP3_stromal")
study <- identical(unique(ans$spatial_profile),"study")
if (study) stopifnot(ans[slide_id=="stromal",LE_CAF_Enrichment > LE_CAF_conf_0p5])
stopifnot(nrow(ans)==3L, all(ans$spatial_phenotype==expect[ans$slide_id]),
          all(ans$n_input_cells==1090), all(ans$duplicate_centroids_removed==as.integer(study)),
          all(ans$n_cells==1090-as.integer(study)), all(ans$distance_status=="ok"),
          all(ans$lymphoid_network_score_10==ans$LSS_10),
          all(abs(ans$LSS_10-ans$lymphoid_component_cells_10/ans$n_cells)<1e-12),
          all(abs(ans$LRI_10-ans$lymphoid_component_cells_10/ans$n_lymphocytes)<1e-12),
          all(ans$LE_cell_n>0), all(ans$LSS_10 < ans$LRI_10))
for (slide in ans$slide_id) {
  for (name in c("synora_boundary","synora_dist2boundary","lymphoid_nodes_10um","lymphoid_edges_10um")) {
    path <- file.path(metrics,"slides",slide,paste0(slide,"_",name,".csv.gz"))
    stopifnot(identical(readBin(path, "raw", 2),as.raw(c(31,139))))
    con <- gzfile(path, "rt")
    lines <- readLines(con)
    close(con)
    stopifnot(length(lines)>1, !startsWith(name,"synora") || length(lines)==1091-as.integer(study))
  }
}
cat("Passed all three branches. Results in", dest,"\n")
