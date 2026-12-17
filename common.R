# Shared helpers for DKA-MS1. Run scripts from the repository directory.
# All input files and generated results must remain outside the repository.
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(ggplot2)
})

repo <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
root_config <- Sys.getenv("DKA_MS1_ROOT")
if (!nzchar(root_config)) {
  stop("Set DKA_MS1_ROOT to an existing, private directory outside the repository.")
}
root <- normalizePath(root_config, winslash = "/", mustWork = TRUE)
if (!dir.exists(root) || root == repo || startsWith(root, paste0(repo, "/"))) {
  stop("DKA_MS1_ROOT must be a private directory outside the repository.")
}
for (x in c("derived", "qc", "outputs", "figures")) {
  dir.create(file.path(root, x), showWarnings = FALSE, recursive = TRUE)
}
out <- function(x, name) write_csv(x, file.path(root, name), na = "NA")
note <- function(x, name) writeLines(x, file.path(root, name))
src <- function(name) {
  p <- file.path(root, "inputs", name)
  if (!file.exists(p)) stop("Missing private input: ", name)
  p
}
files <- c(infusion = "infusion_rates.xlsx", labs = "serial_labs.xlsx",
           presentation = "presentation_labs.xlsx", historical = "demographics.xlsx")
read_source <- function(key) read_excel(src(files[[key]]))
read_private <- function(name, columns, col_types) {
  x <- read_csv(src(name), col_types = col_types, show_col_types = FALSE)
  stopifnot(all(columns %in% names(x)), nrow(x) > 0L)
  x[, columns, drop = FALSE]
}
# Excel timestamps are timezone-free wall-clock values. Keep a uniform UTC-like
# computational clock without claiming they are actual UTC instants or applying DST.
stamp <- function(x) as.POSIXct(x,tz='UTC')
safe_min <- function(x) if(all(is.na(x))) NA_real_ else min(x,na.rm=TRUE)
safe_max <- function(x) if(all(is.na(x))) NA_real_ else max(x,na.rm=TRUE)
q <- function(x,p) if(all(is.na(x))) NA_real_ else unname(quantile(x,p,na.rm=TRUE,type=7))
summary_num <- function(x) tibble(n=sum(!is.na(x)),median=q(x,.5),Q1=q(x,.25),Q3=q(x,.75),minimum=safe_min(x),maximum=safe_max(x))
load_analysis <- function() readRDS(file.path(root,'derived/analysis_objects.rds'))
identify <- function(d) {
 if('id'%in%names(d)) d<-d %>% rename(source_id=id)
 d %>% left_join(cohort_map(),by='ptid')
}
save_plot <- function(p,name,w=10,h=9) {
 ggsave(file.path(root,'outputs',paste0(name,'.pdf')),p,width=w,height=h,device=grDevices::pdf,useDingbats=FALSE)
 ggsave(file.path(root,'outputs',paste0(name,'.png')),p,width=w,height=h,dpi=220,bg='white',device=ragg::agg_png)
}
