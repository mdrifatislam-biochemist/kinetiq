# Export published experimental datasets from R packages to CSV files.
#
# Sources (downloaded as .rda files from the read-only GitHub mirrors of the
# R sources and CRAN packages; see validation/README.md for full citations):
#   Puromycin  R 'datasets' package   (wch/r-source, src/library/datasets/data/Puromycin.R)
#   ONPG, TcTS 'renz' package v0.2.1  (cran/renz, data/ONPG.rda, data/TcTS.rda)
#   ryegrass   'drc' package          (DoseResponse/drc, data/ryegrass.rda)
#
# Usage (from the repository root, with the .rda files in DIR):
#   Rscript validation/scripts/export_datasets.R DIR

args <- commandArgs(trailingOnly = TRUE)
src <- if (length(args)) args[1] else "."
out <- "validation/data"

header <- function(lines, file) writeLines(paste("#", lines), file)

write_csv <- function(df, name, comments) {
  path <- file.path(out, paste0(name, ".csv"))
  con <- file(path, "w")
  header(comments, con)
  write.csv(df, con, row.names = FALSE)
  close(con)
  cat("wrote", path, "\n")
}

# --- Puromycin: one file per state --------------------------------------
pur <- datasets::Puromycin
for (st in levels(pur$state)) {
  d <- pur[pur$state == st, ]
  write_csv(data.frame(`substrate (ppm)` = d$conc, `rate (counts/min/min)` = d$rate, check.names = FALSE),
            paste0("puromycin_", st),
            c(paste("Puromycin data,", st, "cells. Treloar (1974); Bates & Watts (1988) Appendix A1.3."),
              "Redistributed from the R 'datasets' package (GPL-2 | GPL-3)."))
}

# --- ONPG: one file per student group -----------------------------------
load(file.path(src, "ONPG.rda"))
units <- c(v1 = "uM/min", v2 = "uM/min", v7 = "uM/min", v8 = "uM/min",
           v3 = "mM/min", v4 = "mM/min", v5 = "mM/min", v6 = "mM/min")
for (g in paste0("v", 1:8)) {
  df <- data.frame(ONPG$ONPG, ONPG[[g]])
  names(df) <- c("substrate (mM)", paste0("rate (", units[[g]], ")"))
  write_csv(df, paste0("onpg_group", substring(g, 2)),
            c(paste("Beta-galactosidase initial rates vs ONPG, student group", substring(g, 2), "(University of Malaga)."),
              "Redistributed from the R package 'renz' v0.2.1, J. C. Aledo (GPL >= 2)."))
}

# --- TcTS: one file per acceptor (lactose) concentration ------------------
load(file.path(src, "TcTS.rda"))
for (b in sort(unique(TcTS$b))) {
  d <- TcTS[TcTS$b == b, ]
  write_csv(data.frame(`substrate (mM)` = d$a, `rate (mM/min)` = d$rate, check.names = FALSE),
            paste0("tcts_lactose_", format(b, scientific = FALSE)),
            c(paste0("T. cruzi trans-sialidase: rate vs donor (p-nitrophenyl alpha-sialoside) at ", b, " mM lactose."),
              "Biochemistry 2008, 47, 3507-3512 (PMID 18284211).",
              "Redistributed from the R package 'renz' v0.2.1, J. C. Aledo (GPL >= 2)."))
}

# --- ryegrass dose-response ----------------------------------------------
load(file.path(src, "ryegrass.rda"))
write_csv(data.frame(`concentration (mM)` = ryegrass$conc, `response (cm)` = ryegrass$rootl, check.names = FALSE),
          "ryegrass",
          c("Ryegrass root length vs ferulic acid. Inderjit, Streibig & Olofsdotter (2002) Physiol. Plant. 114:422-428.",
            "Redistributed from the R package 'drc' (GPL-2)."))
