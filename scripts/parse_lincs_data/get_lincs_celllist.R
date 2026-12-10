# Counts, per cell line, the perturbation and control wells that
# get_lincs_exe.R would extract (same selection rule: lincs_select.R), without
# reading any expression. select_lincs_targets.py then maps the perturbations
# to GEM genes (CRISPR/shRNA) and picks the cell lines to extract.
#
# Outputs in --out_dir:
#   pert_counts.tsv  cell, pertname, n_wells, n_batches, timepoints
#   ctrl_counts.tsv  cell, n_ctrl, n_batches
#   selection_log.txt

if(!require(argparser, quietly = T)){
        install.packages("argparser", repos='http://cran.us.r-project.org')
}
library(argparser)
if(!require(BiocManager, quietly = T)){
        install.packages("BiocManager", repos='http://cran.us.r-project.org')
}
if(!require("cmapR", quietly = T)) BiocManager::install("cmapR", update = F)
library(cmapR)
library(data.table)

script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "lincs_select.R"))

# Terminal argument parser
################################################################################
parser <- arg_parser("Count, per cell line, the LINCS wells that get_lincs_exe.R would extract.")

parser <- add_argument(
        parser = parser,
        arg = c(
                "--gctx_pert",
                "--gctx_ctrl",
                "--instinfo",
                "--qc_pass_only",
                "--ctrls_keep",
                "--ctrl_pert_types",
                "--out_dir"
        ),
        help = c(
                "Perturbation GCTX file.",
                "Control GCTX file.",
                "LINCS2020 instinfo_beta.txt (QC flags and pert_type).",
                "Keep only wells with qc_pass == 1 (as get_lincs_exe.R --qc_pass_only).",
                "Optional: control names to keep, separated by commas (e.g. DMSO).",
                "Optional: control instinfo pert_types to keep, separated by commas (e.g. ctl_vector).",
                "Output directory."
        ),
        flag = c(F, F, F, T, F, F, F)
)

parsed <- parse_args(parser)

dir.create(parsed$out_dir, recursive = TRUE, showWarnings = FALSE)

# Load metadata
################################################################################

message("Loading perturbation metadata...")
metDat_pert <- read_gctx_meta(parsed$gctx_pert, dim = "column")
message("Loading control metadata...")
metDat_ctrl <- read_gctx_meta(parsed$gctx_ctrl, dim = "column")

ii <- load_instinfo(parsed$instinfo)
metDat_pert$batch <- lincs_batch(metDat_pert$id)
metDat_ctrl$batch <- lincs_batch(metDat_ctrl$id)
metDat_pert <- annotate_instinfo(metDat_pert, ii)
metDat_ctrl <- annotate_instinfo(metDat_ctrl, ii)
rm(ii)

# Select (all cell lines at once: batches are cell-specific)
################################################################################

sel <- select_lincs_samples(metDat_pert, metDat_ctrl, cell = NULL, perts = NULL,
                            ctrls_keep = split_arg(parsed$ctrls_keep),
                            ctrl_pert_types = split_arg(parsed$ctrl_pert_types),
                            qc_pass_only = parsed$qc_pass_only)
message(paste(c("Sample selection (all cell lines):", sel$log), collapse = "\n  "))
writeLines(c(sprintf("gctx_pert: %s", parsed$gctx_pert),
             sprintf("gctx_ctrl: %s", parsed$gctx_ctrl),
             sprintf("qc_pass_only: %s; ctrls_keep: %s; ctrl_pert_types: %s",
                     parsed$qc_pass_only, parsed$ctrls_keep, parsed$ctrl_pert_types),
             sel$log),
           file.path(parsed$out_dir, "selection_log.txt"))

p <- as.data.table(metDat_pert[sel$idx_pert, c("cell", "pertname", "batch", "timepoint")])
ctl <- as.data.table(metDat_ctrl[sel$idx_ctrl, c("batch", "timepoint")])
# the cell of a control batch, from its perturbation wells (batch ids carry the
# cell name with suffixes, e.g. A375.311)
ctl[, cell := p$cell[match(batch, p$batch)]]

pert_counts <- p[, .(n_wells = .N, n_batches = uniqueN(batch),
                     timepoints = paste(sort(unique(timepoint)), collapse = "|")),
                 by = .(cell, pertname)]
ctrl_counts <- ctl[, .(n_ctrl = .N, n_batches = uniqueN(batch)), by = cell]

fwrite(pert_counts[order(cell, pertname)], file.path(parsed$out_dir, "pert_counts.tsv"), sep = "\t")
fwrite(ctrl_counts[order(cell)], file.path(parsed$out_dir, "ctrl_counts.tsv"), sep = "\t")
message(sprintf("%d cell lines, %d cell x perturbation pairs written to %s",
                uniqueN(pert_counts$cell), nrow(pert_counts), parsed$out_dir))
