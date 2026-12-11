# Extract perturbation data from A549 lung cancer cell line to assess if 
# the inferred metabolic alterations obtained with LINCS + GEMs constraining
# match the observed in the study by Schuhknecht et al.
# (https://doi.org/10.1038/s41587-024-02524-5)

if(!require(argparser, quietly = T)){
        install.packages("argparser", repos='http://cran.us.r-project.org')
}
library(argparser)
if(!require(BiocManager, quietly = T)){
        install.packages("BiocManager", repos='http://cran.us.r-project.org')
}
if(!require("cmapR", quietly = T)) BiocManager::install("cmapR", update = F)
library(cmapR)
library(plotUtils)

# Sample selection rule, shared with get_lincs_celllist.R
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(script_dir, "lincs_select.R"))

writeCsvFst <- function(df, file, rowNames = T, colNames = T){
        if(rowNames){
                rn <- rownames(df)
                df <- data.table::data.table(df)
                df[, V1 := rn]
                data.table::setcolorder(df, c("V1", setdiff(names(df), "V1")))
        }else{
                df <- data.table::data.table(df)
        }
        data.table::fwrite(df, file, col.names = colNames)
}

# Writes cbind(mat_pert, mat_ctrl) with a V1 column of gene ids, in blocks of
# genes, without building the combined matrix or a full data.table copy.
writeExprBlocks <- function(mat_pert, mat_ctrl, file, block = 1000){
        genes <- rownames(mat_pert)
        for (start in seq(1, length(genes), by = block)){
                idx <- start:min(start + block - 1, length(genes))
                df <- data.table::data.table(
                        V1 = genes[idx],
                        mat_pert[idx, , drop = FALSE],
                        mat_ctrl[idx, , drop = FALSE]
                )
                data.table::fwrite(df, file, append = start > 1, col.names = start == 1)
        }
}

# Terminal argument parser
################################################################################
parser <- arg_parser("Extract data from a given cell type into csv files.")

parser <- add_argument(
        parser = parser,
        arg = c(
                "--gctx_pert",
                "--gctx_ctrl",
                "--cell",
                "--ctrls_keep",
                "--drugs",
                "--instinfo",
                "--qc_pass_only",
                "--ctrl_pert_types",
                "--out_dir"
        ),
        help = c(
                "Perturbation GCTX file.",
                "Perturbation GCTX file.",
                "The cell type to be extracted.",
                "Optional argument, one or more control types, separated by commas, to further filter the controls (e.g. DMSO,noPert)",
                "Optional argument, a CSV file (index + column pert) with the perturbations (pertname: drugs, or target genes for CRISPR/shRNA) to be retained (instead of keeping all).",
                "Optional argument, LINCS2020 instinfo_beta.txt: adds its qc_pass column to mdat.csv (matched on sample_id = GCTX column id).",
                "Keep only wells with qc_pass == 1 in --instinfo (perturbations and controls; wells with blank or missing QC are dropped too).",
                "Optional, needs --instinfo: keep only controls of these instinfo pert_types, separated by commas (e.g. ctl_vector for CRISPR/shRNA, ctl_vehicle for drugs).",
                "Output directory where placing the results."
        ),
        flag = c(F, F, F, F, F, F, T, F, F)
)

parsed <- parse_args(parser)

# Directory stuff
################################################################################
gctxFile_pert <- parsed$gctx_pert
gctxFile_ctrl <- parsed$gctx_ctrl
cell <- parsed$cell
drugs_f <- parsed$drugs
ctrls_keep <- parsed$ctrls_keep
instinfo_f <- parsed$instinfo
qc_pass_only <- parsed$qc_pass_only
ctrl_pert_types <- split_arg(parsed$ctrl_pert_types)
out_dir <- parsed$out_dir

if ((qc_pass_only || !is.null(ctrl_pert_types)) && is.na(instinfo_f)){
        stop("--qc_pass_only and --ctrl_pert_types need --instinfo")
}

#gctxFile_pert <- "/scratch/users/gsantamaria/test_large_files/data/perturbation/lincs/cp_predicted_RNAseq_profiles.gctx"
#gctxFile_ctrl <- "/scratch/users/gsantamaria/test_large_files/data/perturbation/lincs/ctl_predicted_RNAseq_profiles.gctx"
#cell <- "A549"
#ctrls_keep <- "DMSO"
#drugs_f <- "/home/users/gsantamaria/projects/metabo_pert/data/LINCS/common_drugs_lincs_info.csv"
#out_dir <- "/home/users/gsantamaria/projects/metabo_pert/data/LINCS"

ctrls_keep <- split_arg(ctrls_keep)


# Load data
################################################################################

message("Loading perturbation metadata...")
metDat_pert <- read_gctx_meta(gctxFile_pert, dim = "column")
message("Loading control metadata...")
metDat_ctrl <- read_gctx_meta(gctxFile_ctrl, dim = "column")

# Batch (as in Ma'ayan's data) and, with --instinfo, LINCS well QC and pert_type
# (the Ma'ayan predicted profiles include wells that failed QC)
ii <- if (is.na(instinfo_f)) NULL else load_instinfo(instinfo_f)
metDat_pert$batch <- lincs_batch(metDat_pert$id)
metDat_ctrl$batch <- lincs_batch(metDat_ctrl$id)
metDat_pert <- annotate_instinfo(metDat_pert, ii)
metDat_ctrl <- annotate_instinfo(metDat_ctrl, ii)
metDat_pert <- fill_timepoint(metDat_pert, ii)
metDat_ctrl <- fill_timepoint(metDat_ctrl, ii)
rm(ii)

# Filter data (rule in lincs_select.R, shared with get_lincs_celllist.R)
################################################################################

if (!cell %in% metDat_pert$cell){
        stop(sprintf("Cell %s not found in the perturbation metadata.", cell))
}

perts <- NULL
if (!is.na(drugs_f)){
        perts <- read.csv(drugs_f, row.names = 1)$pert
}

sel <- select_lincs_samples(metDat_pert, metDat_ctrl, cell = cell, perts = perts,
                            ctrls_keep = ctrls_keep, ctrl_pert_types = ctrl_pert_types,
                            qc_pass_only = qc_pass_only)
message(paste(c(sprintf("Sample selection for %s:", cell), sel$log), collapse = "\n  "))
idxs_pert <- sel$idx_pert
idxs_ctrl <- sel$idx_ctrl

gctx_pert_filt <- parse_gctx(gctxFile_pert, cid = idxs_pert)
gctx_ctrl_filt <- parse_gctx(gctxFile_ctrl, cid = idxs_ctrl)

# Generate output files
################################################################################

# Merge controls and perts
mat_pert <- gctx_pert_filt@mat
mdat_pert <- gctx_pert_filt@cdesc

mdat_pert$batch <- sapply(
        gctx_pert_filt@cdesc$id,
        function(x) paste(
                strsplit(
                        x, split = "_"
                )[[1]][1:3],
                collapse = "_"
        )
)

mdat_pert$exper_group <- "pert"
mdat_pert$qc_pass <- metDat_pert$qc_pass[match(mdat_pert$id, metDat_pert$id)]
mdat_pert$pert_type <- metDat_pert$pert_type[match(mdat_pert$id, metDat_pert$id)]
mdat_pert$timepoint <- metDat_pert$timepoint[match(mdat_pert$id, metDat_pert$id)]

mat_ctrl <- gctx_ctrl_filt@mat
mdat_ctrl <- gctx_ctrl_filt@cdesc
mdat_ctrl$batch <- sapply(
        gctx_ctrl_filt@cdesc$id,
        function(x) paste(
                strsplit(
                        x, split = "_"
                )[[1]][1:3],
                collapse = "_"
        )
)
mdat_ctrl$exper_group <- "ctrl"
mdat_ctrl$qc_pass <- metDat_ctrl$qc_pass[match(mdat_ctrl$id, metDat_ctrl$id)]
mdat_ctrl$pert_type <- metDat_ctrl$pert_type[match(mdat_ctrl$id, metDat_ctrl$id)]
mdat_ctrl$timepoint <- metDat_ctrl$timepoint[match(mdat_ctrl$id, metDat_ctrl$id)]

pert_batches <- unique(mdat_pert$batch)
ctrl_batches <- unique(mdat_ctrl$batch)

# Batches without controls were already removed before reading the matrices
stopifnot(all(pert_batches %in% ctrl_batches))

# Genes must be in the same order in both matrices (they are combined by position)
if (!identical(rownames(mat_pert), rownames(mat_ctrl))){
        if (!setequal(rownames(mat_pert), rownames(mat_ctrl))){
                stop("Perturbation and control GCTX files have different genes.")
        }
        message("Control genes are in a different order: reordering them.")
        mat_ctrl <- mat_ctrl[rownames(mat_pert), , drop = FALSE]
}

cols_2add <- colnames(mdat_pert)[
        !colnames(mdat_pert) %in% colnames(mdat_ctrl)
]

# Add columns missing in ctrl metadata
cols_2add <- data.frame(
        matrix(
                nrow = nrow(mdat_ctrl),
                ncol = length(cols_2add),
                dimnames = list(rownames(mdat_ctrl), cols_2add)
        )
)

mdat_ctrl <- cbind.data.frame(mdat_ctrl, cols_2add)[, colnames(mdat_pert)]

mdat_all <- rbind.data.frame(
        mdat_pert,
        mdat_ctrl
)

mdat_all$cell_type_fine <- sapply(
        mdat_all$batch,
        function(x) strsplit(x, split = "_")[[1]][2]
)

mdat_all$perturbation <- paste(
        mdat_all$pertname,
        mdat_all$dose,
        mdat_all$timepoint,
        sep = "_"
)

# Save results
writeExprBlocks(mat_pert, mat_ctrl, file = file.path(out_dir, "expr.csv"))
writeCsvFst(mdat_all, file = file.path(out_dir, "mdat.csv"))