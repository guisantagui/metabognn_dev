# Sample selection shared by get_lincs_exe.R (extraction of one cell line) and
# get_lincs_celllist.R (which cell lines / perturbations to extract), so that
# both apply the same rule:
#   1. perturbation wells of the cell line (and of the --drugs/perturbation list);
#   2. if qc_pass_only: wells with LINCS2020 qc_pass == "1" (instinfo_beta.txt);
#      blank or missing QC counts as failed (e.g. plates XPR038-047, all blank);
#   3. controls of the perturbation batches, optionally only some control names
#      (ctrls_keep, e.g. DMSO) and/or instinfo pert_types (e.g. ctl_vector),
#      and QC-passing if qc_pass_only;
#   4. perturbation wells of batches left without controls are dropped.
# The batch is the first 3 fields of the well id (as in Ma'ayan's CycleGAN data).

lincs_batch <- function(ids){
        vapply(strsplit(ids, split = "_", fixed = TRUE),
               function(x) paste(x[1:3], collapse = "_"), character(1))
}

# id -> qc_pass and pert_type from instinfo_beta.txt (character; "" -> NA)
load_instinfo <- function(instinfo_f){
        message(sprintf("Loading QC flags and perturbation types from %s", instinfo_f))
        ii <- data.table::fread(instinfo_f, select = c("sample_id", "qc_pass", "pert_type"),
                                colClasses = "character")
        ii$qc_pass[ii$qc_pass == ""] <- NA_character_
        data.frame(qc_pass = ii$qc_pass, pert_type = ii$pert_type,
                   row.names = ii$sample_id, stringsAsFactors = FALSE)
}

annotate_instinfo <- function(mdat, ii){
        if (is.null(ii)){
                mdat$qc_pass <- NA_character_
                mdat$pert_type <- NA_character_
        }else{
                m <- match(mdat$id, rownames(ii))
                mdat$qc_pass <- ii$qc_pass[m]
                mdat$pert_type <- ii$pert_type[m]
        }
        mdat
}

# metDat_pert / metDat_ctrl: GCTX column metadata, annotated with batch, qc_pass
# and pert_type. cell = NULL keeps all cell lines (used to count them).
# Returns the row indices kept in each, and a log of what each step removed.
select_lincs_samples <- function(metDat_pert, metDat_ctrl, cell = NULL, perts = NULL,
                                 ctrls_keep = NULL, ctrl_pert_types = NULL,
                                 qc_pass_only = FALSE){
        log <- character(0)
        passes <- function(m) !is.na(m$qc_pass) & m$qc_pass == "1"

        keep_p <- rep(TRUE, nrow(metDat_pert))
        if (!is.null(cell)) keep_p <- keep_p & metDat_pert$cell == cell
        if (!is.null(perts)) keep_p <- keep_p & metDat_pert$pertname %in% perts
        log <- c(log, sprintf("%d perturbation wells of the cell line(s)/perturbation list", sum(keep_p)))
        if (qc_pass_only){
                fail <- keep_p & !passes(metDat_pert)
                log <- c(log, sprintf("%d of them fail QC (or have no QC flag): removed", sum(fail)))
                keep_p <- keep_p & !fail
        }

        keep_c <- metDat_ctrl$batch %in% unique(metDat_pert$batch[keep_p])
        if (!is.null(ctrls_keep)){
                miss <- setdiff(ctrls_keep, metDat_ctrl$pertname)
                if (length(miss) > 0) warning(sprintf("Control names not in the control metadata: %s",
                                                      paste(miss, collapse = ", ")), call. = FALSE)
                keep_c <- keep_c & metDat_ctrl$pertname %in% ctrls_keep
        }
        if (!is.null(ctrl_pert_types)){
                keep_c <- keep_c & !is.na(metDat_ctrl$pert_type) & metDat_ctrl$pert_type %in% ctrl_pert_types
        }
        log <- c(log, sprintf("%d control wells in those batches (of the requested names/types)", sum(keep_c)))
        if (qc_pass_only){
                fail <- keep_c & !passes(metDat_ctrl)
                log <- c(log, sprintf("%d of them fail QC (or have no QC flag): removed", sum(fail)))
                keep_c <- keep_c & !fail
        }

        no_ctrl <- keep_p & !metDat_pert$batch %in% unique(metDat_ctrl$batch[keep_c])
        log <- c(log, sprintf("%d perturbation wells in batches without (kept) controls: removed", sum(no_ctrl)))
        keep_p <- keep_p & !no_ctrl

        log <- c(log, sprintf("kept: %d perturbation and %d control wells", sum(keep_p), sum(keep_c)))
        list(idx_pert = which(keep_p), idx_ctrl = which(keep_c), log = log)
}

split_arg <- function(x){
        if (is.null(x) || length(x) == 0 || is.na(x) || x == "") return(NULL)
        strsplit(x, split = ",", fixed = TRUE)[[1]]
}
