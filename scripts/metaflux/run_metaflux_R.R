################################################################################
####################----------------------------------------####################
##########----------            MetaboReprogram             ----------##########
# Run the ORIGINAL METAFlux R package (Huang et al. 2023, Nat Commun 14:4883;  #
# github.com/KChen-lab/METAFlux) on a genes x samples expression matrix.       #
#                                                                              #
# Why this exists next to run_metaflux.py: the Python reimplementation follows #
# the package's math, but runs on the repository's newer Human-GEM, whose      #
# biomass needs tissue-specific enzymes (CYP26 retinoid hydroxylation, CYP24A1,#
# ...). Under METAFlux's bounds an unexpressed enzyme closes its reaction, so  #
# most NCI-60 lines make no biomass and every flux is 0. The package bundles   #
# its own model (13,082 reactions, HMR ids, objective biomass_human), media    #
# and solver settings: this script runs the published method as published, so #
# any difference from the paper comes from the expression input alone.        #
#                                                                              #
# Steps, all from the package:                                                 #
#   calculate_reaction_score(expr)   MRAS (gene / no. of reactions; AND = min, #
#                                    OR = sum; per-sample max scaling)         #
#   compute_flux(mras, medium)       QP: min 1/2||v||^2 - 10000 v_biomass,     #
#                                    S v = 0, MRAS bounds, medium lb = -1;     #
#                                    OSQP, eps 1e-4                            #
#                                                                              #
# Input: genes x samples CSV, first column the gene id. The package wants      #
# current HGNC symbols (it has QARS1, EPRS1, MT-ND1...), non-negative,         #
# normalised (e.g. log-transformed) values. With --id_type ensembl (default)   #
# Ensembl ids are converted to current symbols with the HGNC table; duplicated #
# symbols keep the row with the highest mean.                                  #
#                                                                              #
# Outputs in --out_dir, named <name>_...:                                      #
#   _mras.csv      reaction scores (reactions x samples)                       #
#   _flux.csv      fluxes (13,082 reactions x samples, HMR ids)                #
#   _summary.csv   per sample: biomass flux, glucose and lactate exchange      #
#                                                                              #
# The package and osqp are installed in a separate library (default            #
# ~/R/metaflux_lib), not in the conda environment's own library:               #
#   remotes::install_github("KChen-lab/METAFlux", lib = "~/R/metaflux_lib")    #
################################################################################

library(argparser)

parser <- arg_parser("Run the METAFlux R package on an expression matrix.")
parser <- add_argument(parser, "--expr", help = "genes x samples CSV (first column: gene id)")
parser <- add_argument(parser, "--id_type", default = "ensembl", help = "ensembl or symbol")
parser <- add_argument(parser, "--hgnc", default = NA, help = "hgnc_complete_set.txt (needed for --id_type ensembl)")
parser <- add_argument(parser, "--gem_genes", default = NA,
                       help = paste("Human-GEM model/genes.tsv: a second Ensembl -> symbol source, for the genes where",
                                    "HGNC and Human-GEM use different Ensembl ids (SOD2, SLC37A4, ...)"))
parser <- add_argument(parser, "--medium", default = "cell_medium",
                       help = "cell_medium (the paper's cell-line medium) or human_blood")
parser <- add_argument(parser, "--lib", default = "~/R/metaflux_lib", help = "R library holding METAFlux and osqp")
parser <- add_argument(parser, "--name", default = NA, help = "output prefix (default: expression file name)")
parser <- add_argument(parser, "--out_dir", help = "output directory")
args <- parse_args(parser)

.libPaths(c(path.expand(args$lib), .libPaths()))
suppressPackageStartupMessages({
    library(METAFlux)
    library(data.table)
})
dir.create(args$out_dir, recursive = TRUE, showWarnings = FALSE)
name <- if (is.na(args$name)) sub("\\.csv$", "", basename(args$expr)) else args$name
name <- paste0(name, "_metaflux_R_", args$medium)

# Expression -> current symbols
################################################################################
message("Loading expression from ", args$expr)
dt <- fread(args$expr)
ids <- dt[[1]]
expr <- as.matrix(dt[, -1, with = FALSE])
rownames(expr) <- ids
if (any(expr < 0, na.rm = TRUE)) stop("negative expression values: METAFlux needs non-negative input")

pkg_genes <- rownames(METAFlux:::gene_num)

if (args$id_type == "ensembl") {
    if (is.na(args$hgnc)) stop("--hgnc is needed with --id_type ensembl")
    hgnc <- fread(args$hgnc, select = c("symbol", "prev_symbol", "alias_symbol", "ensembl_gene_id"))
    hgnc <- hgnc[ensembl_gene_id != "" & !is.na(ensembl_gene_id)]
    ens <- rownames(expr)
    # 1. current HGNC symbol
    sym <- hgnc$symbol[match(ens, hgnc$ensembl_gene_id)]
    message(sprintf("%d of %d Ensembl ids have a current HGNC symbol", sum(!is.na(sym)), length(sym)))
    # 2. the package uses symbols of its own era: for package genes still unmatched, try every other name of
    #    each measured gene (HGNC previous and alias symbols, Human-GEM's own symbol) and take it when it
    #    points to exactly one measured gene that has no package symbol yet
    names_of <- split(c(hgnc$symbol, unlist(strsplit(hgnc$prev_symbol, "|", fixed = TRUE)),
                        unlist(strsplit(hgnc$alias_symbol, "|", fixed = TRUE))),
                      c(hgnc$ensembl_gene_id,
                        rep(hgnc$ensembl_gene_id, lengths(strsplit(hgnc$prev_symbol, "|", fixed = TRUE))),
                        rep(hgnc$ensembl_gene_id, lengths(strsplit(hgnc$alias_symbol, "|", fixed = TRUE)))))
    if (!is.na(args$gem_genes)) {
        # fill = TRUE: some rows of genes.tsv have fewer fields, and fread would otherwise stop there
        gg <- fread(args$gem_genes, fill = TRUE)[, c("genes", "geneSymbols"), with = FALSE]
        for (i in seq_len(nrow(gg))) names_of[[gg$genes[i]]] <- unique(c(names_of[[gg$genes[i]]], gg$geneSymbols[i]))
    }
    unmatched <- setdiff(pkg_genes, sym)
    free <- ens[is.na(sym) | !(sym %in% pkg_genes)]          # measured genes not yet used for a package gene
    hits <- lapply(unmatched, function(g) free[vapply(free, function(e) g %in% names_of[[e]], logical(1))])
    one <- lengths(hits) == 1
    fill <- setNames(unlist(hits[one]), unmatched[one])
    fill <- fill[!duplicated(fill)]
    if (length(fill)) {
        message(sprintf("%d package genes matched through previous / alias / Human-GEM symbols: %s", length(fill),
                        paste(sprintf("%s=%s", names(fill), sym[match(fill, ens)]), collapse = ", ")))
        sym[match(fill, ens)] <- names(fill)
    }
    expr <- expr[!is.na(sym), , drop = FALSE]
    sym <- sym[!is.na(sym)]
    # one row per symbol: the row with the highest mean
    o <- order(-rowMeans(expr, na.rm = TRUE))
    expr <- expr[o, , drop = FALSE]
    sym <- sym[o]
    keep <- !duplicated(sym)
    expr <- expr[keep, , drop = FALSE]
    rownames(expr) <- sym[keep]
} else if (args$id_type != "symbol") {
    stop("--id_type must be ensembl or symbol")
}
expr[is.na(expr)] <- 0
found <- pkg_genes %in% rownames(expr)
message(sprintf("%d of %d METAFlux genes measured (%.1f%%); missing, e.g.: %s", sum(found), length(pkg_genes),
                100 * mean(found), paste(head(pkg_genes[!found], 15), collapse = ", ")))

# METAFlux
################################################################################
medium <- switch(args$medium,
                 cell_medium = { data("cell_medium", package = "METAFlux", envir = environment()); cell_medium },
                 human_blood = { data("human_blood", package = "METAFlux", envir = environment()); human_blood },
                 stop("--medium must be cell_medium or human_blood"))
message(sprintf("Medium %s: %d exchange reactions", args$medium, nrow(medium)))

t0 <- Sys.time()
mras <- calculate_reaction_score(expr)
message(sprintf("MRAS: %.0f s", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
fwrite(as.data.frame(mras), file.path(args$out_dir, paste0(name, "_mras.csv")), row.names = TRUE)

t0 <- Sys.time()
flux <- compute_flux(mras = mras, medium = medium)
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
message(sprintf("Fluxes: %.0f s (%.1f s per sample)", secs, secs / ncol(mras)))
fwrite(as.data.frame(flux), file.path(args$out_dir, paste0(name, "_flux.csv")), row.names = TRUE)

# Per-sample summary: biomass and the two exchanges every flux comparison starts from
################################################################################
row_of <- function(id) if (id %in% rownames(flux)) flux[id, ] else rep(NA_real_, ncol(flux))
summ <- data.frame(sample = colnames(flux),
                   biomass = row_of("biomass_human"),
                   glucose_HMR_9034 = row_of("HMR_9034"),
                   lactate_HMR_9135 = row_of("HMR_9135"))
fwrite(summ, file.path(args$out_dir, paste0(name, "_summary.csv")))
message(sprintf("biomass flux: %d of %d samples > 0; median %.3g", sum(summ$biomass > 1e-9, na.rm = TRUE),
                nrow(summ), median(summ$biomass, na.rm = TRUE)))
message("written to ", args$out_dir)
