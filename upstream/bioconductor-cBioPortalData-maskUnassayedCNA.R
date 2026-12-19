#' Mask silent unassayed discrete CNA zeros using a study's gene panel matrix
#'
#' Proposed non-breaking reference helper for waldronlab/cBioPortalData
#' (companion to cBioPortal/cbioportal-core#244 and Supercell Program 9 M3/M4).
#'
#' In multi-panel targeted clinical cohorts (MSK-IMPACT, Dana-Farber DFCI-ONCOPANEL,
#' hybrid ctDNA+tissue studies), data_cna.txt encodes unassayed off-panel genes as 0
#' (diploid) rather than NA, while data_gene_panel_matrix.txt (already stored by
#' cBioDataPack() in metadata(mae)$gene_panel_matrix) records each sample's panel.
#'
#' @param cna_mat Numeric or integer matrix (genes x samples) of discrete CNA calls.
#' @param sample_panels Named character vector mapping sample IDs -> gene panel IDs.
#' @param panel_genes Named list mapping gene panel ID -> character vector of HUGO symbols.
#' @param alias_guard Logical(1). When TRUE (default), skips masking any gene that has
#'   >=1 empirical non-zero CNA call on an unassayed panel (protecting HUGO renames
#'   such as WHSC1L1/NSD3 from false masking).
#' @return A list with elements:
#'   - `matrix`: masked matrix with verified unassayed 0 cells converted to NA
#'   - `summary`: list of aggregate audit counts (silent_zeros_masked, genes_masked,
#'     genes_skipped_alias_guard, panels_used)
mask_cna_matrix_by_panel <- function(
    cna_mat,
    sample_panels,
    panel_genes,
    alias_guard = TRUE
) {
    if (!is.matrix(cna_mat)) {
        stop("'cna_mat' must be a matrix (genes x samples).")
    }
    genes <- rownames(cna_mat)
    samples <- colnames(cna_mat)
    if (is.null(genes) || is.null(samples)) {
        stop("'cna_mat' must have row names (gene symbols) and column names (sample IDs).")
    }

    genes_upper <- toupper(trimws(genes))
    panel_sets <- lapply(panel_genes, function(g) unique(toupper(trimws(as.character(g)))))

    sample_panel_vec <- unname(as.character(sample_panels[samples]))
    valid_panels <- intersect(unique(sample_panel_vec[!is.na(sample_panel_vec)]), names(panel_sets))

    out <- cna_mat
    total_masked <- 0L
    genes_masked <- 0L
    genes_skipped_alias <- character(0)

    if (length(valid_panels) < 1L) {
        return(list(
            matrix = out,
            summary = list(
                silent_zeros_masked = 0L,
                genes_masked = 0L,
                genes_skipped_alias_guard = character(0),
                panels_used = character(0)
            )
        ))
    }

    # Precompute sample indices per valid panel
    panel_cols <- lapply(stats::setNames(valid_panels, valid_panels), function(pid) {
        which(!is.na(sample_panel_vec) & sample_panel_vec == pid)
    })

    for (gi in seq_along(genes_upper)) {
        sym <- genes_upper[gi]
        off_cols <- integer(0)
        on_cols <- integer(0)
        for (pid in valid_panels) {
            cols <- panel_cols[[pid]]
            if (sym %in% panel_sets[[pid]]) {
                on_cols <- c(on_cols, cols)
            } else {
                off_cols <- c(off_cols, cols)
            }
        }
        if (length(off_cols) == 0L || length(on_cols) == 0L) {
            next
        }
        vals <- out[gi, off_cols]
        is_na <- is.na(vals)
        is_zero <- !is_na & (vals == 0)
        is_nonzero <- !is_na & (vals != 0)

        if (isTRUE(alias_guard) && any(is_nonzero)) {
            genes_skipped_alias <- c(genes_skipped_alias, genes[gi])
            next
        }
        n_mask <- sum(is_zero)
        if (n_mask > 0L) {
            out[gi, off_cols[is_zero]] <- NA
            total_masked <- total_masked + as.integer(n_mask)
            genes_masked <- genes_masked + 1L
        }
    }

    list(
        matrix = out,
        summary = list(
            silent_zeros_masked = total_masked,
            genes_masked = genes_masked,
            genes_skipped_alias_guard = genes_skipped_alias,
            panels_used = valid_panels
        )
    )
}

#' Bioconductor MultiAssayExperiment wrapper for cBioPortalData::cBioDataPack()
#'
#' Reads metadata(mae)$gene_panel_matrix (already retained by cBioDataPack()),
#' resolves panel gene lists via cBioPortalData::getGenePanels() or a supplied
#' panel_genes list, and masks verified unassayed off-panel 0 cells in the
#' discrete CNA assay to NA.
#'
#' @param mae A MultiAssayExperiment object returned by cBioDataPack().
#' @param api Optional cBioPortal API object from cBioPortalData::cBioPortal().
#' @param assay_name Character(1) assay name for discrete CNA (default "cna").
#' @param panel_genes Optional named list of panelId -> character vector of HUGO symbols.
#' @param alias_guard Logical(1) HUGO alias guard (default TRUE).
#' @return Updated MultiAssayExperiment with masked CNA assay and audit summary in metadata.
maskUnassayedCNA <- function(
    mae,
    api = NULL,
    assay_name = "cna",
    panel_genes = NULL,
    alias_guard = TRUE
) {
    if (!requireNamespace("MultiAssayExperiment", quietly = TRUE) ||
        !requireNamespace("SummarizedExperiment", quietly = TRUE) ||
        !requireNamespace("S4Vectors", quietly = TRUE)) {
        stop("Bioconductor packages MultiAssayExperiment, SummarizedExperiment, and S4Vectors are required.")
    }
    md <- S4Vectors::metadata(mae)
    gpm <- md[["gene_panel_matrix"]]
    if (is.null(gpm)) {
        warning("No 'gene_panel_matrix' found in metadata(mae); returning mae unchanged.")
        return(mae)
    }
    if (!assay_name %in% names(mae)) {
        stop(sprintf("Assay '%s' not found in MultiAssayExperiment.", assay_name))
    }

    cna_col <- grep("cna", colnames(gpm), ignore.case = TRUE, value = TRUE)[1L]
    id_col <- grep("sample_id", colnames(gpm), ignore.case = TRUE, value = TRUE)[1L]
    if (is.na(cna_col) || is.na(id_col)) {
        warning("gene_panel_matrix lacks SAMPLE_ID or CNA panel column; returning mae unchanged.")
        return(mae)
    }

    sp <- stats::setNames(as.character(gpm[[cna_col]]), as.character(gpm[[id_col]]))
    sp <- sp[!is.na(sp) & nzchar(sp) & toupper(sp) != "NA"]
    panel_ids <- unique(unname(sp))
    if (length(panel_ids) < 2L) {
        return(mae)
    }

    if (is.null(panel_genes)) {
        if (is.null(api) || !requireNamespace("cBioPortalData", quietly = TRUE)) {
            stop("Provide either 'panel_genes' or a cBioPortalData::cBioPortal() 'api' object.")
        }
        panel_genes <- stats::setNames(
            lapply(panel_ids, function(pid) {
                gp <- cBioPortalData::getGenePanels(api, genePanelId = pid)
                as.character(gp[["hugoGeneSymbol"]])
            }),
            panel_ids
        )
    }

    se <- mae[[assay_name]]
    cna_mat <- SummarizedExperiment::assay(se)
    res <- mask_cna_matrix_by_panel(
        cna_mat = cna_mat,
        sample_panels = sp,
        panel_genes = panel_genes,
        alias_guard = alias_guard
    )
    SummarizedExperiment::assay(se) <- res$matrix
    mae[[assay_name]] <- se
    md[["cna_panel_mask_summary"]] <- res$summary
    S4Vectors::metadata(mae) <- md
    mae
}
