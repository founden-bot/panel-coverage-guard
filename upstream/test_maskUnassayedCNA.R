source("bioconductor-cBioPortalData-maskUnassayedCNA.R")

# Build synthetic multi-panel CNA matrix mirroring IMPACT341 + IMPACT468 + HUGO rename
mat <- matrix(
    c(
        # S1(P341) S2(P341) S3(P468) S4(P468) S5(P_NA)
         0L,        0L,      -2L,      0L,     NA_integer_, # MTAP: off P341, on P468
         2L,        0L,       0L,      2L,     0L,          # KRAS: on both panels
         0L,        2L,       0L,      0L,     0L,          # NSD3: alias (off P341 list, empirical 2 on S2)
         0L,        0L,       2L,      0L,     0L           # AGO2: off P341, on P468
    ),
    nrow = 4, byrow = TRUE,
    dimnames = list(
        c("MTAP", "KRAS", "NSD3", "AGO2"),
        c("S1", "S2", "S3", "S4", "S5")
    )
)
sample_panels <- c(S1 = "IMPACT341", S2 = "IMPACT341", S3 = "IMPACT468", S4 = "IMPACT468")
panel_genes <- list(
    IMPACT341 = c("KRAS", "WHSC1L1"),
    IMPACT468 = c("KRAS", "MTAP", "NSD3", "AGO2")
)

res <- mask_cna_matrix_by_panel(mat, sample_panels, panel_genes, alias_guard = TRUE)
m <- res$matrix

# Test 1: Unassayed 0s on MTAP and AGO2 for S1, S2 converted to NA
stopifnot(is.na(m["MTAP", "S1"]), is.na(m["MTAP", "S2"]))
stopifnot(is.na(m["AGO2", "S1"]), is.na(m["AGO2", "S2"]))
# Test 2: Assayed calls on IMPACT468 and KRAS untouched
stopifnot(identical(m["MTAP", "S3"], -2L), identical(m["MTAP", "S4"], 0L))
stopifnot(identical(m["KRAS", "S1"], 2L), identical(m["KRAS", "S2"], 0L))
stopifnot(identical(m["AGO2", "S3"], 2L), identical(m["AGO2", "S4"], 0L))
# Test 3: Explicit NA on S5 preserved
stopifnot(is.na(m["MTAP", "S5"]))
# Test 4: HUGO alias guard skips NSD3 (empirical 2 on S2 -> not masked!)
stopifnot(identical(m["NSD3", "S1"], 0L), identical(m["NSD3", "S2"], 2L))
stopifnot(identical(res$summary$genes_skipped_alias_guard, "NSD3"))
# Test 5: Exact summary counts (4 silent zeros masked across 2 genes)
stopifnot(identical(res$summary$silent_zeros_masked, 4L))
stopifnot(identical(res$summary$genes_masked, 2L))

cat("ALL 5 BASE-R UNIT TESTS PASSED (mask_cna_matrix_by_panel)\n")
