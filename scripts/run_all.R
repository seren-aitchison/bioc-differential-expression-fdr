for (scr in c("scripts/01_de_welch_and_bh_fdr.R")) {
t0 <- proc.time()
status <- system2("Rscript", args = scr)
if (!identical(status, 0L)) stop("Failed running ", scr, call. = FALSE)
message(sprintf("Completed %s in %.2fs", scr, (proc.time() - t0)[["elapsed"]]))
}
