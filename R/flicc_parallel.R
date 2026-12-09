# Parallel runs (mc_flicc(), flicc.sa()) use doFuture, foreach and future, which are suggested, not required.
# TRUE if all are installed; otherwise a warning naming the missing packages, and FALSE (run sequentially).
parallel_ok_flicc <- function(caller = "FLicc") {
  need <- c("doFuture", "foreach", "future")
  miss <- need[!vapply(need, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) {
    warning(caller, "(parallel = TRUE) needs the suggested package(s) ", paste(miss, collapse = ", "),
            "; running sequentially. Install with install.packages(c(\"",
            paste(miss, collapse = "\", \""), "\")).", call. = FALSE)
    return(FALSE)
  }
  TRUE
}
