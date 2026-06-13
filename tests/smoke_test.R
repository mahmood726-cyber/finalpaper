# Minimal smoke test for twma_complete_v4.1.R
# Parses the analysis script, loads only its function definitions (without
# triggering the top-level execution block), and exercises one pure helper.
# Run from repo root:  Rscript tests/smoke_test.R

script <- "twma_complete_v4.1.R"
if (!file.exists(script)) script <- file.path("..", "twma_complete_v4.1.R")
stopifnot(file.exists(script))

# 1. Syntax must parse
exprs <- parse(file = script)
cat("PARSE_OK:", length(exprs), "top-level expressions\n")

# 2. Load only function definitions (skip top-level analysis execution)
env <- new.env()
defined <- character(0)
for (e in exprs) {
  if (is.call(e) &&
      (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("=")))) {
    rhs <- e[[3]]
    if (is.call(rhs) && identical(rhs[[1]], as.name("function"))) {
      eval(e, envir = env)
      defined <- c(defined, as.character(e[[2]]))
    }
  }
}
cat("FUNCS_DEFINED:", length(defined), "\n")

# 3. Core functions must be present
for (fn in c("condition_X", "calculate_r2het", "calculate_r2het_cv",
             "conformal_split", "to_metafor")) {
  if (!fn %in% defined) stop(sprintf("missing core function: %s", fn))
}
cat("CORE_FUNCS_OK\n")

# 4. Exercise a pure base-R helper (condition_X) on a well-conditioned matrix
X <- cbind(1, c(1, 2, 3, 4, 5), c(5, 4, 3, 2, 1))
Xc <- env$condition_X(X, return_vif = TRUE)
stopifnot(is.matrix(Xc), nrow(Xc) == 5L, all(is.finite(Xc)))
cat("SMOKE_OK: condition_X ->", paste(dim(Xc), collapse = "x"), "\n")

cat("ALL_SMOKE_TESTS_PASSED\n")
