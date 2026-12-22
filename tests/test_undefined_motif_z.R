# getDeviation_ArchR must not let one undefined z-score spread through imputation.
source_env <- new.env()
sys.source("wf/R/getDeviation_ArchR.R", envir = source_env)

z <- matrix(
  c(1, NaN, -2, 0.5,
    -1.5, 2, Inf, 1,
    0.3, -0.7, 1.2, -3),
  nrow = 3, byrow = TRUE,
  dimnames = list(c("m1", "m2", "m3"), paste0("s1#cell", 1:4, "-1"))
)
weights <- matrix(1 / 4, 4, 4)

# Stand in for the ArchR calls around the code under test.
for (f in c(".validInput", ".requirePackage", ".startLogging", ".logThis",
            ".endLogging")) {
  assign(f, function(...) invisible(NULL), envir = source_env)
}
source_env$.getMatrixValues <- function(...) z
source_env$imputeMatrix <- function(mat, imputeWeights, logFile) {
  stopifnot(all(is.finite(mat)))
  out <- mat %*% imputeWeights
  colnames(out) <- colnames(mat)
  out
}

result <- as.matrix(source_env$getDeviation_ArchR(
  ArchRProj = NULL, name = rownames(z), imputeWeights = weights,
  threads = 1L, logFile = "test.log"
))

cleaned <- z
cleaned[!is.finite(cleaned)] <- 0
expected <- cleaned %*% weights
stopifnot(
  all(is.finite(result)),
  isTRUE(all.equal(unname(result), unname(expected))),
  identical(rownames(result), rownames(z)),
  # Finite, negative z-scores are kept as they are.
  result["m3", 1] < 0
)
cat("undefined z-score handling checks passed\n")
