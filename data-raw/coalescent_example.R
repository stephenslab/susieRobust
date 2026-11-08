# Run from the package root to regenerate the shared-growth coalescent example.
# Python dependencies (generation only): numpy, pandas, msprime, stdpopsim.
# Original versions: numpy 2.2.6, msprime 1.3.4, stdpopsim 0.3.0.
# Set COALESCENT_PYTHON to an interpreter with these packages installed.
# The companion Python script contains the complete demographic/LD recipe.
python <- Sys.getenv("COALESCENT_PYTHON", "python3")
out <- tempfile("coalescent-example-")
dir.create(out)
status <- system2(python, c(shQuote("data-raw/coalescent_example.py"),
                           "--output", shQuote(out)))
if (status != 0L) stop("Coalescent simulation failed; inspect its output.")

p <- 500L
N <- 200000
read_ld <- function(name) {
  x <- readBin(file.path(out, name), "double", n = p * p,
               size = 8, endian = "little")
  stopifnot(length(x) == p * p)
  matrix(x, p, p, byrow = TRUE)
}
R <- read_ld("R.bin")
R0 <- read_ld("R0.bin")
truth <- read.delim(file.path(out, "variants.tsv"))
coalescent_example <- list(
  R = R, R0 = R0, v = truth$v, N = N,
  causal = which(truth$causal == 1), beta = truth$beta, position = truth$position,
  simulation = list(model = "OutOfAfrica_2T12", branch = "shared_growth",
                    T = 200, N0 = 5000, J = p, L_true = 2, h2 = .005,
                    length_bp = 1e6, recombination_rate = 1e-8,
                    mutation_rate = 2.36e-8,
                    seeds = c(ancestry = 1, mutations = 2, thinning = 3,
                              architecture = 4, noise = 5, groups = 6))
)
stopifnot(max(abs(diag(R) - 1)) < 1e-8,
          max(abs(diag(R0) - 1)) < 1e-8,
          all(is.finite(coalescent_example$v)))
dir.create("data", showWarnings = FALSE)
save(coalescent_example, file = "data/coalescent_example.rda",
     version = 2, compress = "xz")
message("Created data/coalescent_example.rda")
