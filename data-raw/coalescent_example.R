# Run from the package root. Optionally import the exact manuscript Figure 1
# cache: Rscript data-raw/coalescent_example.R /path/to/pair4_draw3.rds
# Without an argument, regenerate LD with the companion Python script and
# regenerate associations in R. Python dependencies: numpy, msprime, stdpopsim.
# Set COALESCENT_PYTHON to an interpreter with these packages installed.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
p <- 1000L
N <- 200000L
if (length(args)) {
  source <- readRDS(args[1])
  stopifnot(source$ld_pair == 4L, source$draw == 3L,
            source$association_seed == 5003L, source$J == p, source$N == N)
  R <- source$R; R0 <- source$R0; position <- source$position
  v <- source$v; beta <- source$beta; causal <- source$causal
} else {
  python <- Sys.getenv("COALESCENT_PYTHON", "python3")
  out <- tempfile("coalescent-example-")
  dir.create(out)
  status <- system2(python, c(shQuote("data-raw/coalescent_example.py"),
                             "--output", shQuote(out)))
  if (status != 0L) stop("Coalescent simulation failed; inspect its output.")
  read_ld <- function(name) {
    x <- readBin(file.path(out, name), "double", n = p * p,
                 size = 8, endian = "little")
    stopifnot(length(x) == p * p)
    matrix(x, p, p, byrow = TRUE)
  }
  R <- read_ld("R.bin"); R0 <- read_ld("R0.bin")
  position <- array(scan(file.path(out, "position.txt"), quiet = TRUE))
  spectrum <- eigen(R, symmetric = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(5003)
  causal <- sort(sample.int(p, 3L))
  beta <- numeric(p)
  beta[causal] <- sample(sqrt(seq_len(3L))) * sample(c(-1, 1), 3L, replace = TRUE)
  beta <- beta * sqrt(.01 / (.99 * drop(crossprod(beta, R %*% beta))))
  v <- drop(R %*% beta + spectrum$vectors %*%
              (sqrt(pmax(spectrum$values, 0) / N) * rnorm(p)))
}
coalescent_example <- list(
  R = R, R0 = R0, v = v, N = N, causal = causal, beta = beta,
  position = position,
  simulation = list(model = "OutOfAfrica_2T12", branch = "shared_growth",
                    T = 200, N0 = 5000, J = p, L_true = 3, h2 = .01,
                    length_bp = 1e6, recombination_rate = 5e-9,
                    mutation_rate = 2.36e-8,
                    seeds = c(ancestry = 4, mutations = 5, thinning = 6,
                              association = 5003),
                    ld_pair = 4L, draw = 3L, source = "manuscript Figure 1")
)
stopifnot(identical(dim(R), c(p, p)), identical(dim(R0), c(p, p)),
          max(abs(diag(R) - 1)) < 1e-8, max(abs(diag(R0) - 1)) < 1e-8,
          length(v) == p, all(is.finite(v)),
          identical(as.integer(causal), c(178L, 518L, 835L)),
          abs(drop(crossprod(beta, R %*% beta)) - .01 / .99) < 1e-12)
dir.create("data", showWarnings = FALSE)
save(coalescent_example, file = "data/coalescent_example.rda",
     version = 2, compress = "xz")
message("Created data/coalescent_example.rda from the Figure 1 example")
