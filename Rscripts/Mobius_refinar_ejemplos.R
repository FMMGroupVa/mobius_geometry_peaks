# Refit the two empirical examples from their observations.

script_dir <- function() {
  for (fr in rev(sys.frames())) {
    if (!is.null(fr$ofile) && file.exists(fr$ofile)) {
      return(dirname(normalizePath(fr$ofile)))
    }
  }
  args <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(args)) {
    return(dirname(normalizePath(sub("^--file=", "", args[1]))))
  }
  stop("Run this file with Rscript or source().")
}
root <- dirname(script_dir())
data_dir <- file.path(root, "datos")
out <- file.path(root, "results", "refinement")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

set.seed(2026)
n_start <- 120L
omega_min <- 0.005
omega_max <- 0.999999
amp_max <- 3

read_observations <- function(name) {
  d <- read.csv(file.path(data_dir, paste0(name, "_observations.csv")))
  stopifnot(all(is.finite(as.matrix(d))), all(diff(d$x) > 0),
            diff(range(d$observed)) > 0)
  d
}

# Variable projection: fit the linear coefficients at fixed phase parameters.
fit_vp <- function(d, K, previous = NULL) {
  t <- d$angle
  n <- length(t)
  stopifnot(n > 4 * K + 1)
  span <- diff(range(t))
  scale <- diff(range(d$observed))
  center <- mean(d$observed)
  y <- (d$observed - center) / scale

  lower <- c(rep(0, K), rep(log(omega_min), K))
  upper <- c(rep(2 * pi, K), rep(log(omega_max), K))
  clip <- function(p) pmin(upper, pmax(lower, p))

  design <- function(p) {
    X <- matrix(1, n, 1 + 2 * K)
    for (k in seq_len(K)) {
      u <- (t - p[k]) / 2
      phi <- 2 * atan2(exp(p[K + k]) * sin(u), cos(u))
      X[, 2 * k] <- cos(phi)
      X[, 2 * k + 1] <- sin(phi)
    }
    X
  }

  evaluate <- function(p, full = FALSE) {
    X <- design(p)
    fit <- lm.fit(X, y, tol = 1e-9)
    if (fit$rank < ncol(X) || any(!is.finite(fit$coefficients))) {
      return(if (full) NULL else 1e6)
    }
    co <- fit$coefficients
    C <- co[2 * seq_len(K)]
    D <- co[2 * seq_len(K) + 1]
    A <- sqrt(C^2 + D^2)
    penalty <- 10 * sum(pmax(A - amp_max, 0)^2)
    if (!full) return(mean(fit$residuals^2) + penalty)
    if (any(A > amp_max + 1e-6)) return(NULL)

    W <- sapply(seq_len(K), function(k) {
      scale * (C[k] * X[, 2 * k] + D[k] * X[, 2 * k + 1])
    })
    P <- data.frame(A = scale * A, alpha = p[seq_len(K)] %% (2 * pi),
                    beta = atan2(-D, C) %% (2 * pi),
                    omega = exp(p[K + seq_len(K)]))
    M <- center + scale * co[1]
    fitted <- M + rowSums(W)
    list(K = K, P = P, M = M, W = W, fitted = fitted,
         RSS = sum((d$observed - fitted)^2))
  }

  # Starts from extrema, residuals and random phase parameters.
  separated <- function(indices, distance, count) {
    selected <- integer()
    for (i in indices) {
      if (!length(selected) || all(abs(t[i] - t[selected]) > distance)) {
        selected <- c(selected, i)
      }
      if (length(selected) >= count) break
    }
    selected
  }

  starts <- list()
  if (!is.null(previous)) {
    ii <- order(abs(d$observed - previous$fitted), decreasing = TRUE)
    cand <- separated(ii, span / 12, 6)
    for (a in t[cand]) {
      for (w in c(.03, .12, .4, .8)) {
        starts[[length(starts) + 1L]] <- clip(c(
          previous$P$alpha, a, log(previous$P$omega), log(w)
        ))
      }
    }
  }

  ys <- if (n >= 5) runmed(y, 5) else y
  ii <- unique(c(which.max(ys), which.min(ys),
                 which(diff(sign(diff(ys))) != 0) + 1L))
  cand <- separated(ii[order(abs(ys[ii]), decreasing = TRUE)], span / (8 * K), K)
  if (length(cand) == K) {
    for (w in c(.02, .08, .2, .4, .7)) {
      starts[[length(starts) + 1L]] <- clip(c(t[cand], rep(log(w), K)))
    }
  }
  while (length(starts) < n_start) {
    a <- if (runif(1) < .7) runif(K, 0, span) else runif(K, 0, 2 * pi)
    starts[[length(starts) + 1L]] <- clip(c(a, runif(K, log(.015), log(.95))))
  }

  best <- NULL
  retain <- function(p, convergence) {
    f <- evaluate(p, TRUE)
    if (!is.null(f) && (is.null(best) || f$RSS < best$RSS)) {
      f$convergence <- convergence
      best <<- f
    }
  }
  for (p in starts) {
    retain(p, NA_integer_)
    opt <- tryCatch(
      optim(p, evaluate, method = "L-BFGS-B", lower = lower, upper = upper,
            control = list(maxit = 700, factr = 1e7)),
      error = function(e) NULL
    )
    if (!is.null(opt)) retain(opt$par, opt$convergence)
  }
  if (is.null(best)) stop("No acceptable fit for K = ", K)

  ord <- order(apply(abs(best$W), 2, which.max))
  best$W <- best$W[, ord, drop = FALSE]
  best$P <- best$P[ord, , drop = FALSE]
  best$R2 <- 1 - best$RSS / sum((d$observed - mean(d$observed))^2)
  best$RMSE <- sqrt(best$RSS / n)
  best
}

export_fit <- function(d, f, key, shift) {
  W <- f$W
  B <- f$M
  if (shift) {
    off <- apply(W, 2, min)
    W <- sweep(W, 2, off, "-")
    B <- B + sum(off)
  }
  colnames(W) <- paste0("W", seq_len(f$K))
  stopifnot(max(abs(B + rowSums(W) - f$fitted)) < 1e-7 * max(1, abs(f$fitted)))
  write.csv(data.frame(x = d$x, observed = d$observed, fitted = f$fitted,
                       baseline = B, W),
            file.path(out, paste0(key, "_curves.csv")), row.names = FALSE)
  write.csv(f$P, file.path(out, paste0(key, "_parameters.csv")), row.names = FALSE)

  pdf(file.path(out, paste0(key, ".pdf")), width = 8, height = 6)
  par(mfrow = c(2, 1), mar = c(4, 4, 2, 1))
  plot(d$x, d$observed, type = "l", col = "grey55",
       xlab = "Observation coordinate", ylab = "Signal",
       ylim = range(d$observed, f$fitted),
       main = sprintf("K = %d | R2 = %.5f", f$K, f$R2))
  lines(d$x, f$fitted, col = "#0072B2", lwd = 2)
  matplot(d$x, W, type = "l", lty = 1, lwd = 2,
          xlab = "Observation coordinate", ylab = "Waves")
  abline(h = 0, lty = 3, col = "grey80")
  dev.off()
}

run <- function(name, prefix, Ks, shift = FALSE) {
  d <- read_observations(name)
  previous <- NULL
  rows <- list()
  for (K in Ks) {
    f <- fit_vp(d, K, previous)
    previous <- f
    key <- paste0(prefix, "_refined_K", K)
    export_fit(d, f, key, shift)
    rows[[length(rows) + 1L]] <- data.frame(
      example = name, K = K, R2 = f$R2, RMSE = f$RMSE,
      max_A_range = max(f$P$A) / diff(range(d$observed)),
      convergence = f$convergence
    )
    message(key, ": R2 = ", round(f$R2, 6))
  }
  do.call(rbind, rows)
}

summary <- rbind(
  run("Voltammetry", "Voltammetry_cycle", 2:3),
  run("Industrial", "Industrial_K2", 2:4, shift = TRUE)
)
write.csv(summary, file.path(out, "Summary.csv"), row.names = FALSE)
print(summary, row.names = FALSE)
