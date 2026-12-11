# Reproduce the empirical figures from the saved fits.
locate <- function() {
  for (f in rev(sys.frames())) if (!is.null(f$ofile) && file.exists(f$ofile)) return(dirname(normalizePath(f$ofile)))
  a <- grep('^--file=', commandArgs(FALSE), value = TRUE)
  if(length(a)) return(dirname(normalizePath(sub('^--file=', '', a[1]))))
  if(requireNamespace('rstudioapi', quietly = TRUE) && rstudioapi::isAvailable()) {
    a <- rstudioapi::getActiveDocumentContext()$path
    if(nzchar(a)) return(dirname(normalizePath(a)))
  }
  stop('Save this script and run Source or Rscript.')
}
SCRIPT_DIR <- locate()
DATA_DIR <- file.path(dirname(SCRIPT_DIR), 'datos')
if (!dir.exists(DATA_DIR)) stop('Data directory not found: ', DATA_DIR)
OUT <- file.path(dirname(SCRIPT_DIR), 'results', 'empirical')
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
S <- read.csv(file.path(DATA_DIR, 'Selection_manifest.csv'),
              stringsAsFactors = FALSE)

loadfit <- function(s) {
  f <- file.path(DATA_DIR, paste0(s$key, '_curves.csv'))
  d <- read.csv(f, check.names = FALSE)
  xcol <- intersect(c('x', 'time', 'coordinate', 't'), names(d))
  stopifnot(length(xcol) == 1, all(c('observed', 'fitted') %in% names(d)))
  x <- d[[xcol]]
  y <- d$observed
  fit <- d$fitted
  wc <- grep('^(W[0-9]+|wave_[0-9]+)$', names(d), value = TRUE)
  stopifnot(length(wc) == s$K)
  W <- as.matrix(d[, wc, drop = FALSE])
  storage.mode(W) <- 'double'
  stopifnot(all(is.finite(c(x, y, fit, W))), all(diff(x) > 0))

  # Recover the baseline and shift components if required.
  b <- fit - rowSums(W)
  B <- mean(b)
  tol <- 1e-7 * max(1, abs(fit), abs(W))
  if (max(abs(b - B)) > tol) stop('Invalid components: ', s$key)
  if (s$mode == 'shift') {
    off <- apply(W, 2, min)
    W <- sweep(W, 2, off, '-')
    B <- B + sum(off)
  }
  R2 <- 1 - sum((y - fit)^2) / sum((y - mean(y))^2)
  rtol <- if (grepl('_refined_', s$key)) 1e-8 else if (
    s$key == 'Capnography_case1_cycle3_K2') 0.00006 else 0.001
  if (!is.finite(R2) || abs(R2 - s$reference) > rtol) {
    stop('Saved fit differs from selected R2: ', s$key, ' (', R2, ')')
  }
  P <- read.csv(file.path(DATA_DIR, paste0(s$key, '_parameters.csv')),
                check.names = FALSE)
  colnames(W) <- paste0('W', seq_len(s$K))
  write.csv(data.frame(x = x, observed = y, fitted = fit, baseline = B, W),
            file.path(OUT, paste0(s$key, '_curves.csv')), row.names = FALSE)
  write.csv(P, file.path(OUT, paste0(s$key, '_parameters.csv')), row.names = FALSE)
  list(s = s, x = x, y = y, fit = fit, W = W, B = B,
       R2 = R2, RMSE = sqrt(mean((y - fit)^2)), P = P, path = f)
}
F <- setNames(lapply(seq_len(nrow(S)), function(i) loadfit(S[i, ])), S$key)

cols <- c('#0072B2', '#D55E00', '#009E73', '#CC79A7')
obscol <- '#888888'; fitcol <- '#172B45'
main_keys <- c('Flare_uni_1_1', 'Pharmacokinetics_uni', 'Climate_temperature',
 'Hydrology_multi', 'Industrial_K2_refined_K4', 'Thermoluminescence_multi',
 'TDI_124_K4', 'Capnography_case1_cycle3_K2', 'Voltammetry_cycle_refined_K2')
supp_keys <- c('Ecology_uni', 'Hydrology_uni', 'Running_K1', 'Electricity_K1', 'Radiation_K2', 'Electricity_K2')
stopifnot(setequal(c(main_keys, supp_keys), names(F)))
stopifnot(identical(main_keys[5], 'Industrial_K2_refined_K4'),
          identical(main_keys[9], 'Voltammetry_cycle_refined_K2'),
          F[[main_keys[5]]]$s$K == 4L,
          F[[main_keys[9]]]$s$K == 2L,
          abs(F[[main_keys[5]]]$R2 - 0.987654976684533) < 1e-8,
          abs(F[[main_keys[9]]]$R2 - 0.987574488146239) < 1e-8,
          all(apply(F[[main_keys[5]]]$W, 2, min) >= -1e-10))
# Theophylline: use the continuous fitted wave.
continuous_theoph <- function(z) {
  P <- z$P
  if(is.null(P) || nrow(P) != 1L ||
     !all(c('A', 'alpha', 'beta', 'omega') %in% names(P))) {
    stop('Theophylline: original parameter CSV missing or invalid.')
  }
  a <- as.numeric(P$alpha[1]); b <- as.numeric(P$beta[1])
  w <- as.numeric(P$omega[1]); A <- as.numeric(P$A[1])
  if(!all(is.finite(c(a, b, w, A))) || w <= 0 || A <= 0) {
    stop('Theophylline: invalid FMM parameters.')
  }
  x <- z$x
  wave <- function(xx, L) {
    theta <- L * (xx-min(x)) / diff(range(x))
    u <- (theta-a) / 2
    A * cos(b + 2 * atan2(w * sin(u), cos(u)))
  }
  L <- 2 * pi
  wx <- wave(x, L)
  M <- mean(z$fit - wx)
  best <- list(L = L, M = M, error = max(abs(M + wx - z$fit)))
  tol <- 1e-6 * max(1, max(abs(z$fit)))
  if(!is.finite(best$error) || best$error>tol) {
    stop('Theophylline: parameters do not reproduce the saved fit. Check the original parameter CSV.')
  }
  xx <- seq(min(x), max(x), length.out = 4001)
  yy <- best$M + wave(xx, best$L)
  message('Theophylline continuous curve verified; span = ', best$L, '; max error = ', format(best$error, digits = 4))
  write.csv(data.frame(x = xx, fitted = yy), file.path(OUT, 'Theophylline_dense.csv'), row.names = FALSE)
  list(x = xx, fit = yy)
}
theoph_dense <- continuous_theoph(F[['Pharmacokinetics_uni']])

# Draw a panel for each example.
cell <- function(z, tag, rect) {
  s <- z$s; x <- z$x; k <- s$K
  l <- rect[1]; r <- rect[2]; b <- rect[3]; t <- rect[4]; H <- t-b
  par(fig = c(l, r, b, t), new = TRUE, mar = c(0, 0, 0, 0)); plot.new()
  text(.03, .97, paste0('(', tag, ')  ', s$domain), adj = c(0, 1), font = 2, cex = .83)
  text(.03, .90, s$title, adj = c(0, 1), col = '#576575', cex = .62)
  text(.97, .90, sprintf('K = %d   |   R2 = %.4f', k, z$R2), adj = c(1, 1), cex = .65)
  upper <- if(k>1) c(l, r, b + .39 * H, t-.17 * H) else c(l, r, b + .04 * H, t-.17 * H)
  par(fig = upper, new = TRUE, mar = c(if(k>1) 1.1 else 3.2, 4.0, .4, .7),
      mgp = c(2.4, .6, 0), tcl = -.22, las = 1, cex.axis = .66, cex.lab = .66, bty = 'l')
  is_theoph <- identical(as.character(s$key), 'Pharmacokinetics_uni')
  dense <- if(is_theoph) theoph_dense else NULL
  plot(x, z$y, type = 'n', xlab = if(k>1) '' else s$xlab, ylab = '', xaxt = if(k>1) 'n' else 's',
       ylim = range(c(z$y, z$fit, if(!is.null(dense)) dense$fit)))
  mtext(s$ylab, side = 2, line = 2.55, cex = .60, las = 0)
  if(is_theoph) {
    if(!is.null(dense)) lines(dense$x, dense$fit, col = fitcol, lwd = 1.65)
    else lines(x, z$fit, col = fitcol, lwd = 1.65)
    points(x, z$y, col = obscol, pch = 16, cex = .65)
  } else {
    lines(x, z$y, col = obscol, lwd = 1.0); lines(x, z$fit, col = fitcol, lwd = 1.65)
  }
  if(k>1) {
    par(fig = c(l, r, b, t-.61 * H), new = TRUE, mar = c(2.9, 4.0, .2, .7), mgp = c(1.9, .55, 0), tcl = -.22, las = 1, cex.axis = .63, cex.lab = .66, bty = 'l')
    matplot(x, z$W, type = 'n', xlab = s$xlab, ylab = '', ylim = range(c(0, z$W)))
    mtext(if(s$mode == 'shift') 'Shifted waves' else 'Original waves', side = 2, line = 2.6, cex = .60, las = 0)
    abline(h = 0, col = '#D4D9DF', lty = 3); matlines(x, z$W, lty = 1, lwd = 1.45, col = cols[seq_len(k)])
  }
}
draw <- function(keys, nc, nr) {
  par(mar = rep(0, 4), family = 'sans'); plot.new()
  for(i in seq_along(keys)) {
    j <- (i - 1) %% nc
    q <- (i - 1) %/% nc
    cell(F[[keys[i]]], letters[i], c(j / nc + .005, (j + 1) / nc-.005, .06 + (nr-q-1) * .94 / nr, .06 + (nr-q) * .94 / nr))
  }
  par(fig = c(0, 1, 0, .06), new = TRUE, mar = rep(0, 4)); plot.new()
  legend('center', legend = c('Observed', 'FMM fit', paste('Wave', 1:4)), col = c(obscol, fitcol, cols), lty = 1, lwd = c(1, 1.7, rep(1.45, 4)), bty = 'n', horiz = TRUE, cex = .8)
}
export <- function(stem, keys, nc, nr, w, h) {
  pdf(file.path(OUT, paste0(stem, '.pdf')), width = w, height = h, useDingbats = FALSE)
  tryCatch(draw(keys, nc, nr), finally = dev.off())
  png(file.path(OUT, paste0(stem, '.png')), width = w, height = h, units = 'in', res = 600, bg = 'white')
  tryCatch(draw(keys, nc, nr), finally = dev.off())
}
export('Figure_empirical_main', main_keys, 3, 3, 10.5, 10.8)
export('Figure_empirical_supp', supp_keys, 3, 2, 10.5, 7.3)
T <- do.call(rbind, lapply(c(main_keys, supp_keys), function(key) {
  z <- F[[key]]; in_main <- key %in% main_keys
  data.frame(domain = z$s$domain, title = z$s$title, example = key, K = z$s$K, N = length(z$y),
             R2 = z$R2, RMSE = z$RMSE, baseline = z$B, representation = z$s$mode,
             figure = if(in_main) 'main' else 'supp',
             panel = letters[match(key, if(in_main) main_keys else supp_keys)], source_file = paste0("datos/", basename(z$path)))
}))
write.csv(T, file.path(OUT, 'Table_selected_examples.csv'), row.names = FALSE)
write.csv(S, file.path(OUT, 'Selection_manifest.csv'), row.names = FALSE)
saveRDS(F, file.path(OUT, 'selected_fits.rds'))
message('Two composite figures saved in ', OUT)
message('Selected profiles: ', nrow(S), '; elementary waves: ', sum(S$K))
print(T[, c('figure', 'panel', 'domain', 'K', 'R2')], row.names = FALSE)
message('Main PDF: ', file.path(OUT, 'Figure_empirical_main.pdf'))
message('Supplement PDF: ', file.path(OUT, 'Figure_empirical_supp.pdf'))
