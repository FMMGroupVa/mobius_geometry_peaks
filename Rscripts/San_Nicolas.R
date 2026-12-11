# Fit the two San Nicolas gravity profiles.
library(R.matlab)
script_dir <- function() {
  for (fr in rev(sys.frames())) {
    f <- fr$ofile
    if (is.character(f) && length(f) == 1L && file.exists(f))
      return(dirname(normalizePath(f)))
  }
  a <- grep('^--file=', commandArgs(FALSE), value = TRUE)
  if (length(a)) return(dirname(normalizePath(sub('^--file=', '', a[1]))))
  if (requireNamespace('rstudioapi', quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- rstudioapi::getActiveDocumentContext()$path
    if (nzchar(p) && file.exists(p)) return(dirname(normalizePath(p)))
  }
  stop('Save the script and run Source or Rscript.')
}
DATA_DIR <- file.path(dirname(script_dir()), 'datos')
input <- file.path(DATA_DIR, 'realdata.mat')
if (!file.exists(input)) stop('Data file not found: ', input)
d <- as.numeric(readMat(input)$d)
stopifnot(length(d) == 1024, all(is.finite(d)))
Z <- matrix(d, nrow = 32, ncol = 32)
ij <- arrayInd(which.max(Z), dim(Z))[1, ]
profiles <- list(Row = Z[ij[1], ], Column = Z[, ij[2]])
x <- 0:31
xx <- seq(min(x), max(x), length.out = 1000)
out <- file.path(dirname(script_dir()), 'results', 'gravity')
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# Fit centre and width; solve linear coefficients by least squares.
X <- function(x, p, model) {
  u <- (x-p[1]) / exp(p[2])
  if (model == 'Gravity') cbind(1, (1 + u ^ 2) ^ (-1.5))
  else cbind(1, 1 / (1 + u ^ 2), u / (1 + u ^ 2))
}
fit <- function(y, model) {
  obj <- function(p) {
    z <- X(x, p, model)
    q <- qr(z)
    if (q$rank < ncol(z)) return(1e20)
    sum(qr.resid(q, y) ^ 2)
  }
  starts <- expand.grid(center = unique(c(x[which.max(y)], seq(0, 31, length.out = 9))),
                        logwidth = log(c(1, 3, 6, 12, 24, 48)))
  opt <- lapply(seq_len(nrow(starts)), function(i)
    optim(as.numeric(starts[i, ]), obj, method = 'L-BFGS-B',
          lower = c(-32, log(.05)), upper = c(63, log(100)),
          control = list(maxit = 1000, factr = 1e5)))
  best <- opt[[which.min(vapply(opt, function(o) o$value, numeric(1)))]]
  p <- best$par
  b <- qr.coef(qr(X(x, p, model)), y)
  pred <- drop(X(x, p, model) %*% b)
  list(pred = pred, curve = drop(X(xx, p, model) %*% b),
       R2 = 1-sum((y-pred) ^ 2) / sum((y-mean(y)) ^ 2),
       center = p[1], width = exp(p[2]), coef = b, convergence = best$convergence)
}
res <- lapply(profiles, function(y) list(Gravity = fit(y, 'Gravity'), Mobius = fit(y, 'Mobius')))
summary <- do.call(rbind, lapply(names(res), function(n) {
  do.call(rbind, lapply(names(res[[n]]), function(m) {
    f <- res[[n]][[m]]
    data.frame(profile = n, model = m, R2 = f$R2, center = f$center, width = f$width,
               baseline = f$coef[1], B = f$coef[2], C = if(m == 'Mobius') f$coef[3] else NA_real_,
               convergence = f$convergence)
  }))
}))
write.csv(summary, file.path(out, 'RESUMEN.csv'), row.names = FALSE)
for(n in names(res)) {
  f <- res[[n]]
  write.csv(data.frame(x = x, observed = profiles[[n]], Gravity = f$Gravity$pred, Mobius = f$Mobius$pred),
            file.path(out, paste0(n, '.csv')), row.names = FALSE)
}

# Draw the two profiles in grid units.
draw <- function() {
  par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.4, 0.8), mgp = c(2.5, 0.7, 0), las = 1)
  for(n in names(res)) {
    y <- profiles[[n]]; f <- res[[n]]
    ylim <- range(y, f$Gravity$curve, f$Mobius$curve)
    ylim[2] <- ylim[2] + 0.30 * diff(ylim)
    plot(x, y, type = 'n', ylim = ylim, xlab = 'Spatial coordinate (grid units)',
         ylab = 'Gravity anomaly (data units)', main = if(n == 'Row') '(a) Profile 1' else '(b) Profile 2',
         cex.main = 1)
    lines(xx, f$Mobius$curve, col = '#B22222', lwd = 2.2)
    lines(xx, f$Gravity$curve, col = 'black', lty = 2, lwd = 1.6)
    points(x, y, pch = 19, cex = .65)
    legend('topright', legend = c('Data', sprintf('Gravity model (R2 = %.3f)', f$Gravity$R2),
                               sprintf('M\u00f6bius wave (R2 = %.3f)', f$Mobius$R2)),
           col = c('black', 'black', '#B22222'), pch = c(19, NA, NA), lty = c(0, 2, 1),
           lwd = c(1, 1.6, 2.2), bty = 'n', cex = .73)
  }
}
pdf(file.path(out, 'Figure_gravity.pdf'), width = 8.5, height = 3.8, useDingbats = FALSE)
draw(); dev.off()
png(file.path(out, 'Figure_gravity.png'), width = 2550, height = 1140, res = 300)
draw(); dev.off()
print(ij); print(summary, row.names = FALSE)
