# Compare classical peak profiles with one Mobius wave.
script_file <- NULL
for (fr in rev(sys.frames())) {
  if (!is.null(fr$ofile) && is.character(fr$ofile)) {script_file <- fr$ofile; break}
}
if (is.null(script_file)) {
  fa <- grep('^--file=', commandArgs(trailingOnly = FALSE), value = TRUE)
  if(length(fa)) script_file <- sub('^--file=', '', fa[1])
}
base_dir <- if(!is.null(script_file)) dirname(normalizePath(script_file, mustWork = FALSE)) else getwd()
out <- file.path(dirname(base_dir), 'results', 'peak_profiles')
dir.create(out, showWarnings = FALSE, recursive = TRUE)
Wfit <- 5                 # +/- FWHM, same for all profiles
Wtest <- 15               # external tail evaluation
N <- 2001
x <- seq(-Wfit, Wfit, length.out = N)
xt <- seq(-Wtest, Wtest, length.out = 6001)

# Stable EMG density (sigma=1, exponential mean tau)
emg <- function(z, tau) {
  l <- 1 / tau
  exp(log(l) + l ^ 2 / 2-l * z + pnorm(z-l, log.p = TRUE))
}
# BEMG = Gaussian convolved with two opposite independent exponentials.
bemg <- function(z, tl, tr) (tl * emg(-z, tl) + tr * emg(z, tr)) / (tl + tr)
# Voigt: actual Gaussian-Lorentz convolution via Gaussian quadrature
nq <- 160L
J <- matrix(0, nq, nq)
for(i in seq_len(nq-1L)) J[i, i + 1L] <- J[i + 1L, i] <- sqrt(i)
e <- eigen(J, symmetric = TRUE)
voigt <- function(z, gamma) vapply(z, function(v)
  sum(e$vectors[1, ] ^ 2 * dcauchy(v-e$values, scale = gamma)), numeric(1))
ds <- function(z, a) cos(pi * a / 2 + (1-a) * atan(z)) / (1 + z ^ 2) ^ ((1-a) / 2)
# Difference of exponentials with zero before onset.
dexp2 <- function(z, r) {v <- pmax(z, 0); exp(-v) * (-expm1(-(r-1) * v))}

P <- list()
add <- function(family, par, fun, mode = NULL, lo = 0, hi = NULL, show = FALSE) {
  P[[length(P) + 1L]] <<- list(family = family, par = par, fun = fun, mode = mode, lo = lo, hi = hi, show = show)
}
add('Lorentzian', 'exact', function(z) 1 / (1 + z ^ 2), 0, show = TRUE)
for(q in c(1, 2, 5)) local({Q <- q; add('Fano', paste0('q=', Q), function(z) (z + Q) ^ 2 / ((1 + z ^ 2) * (1 + Q ^ 2)), 1 / Q, 0, 1, Q == 2)})
add('Gaussian', 'standard', function(z) exp(-z ^ 2 / 2), 0, show = TRUE)
for(g in c(.5, 1, 2)) local({G <- g; add('Voigt', paste0('gamma/sigma=', G), function(z) voigt(z, G), 0, show = G == 1)})
for(a in c(.05, .15, .3)) local({A <- a; add('Doniach-Sunjic', paste0('alpha=', A), function(z) ds(z, A), show = A == .15)})
for(t in c(.5, 1, 3)) local({T <- t; add('EMG', paste0('tau/sigma=', T), function(z) emg(z, T), show = T == 3)})
for(pair in list(c(.5, .5), c(.5, 2), c(1, 4))) local({L <- pair[1]; R <- pair[2]; add('BEMG', paste0('tauL=', L, ', tauR=', R), function(z) bemg(z, L, R), show = L == .5 && R == 2)})
for(a in c(1, 3, 8)) local({A <- a; add('Skew-normal', paste0('alpha=', A), function(z) 2 * dnorm(z) * pnorm(A * z), show = A == 3)})
for(k in c(3, 6, 12)) local({K <- k; add('Gamma', paste0('shape=', K), function(z) dgamma(pmax(z, 0), shape = K), K-1, show = K == 6)})
for(r in c(2, 5, 10)) local({R <- r; add('Difference of exponentials', paste0('ka/ke=', R), function(z) dexp2(z, R), log(R) / (R-1), show = R == 5)})
add('3D dipole', 'symmetric', function(z) (1 + z ^ 2) ^ (-1.5), 0, show = TRUE)
# Optional signed dipole cases (range from analytic stationary points)
for(ang in c(45, 90)) local({A <- ang * pi / 180; C <- cos(A); S <- sin(A); f <- function(z)(C + S * z) / (1 + z ^ 2) ^ 1.5; roots <- (-3 * C + c(-1, 1) * sqrt(9 * C ^ 2 + 8 * S ^ 2)) / (4 * S); vals <- f(roots); add('3D dipole', paste0('angle=', ang), f, roots[which.max(vals)], min(vals), max(vals), ang == 45)})

# Equal-FWHM pseudo-Voigt (unit peak height convention).
for(v in c(.25, .5, .75)) local({V <- v; add('Pseudo-Voigt', paste0('eta=', V), function(z) (1-V) * exp(-log(2) * z ^ 2) + V / (1 + z ^ 2), 0, show = V == .5)})
for(v in c(.75, 1, 2, 5, 10)) local({V <- v; add('Pearson VII', paste0('m=', V), function(z) (1 + z ^ 2) ^ (-V), 0, show = V == 2)})
for(v in c(1, 1.5, 2, 3, 4)) local({V <- v; add('Generalized Gaussian', paste0('p=', V), function(z) exp(-abs(z) ^ V), 0, show = V == 4)})
for(v in c(.25, .5, 1)) local({V <- v; add('Lognormal', paste0('sigma=', V), function(z) dlnorm(z, sdlog = V), exp(-V ^ 2), show = V == .5)})

# Additional profiles: optics, astronomical template and first-passage times.
# Intensity of the fundamental optical soliton; stable sech^2.
add('Optical soliton', 'sech^2', function(z) {a <- exp(-2 * abs(z)); 4 * a / (1 + a) ^ 2}, 0, show = TRUE)
# Fraunhofer diffraction: central maximum plus physical side lobes.
add('Airy diffraction', 'circular aperture', function(z) {
  a <- rep(1, length(z)); i <- abs(z)>1e-10; v <- abs(z[i]); a[i] <- (2 * besselJ(v, 1) / v) ^ 2; a
}, 0, show = TRUE)
add('Sinc squared', 'single slit', function(z) {
  a <- rep(1, length(z)); i <- abs(z)>1e-10; a[i] <- (sin(z[i]) / z[i]) ^ 2; a
}, 0, show = TRUE)
add('Gumbel', 'standard', function(z) exp(1-z-exp(-z)), 0, show = TRUE)
# Davenport et al. (2014), ApJ 797:122.
add('Stellar flare template', 'Davenport 2014', function(z) {
  y <- numeric(length(z)); i <- z >= -1 & z <= 0; j <- z>0
  v <- z[i]; y[i] <- 1 + 1.941 * v-.175 * v ^ 2-2.246 * v ^ 3-1.125 * v ^ 4
  y[j] <- .6890 * exp(-1.600 * z[j]) + .3030 * exp(-.2783 * z[j]); y
}, 0, show = TRUE)
# Inverse Gaussian: mean 1, shape lambda=1/CV^2, mode known exactly.
# Same Cayley coordinate and FWHM-based window as all other profiles, K=1.
for(cv in c(.15, .3, .5, .7, 1, 2)) local({
  V <- cv; d <- 1.5 * V ^ 2; m <- 1 / (sqrt(1 + d ^ 2) + d)
  add('Inverse Gaussian', paste0('CV=', V), function(z) {
    y <- numeric(length(z)); i <- z>0; v <- z[i]
    y[i] <- exp(-.5 * log(2 * pi * V ^ 2)-1.5 * log(v)-(v-1) ^ 2 / (2 * V ^ 2 * v)); y
  }, m, show = V == .7)
})

# Additional profile families.
add('Hyperbolic secant', 'sech', function(z) {
  a <- exp(-abs(z)); 2 * a / (1 + a ^ 2)
}, 0, show = TRUE)
for(k in c(1.5, 2, 4)) local({
  K <- k
  add('Weibull', if(K == 2) 'shape=2 (Rayleigh)' else paste0('shape=', K),
      function(z) dweibull(z, shape = K), ((K-1) / K) ^ (1 / K), show = K == 2)
})
add('Maxwell-Boltzmann', 'speed distribution', function(z) {
  v <- pmax(z, 0); v ^ 2 * exp(-v ^ 2 / 2)
}, sqrt(2), show = TRUE)
for(a in c(1, 2, 5)) local({
  A <- a
  add('Frechet', paste0('shape=', A), function(z) {
    y <- numeric(length(z)); i <- z>0; v <- log(z[i]);
    y[i] <- exp(log(A)-(A + 1) * v-exp(-A * v)); y
  }, (A / (A + 1)) ^ (1 / A), show = A == 2)
})
add('Moyal', 'standard', function(z) exp(-.5 * (z + exp(-z))), 0, show = TRUE)
# Alpha function, a Gamma(shape=2) profile; new configuration, not a new family.
add('Gamma', 'shape=2 (alpha function)', function(z) dgamma(z, shape = 2), 1)
# Compact-support profiles. All have a zero reference and a unique mode.
add('Epanechnikov', 'parabolic', function(z) pmax(1-z ^ 2, 0), 0, show = TRUE)
add('Hann', 'raised cosine', function(z) {
  y <- numeric(length(z)); i <- abs(z) <= 1; y[i] <- (1 + cos(pi * z[i])) / 2; y
}, 0, show = TRUE)
add('Triangular', 'piecewise linear', function(z) pmax(1-abs(z), 0), 0, show = TRUE)

# Descriptive groups for reporting, not a claim of disjoint mathematical classes.
profile_group <- function(f) {
  if(f %in% c('Gaussian', 'Generalized Gaussian', 'Hyperbolic secant', 'Optical soliton')) return('1 Symmetric exponential-type')
  if(f %in% c('Lorentzian', 'Pearson VII', 'Voigt', 'Pseudo-Voigt', 'Fano', 'Doniach-Sunjic')) return('2 Algebraic and resonance')
  if(f %in% c('Skew-normal', 'Gamma', 'Lognormal', 'Gumbel', 'Weibull', 'Frechet', 'Maxwell-Boltzmann', 'Inverse Gaussian', 'Moyal')) return('3 Asymmetric distributions')
  if(f %in% c('EMG', 'BEMG', 'Difference of exponentials', 'Stellar flare template')) return('4 Kinetic and transient pulses')
  if(f %in% c('Epanechnikov', 'Hann', 'Triangular')) return('5 Compact support')
  if(f %in% c('Airy diffraction', 'Sinc squared')) return('6 Diffraction with sidelobes')
  if(f == '3D dipole') return('7 Dipolar profiles')
  stop(paste('Unclassified family:', f))
}

# Bracket first half-height crossing on each side of the mode.
# Important for Fano: its asymptote need not be zero.
cross <- function(f, m, dir, level) {
  fm <- f(m)
  if(length(fm) != 1L || !is.finite(fm) || fm <= level) return(NA_real_)
  d <- 1e-5; previous <- m
  for(i in seq_len(100L)) {
    z <- m + dir * d
    if(!is.finite(z) || abs(z)>1e8) return(NA_real_)
    fz <- f(z)
    # Check the bracket.
    if(length(fz) != 1L || !is.finite(fz)) return(NA_real_)
    if(fz <= level) return(uniroot(function(v) f(v)-level,
        sort(c(previous, z)), tol = 1e-11)$root)
    previous <- z; d <- d * 1.6
  }
  NA_real_
}
normalize <- function(p) {
  f <- p$fun
  m <- if(is.null(p$mode)) optimize(f, c(-10, 30), maximum = TRUE, tol = 1e-12)$maximum else p$mode
  hi <- if(is.null(p$hi)) f(m) else p$hi
  if(!is.finite(hi) || hi <= p$lo) stop('Invalid target range')
  g <- function(z) (f(z)-p$lo) / (hi-p$lo)
  # The two known infinite half-range cases have a prescribed reference scale.
  fallback <- (p$family == 'Fano' && p$par == 'q=1') ||
            (p$family == '3D dipole' && p$par == 'angle=90')
  if(fallback) {l <- NA_real_; r <- NA_real_; w <- 2} else {
    l <- cross(g, m, -1, .5); r <- cross(g, m, 1, .5)
    if(!is.finite(l) || !is.finite(r) || r <= l)
      stop('Failed to find a finite target half-height width; no silent substitution')
    w <- r-l
  }
  # Analytical far-field limits. Avoid extreme Bessel arguments solely for metadata.
  raw_limit <- if(p$family == 'Fano') 1 / (1 + as.numeric(sub('q=', '', p$par)) ^ 2) else 0
  asymptote <- (raw_limit-p$lo) / (hi-p$lo)
  list(f = function(z)g(m + w * z), mode = m, width = w,
       normalization = if(fallback)'reference width 2 (half-range width infinite)' else 'FWHM',
       left = (l-m) / w, right = (r-m) / w, asymptote = asymptote)
}
# Preflight every target before starting the expensive optimization.
Z <- lapply(P, function(p) {
  tryCatch({
    z <- normalize(p)
    yy <- z$f(xt)
    if(any(!is.finite(yy)) || abs(z$f(0)-1)>1e-8) stop('Invalid normalized target')
    z
  }, error = function(e) stop(sprintf('Target %s (%s): %s', p$family, p$par, conditionMessage(e)), call. = FALSE))
})
cat('Validated targets:', length(P), '\n')
# Separable nonlinear least squares; 2 nonlinear parameters, 3 linear coefficients.
fit_ls_original <- function(x, y) {
  basis <- function(z, c, h) {u <- (z-c) / h; cbind(1, 1 / (1 + u ^ 2), u / (1 + u ^ 2))}
  obj <- function(p, full = FALSE) {
    X <- basis(x, p[1], exp(p[2])); fit <- lm.fit(X, y)
    if(anyNA(fit$coefficients)) return(if(full) NULL else 1e10)
    if(full) return(fit$coefficients)
    mean(fit$residuals ^ 2)
  }
  starts <- expand.grid(c = c(-1, -.3, 0, .3, 1), h = c(.15, .5, 1.5))
  fits <- lapply(seq_len(nrow(starts)), function(i) optim(c(starts$c[i], log(starts$h[i])), obj,
      method = 'L-BFGS-B', lower = c(-Wfit * 2, log(.005)), upper = c(Wfit * 2, log(50)), control = list(factr = 1e4)))
  fit <- fits[[which.min(vapply(fits, function(o)o$value, numeric(1)))]]
  c0 <- fit$par[1]; h <- exp(fit$par[2]); co <- unname(obj(fit$par, TRUE))
  # Exact global range from the cosine representation.
  mid <- co[1] + co[2] / 2; amp <- sqrt(co[2] ^ 2 + co[3] ^ 2) / 2
  list(pred = function(z) drop(basis(z, c0, h) %*% co), c = c0, h = h, coef = co, minimum = mid-amp, maximum = mid + amp, tail = co[1], convergence = fit$convergence)
}
# Refine the least-squares fit using the analytical gradient.
fit_ls <- function(x, y, old) {
  basis <- function(z, c, h) {u <- (z-c) / h; cbind(1, 1 / (1 + u ^ 2), u / (1 + u ^ 2))}
  lower <- c(-Wfit * 2, log(.005)); upper <- c(Wfit * 2, log(50))
  ev <- function(p) {
    h <- exp(p[2]); u <- (x-p[1]) / h; d <- 1 + u ^ 2
    X <- cbind(1, 1 / d, u / d); f <- lm.fit(X, y)
    if(anyNA(f$coefficients)) return(list(value = 1e10, gradient = c(0, 0)))
    b <- f$coefficients; r <- f$residuals
    deriv_c <- (2 * b[2] * u + b[3] * (u ^ 2-1)) / (h * d ^ 2)
    deriv_l <- (2 * b[2] * u ^ 2 + b[3] * u * (u ^ 2-1)) / d ^ 2
    list(value = mean(r ^ 2), gradient = -2 * c(mean(r * deriv_c), mean(r * deriv_l)), coef = unname(b))
  }
  fn <- function(p) ev(p)$value; gr <- function(p) ev(p)$gradient
  grid <- expand.grid(c = sort(unique(c(seq(-2, 2, by = .25), -5, 5))),
                    h = exp(seq(log(.025), log(8), length.out = 21)))
  points <- cbind(grid$c, log(grid$h))
  scores <- apply(points, 1, fn)
  idx <- order(scores)[seq_len(min(16, length(scores)))]
  starts <- rbind(c(old$c, log(old$h)), points[idx, , drop = FALSE],
                as.matrix(expand.grid(c = c(-1, -.3, 0, .3, 1), h = log(c(.15, .5, 1.5)))))
  best <- list(par = c(old$c, log(old$h)), value = mean((y-old$pred(x)) ^ 2), convergence = old$convergence)
  for(j in seq_len(nrow(starts))) {
    o <- tryCatch(optim(starts[j, ], fn, gr, method = 'L-BFGS-B', lower = lower, upper = upper,
       control = list(factr = 10, pgtol = 1e-10, maxit = 1000)), error = function(e)NULL)
    if(!is.null(o) && is.finite(o$value) && o$value<best$value) best <- o
  }
  c0 <- best$par[1]; h <- exp(best$par[2]); co <- ev(best$par)$coef
  mid <- co[1] + co[2] / 2; amp <- sqrt(co[2] ^ 2 + co[3] ^ 2) / 2
  list(pred = function(z)drop(basis(z, c0, h) %*% co), c = c0, h = h, coef = co,
       minimum = mid-amp, maximum = mid + amp, tail = co[1], convergence = best$convergence,
       gradient_norm = sqrt(sum(gr(best$par) ^ 2)),
       at_bound = any(abs(best$par-lower)<1e-6 | abs(best$par-upper)<1e-6))
}
metrics <- function(y, yhat) c(R2 = 1-sum((y-yhat) ^ 2) / sum((y-mean(y)) ^ 2), RMSE = sqrt(mean((y-yhat) ^ 2)), MaxAE = max(abs(y-yhat)))

# Convert to FMM parameters in the Cayley coordinate.
fmm_parameters <- function(fit) {
  c0 <- unname(fit$c); h <- unname(fit$h); co <- unname(fit$coef)
  z0 <- complex(real = c0, imaginary = h)
  a <- (1 + 1i * z0) / (1-1i * z0)
  r <- Mod(a); alpha <- if(r<1e-12) 0 else Arg(-a)
  omega <- (1-r) / (1 + r)
  # At t=alpha the standard FMM phase is zero.
  # Use complex boundary formula, avoiding tan at alpha=pi.
  zz <- exp(1i * alpha)
  B <- (zz-a) / (1-Conj(a) * zz)
  # e^{i phi(x)} = (1+i*u)/(1-i*u); evaluate at x=0.
  B0 <- (1-a) / (1-Conj(a))
  phase0 <- (1-1i * c0 / h) / (1 + 1i * c0 / h)
  rot <- phase0 / B0
  beta <- Arg(complex(real = co[2], imaginary = -co[3]) * rot * B)
  c(M = co[1] + co[2] / 2, A = sqrt(co[2] ^ 2 + co[3] ^ 2) / 2, alpha = alpha %% (2 * pi), beta = beta %% (2 * pi), omega = omega)
}
fmm_eval <- function(t, p) p['M'] + p['A'] * cos(p['beta'] + 2 * atan2(p['omega'] * sin((t-p['alpha']) / 2), cos((t-p['alpha']) / 2)))
R <- list(); curves <- list()
for(i in seq_along(P)) {
 p <- P[[i]]; z <- Z[[i]]; f <- z$f; y <- f(x); yt <- f(xt)
 old <- fit_ls_original(x, y); ls <- fit_ls(x, y, old); fp <- fmm_parameters(ls)
 oldm <- metrics(y, old$pred(x))
 yh <- fmm_eval(2 * atan(x), fp); yht <- fmm_eval(2 * atan(xt), fp)
 check <- max(abs(yht-ls$pred(xt)))
 if(!is.finite(check) || check >= 1e-8) {
   stop(sprintf('FMM equivalence failed: profile %d (%s, %s), error=%g; names=%s',
                i, p$family, p$par, check, paste(names(fp), collapse = ',')))
 }
 m <- metrics(y, yh); mt <- metrics(yt, yht); local <- abs(x) <= 1; tail <- abs(xt)>Wfit
 # Global maximum: evaluate phase beta+phi=0 using rational coordinates.
 co <- ls$coef; upeak <- if(abs(co[3])<1e-12) {if(co[2]>0) 0 else Inf} else if(co[2] >= 0) co[3] / (sqrt(co[2] ^ 2 + co[3] ^ 2) + co[2]) else (sqrt(co[2] ^ 2 + co[3] ^ 2)-co[2]) / co[3]
 peak <- ls$c + ls$h * upeak
 l <- if(is.finite(peak)) cross(ls$pred, peak, -1, .5) else NA_real_
 r <- if(is.finite(peak)) cross(ls$pred, peak, 1, .5) else NA_real_
 R[[i]] <- data.frame(id = i, family = p$family, parameters = p$par, normalization = z$normalization,
 R2_original = oldm[1], delta_R2 = m[1]-oldm[1], gradient_norm = ls$gradient_norm, at_bound = ls$at_bound,
 R2 = m[1], RMSE = m[2], MaxAE = m[3], RMSE_wide = mt[2], MaxAE_wide = mt[3],
 RMSE_peak = sqrt(mean((y[local]-yh[local]) ^ 2)), MaxAE_peak = max(abs(y[local]-yh[local])),
 RMSE_external = sqrt(mean((yt[tail]-yht[tail]) ^ 2)), peak_location = peak, peak_height = ls$maximum,
 FWHM_at_target_half = r-l, target_FWHM = if(z$normalization == 'FWHM') 1 else NA_real_,
 fit_minimum = ls$minimum, fit_asymptote = ls$tail, target_asymptote_left = z$asymptote, target_asymptote_right = z$asymptote,
 M = fp['M'], A = fp['A'], alpha = fp['alpha'], beta = fp['beta'], omega = fp['omega'], convergence = ls$convergence, check_FMM = check, row.names = NULL)
 curves[[i]] <- data.frame(id = i, family = p$family, parameters = p$par, x = xt, target = yt, FMM = yht)
 cat(i, p$family, p$par, ' R2=', round(m[1], 5), '\n')
}
res <- do.call(rbind, R); cv <- do.call(rbind, curves)
res$exact <- res$family %in% c('Lorentzian', 'Fano') | (res$family == 'Pearson VII' & res$parameters == 'm=1')
res$duplicate_shape <- res$family == 'Generalized Gaussian' & res$parameters == 'p=2'
res$new_profile <- res$family %in% c('Optical soliton', 'Airy diffraction', 'Sinc squared', 'Gumbel', 'Stellar flare template', 'Inverse Gaussian', 'Hyperbolic secant', 'Weibull', 'Maxwell-Boltzmann', 'Frechet', 'Moyal', 'Epanechnikov', 'Hann', 'Triangular') | res$parameters == 'shape=2 (alpha function)'
res$group <- vapply(res$family, profile_group, character(1))
res$diffraction <- res$family %in% c('Airy diffraction', 'Sinc squared')
res$compact_support <- res$family %in% c('Epanechnikov', 'Hann', 'Triangular')
res$signed_dipole <- res$family == '3D dipole' & res$parameters != 'symmetric'
res$reference_width <- res$normalization != 'FWHM'
write.csv(res, file.path(out, 'RESULTADOS.csv'), row.names = FALSE)
write.csv(res[, c('family', 'parameters', 'new_profile', 'R2_original', 'R2', 'delta_R2', 'convergence', 'gradient_norm', 'at_bound')], file.path(out, 'COMPARACION_OPTIMIZACION.csv'), row.names = FALSE)
write.csv(cv, file.path(out, 'CURVAS.csv'), row.names = FALSE)
summary_rows <- lapply(split(res, res$family), function(d)data.frame(family = d$family[1], n = nrow(d), median_R2 = median(d$R2), min_R2 = min(d$R2), median_RMSE = median(d$RMSE), worst_MaxAE = max(d$MaxAE), worst_MaxAE_wide = max(d$MaxAE_wide)))
family_summary <- do.call(rbind, summary_rows)
family_summary$group <- vapply(family_summary$family, profile_group, character(1))
family_summary <- family_summary[order(family_summary$group, family_summary$family), ]
write.csv(family_summary, file.path(out, 'RESUMEN_FAMILIAS.csv'), row.names = FALSE)
# Summaries excluding exact and duplicate profiles.
nonexact <- res[!res$exact, ]
summary_paper <- function(d)data.frame(n = nrow(d), median_R2 = median(d$R2), min_R2 = min(d$R2), above_095 = sum(d$R2>.95), above_099 = sum(d$R2>.99))
sets <- list(original = nonexact[!nonexact$new_profile, ], all = nonexact,
           distinct_without_diffraction = nonexact[!nonexact$duplicate_shape & !nonexact$diffraction, ],
           diffraction = nonexact[nonexact$diffraction, ],
           compact_support = nonexact[nonexact$compact_support, ],
           unimodal_without_signed_dipoles = nonexact[!nonexact$duplicate_shape & !nonexact$diffraction & !nonexact$signed_dipole, ])
write.csv(do.call(rbind, lapply(sets, summary_paper)), file.path(out, 'RESUMEN_PAPER.csv'))
# Group summaries for distinct non-exact shapes; retain all profiles in RESULTADOS.
distinct <- nonexact[!nonexact$duplicate_shape, ]
write.csv(do.call(rbind, lapply(split(distinct, distinct$group), summary_paper)),
          file.path(out, 'RESUMEN_GRUPOS.csv'))
paper_families <- do.call(rbind, lapply(split(distinct, distinct$family), summary_paper))
write.csv(paper_families, file.path(out, 'RESUMEN_FAMILIAS_ARTICULO.csv'))
write.csv(distinct[order(distinct$group, distinct$family), ],
          file.path(out, 'RESULTADOS_ORDENADOS.csv'), row.names = FALSE)
plot_profiles <- function(ids, file, wide = FALSE) {
 pdf(file, width = 10, height = 8); par(mfrow = c(3, 3), mar = c(3.2, 3.2, 2.4, .7), mgp = c(1.8, .55, 0))
 for(i in ids) {
 a <- curves[[i]]; a <- a[abs(a$x) <= (if(wide) Wtest else Wfit), ]
 plot(a$x, a$target, type = 'l', lwd = 2, col = 'black', ylim = range(a[, c('target', 'FMM')]), xlab = 'Coordinate (FWHM units)', ylab = 'Normalized height', main = paste(P[[i]]$family, P[[i]]$par, sep = '\n'), cex.main = .85)
 lines(a$x, a$FMM, col = '#B2182B', lty = 2, lwd = 2)
 legend('topright', paste0('R2 = ', sprintf('%.4f', res$R2[i])), bty = 'n', cex = .65)
 }
 dev.off()
}
main <- c('Gaussian', 'Voigt', 'Pseudo-Voigt', 'Pearson VII', 'Skew-normal', 'EMG', 'BEMG', 'Doniach-Sunjic', 'Generalized Gaussian')
idx <- vapply(main, function(f) which(res$family == f & vapply(P, function(p)p$show, logical(1)))[1], integer(1))
plot_profiles(idx, file.path(out, 'FIGURA_PERFILES.pdf'))
plot_profiles(idx, file.path(out, 'FIGURA_COLAS.pdf'), TRUE)
plot_profiles(which(res$new_profile), file.path(out, 'FIGURA_NUEVOS.pdf'))
plot_profiles(res$id[order(res$group, res$family)], file.path(out, 'FIGURA_TODOS.pdf'))
plot_profiles(which(res$diffraction), file.path(out, 'FIGURA_DIFRACCION.pdf'))
plot_profiles(which(res$compact_support), file.path(out, 'FIGURA_SOPORTE_FINITO.pdf'))
for(g in unique(res$group)) {
  ids <- which(res$group == g)
  plot_profiles(ids, file.path(out, paste0('FIGURA_GRUPO_', substr(g, 1, 1), '.pdf')))
}
pdf(file.path(out, 'FIGURA_ERRORES.pdf'), width = 10, height = 7)
par(mar = c(5, 12, 2, 1)); fam <- unique(res$family); yy <- seq_along(fam)
plot(NA, xlim = c(0, max(res$MaxAE_wide) * 1.05), ylim = c(.5, length(fam) + .5), yaxt = 'n', xlab = 'Maximum absolute error (wide interval)', ylab = ''); axis(2, at = yy, labels = fam, las = 1, cex.axis = .8)
for(j in yy) {v <- res$MaxAE_wide[res$family == fam[j]]; segments(min(v), j, max(v), j, col = '#B2182B'); points(v, rep(j, length(v)), pch = 19, col = '#B2182B')}
dev.off()
print(family_summary, row.names = FALSE)
cat('Families:', length(unique(res$family)), ' configurations:', nrow(res), ' exact:', sum(res$exact), '\n')
cat('\nOutput:', normalizePath(out), '\n')
