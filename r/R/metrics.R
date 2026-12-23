robust_std <- function(z) {
  zf <- z[is.finite(z)]
  qs <- stats::quantile(zf, probs = c(0.25, 0.50, 0.75), names = FALSE)
  scale <- max((qs[3] - qs[1]) / 1.349, 1e-12)
  (z - qs[2]) / scale
}

central_err <- function(z) {
  zf <- z[is.finite(z)]
  if (length(zf) < 5L) return(NA_real_)
  probs <- seq(0.05, 0.95, length.out = 19)
  rz <- robust_std(zf)
  mean(abs(stats::quantile(rz, probs = probs, names = FALSE) - stats::qnorm(probs)))
}

ad_stat <- function(z) {
  zf <- z[is.finite(z)]
  if (length(zf) < 8L || stats::sd(zf) <= 1e-12) return(NA_real_)
  zn <- (zf - mean(zf)) / stats::sd(zf)
  n <- length(zn)
  s <- sort(stats::pnorm(zn))
  s <- pmin(pmax(s, 1e-15), 1 - 1e-15)
  i <- seq_len(n)
  -n - mean((2 * i - 1) * (log(s) + log(1 - rev(s))))
}

shapiro_p <- function(z) {
  zf <- z[is.finite(z)]
  if (length(zf) < 3L || length(zf) > 5000L) return(NA_real_)
  if (stats::sd(zf) == 0) return(NA_real_)
  stats::shapiro.test(zf)$p.value
}

roundtrip_rel_err <- function(original, reconstructed) {
  ok <- is.finite(original) & is.finite(reconstructed)
  if (!any(ok)) return(NA_real_)
  max(abs(reconstructed[ok] - original[ok]) / (1 + abs(original[ok])))
}
