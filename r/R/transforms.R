#' Fit OAK-Q / OAK-Q* quartile-anchored arcsinh normalization
#'
#' @param tr Numeric training vector.
#' @param star Logical; if TRUE uses OAK-Q* multiplicative factor ph * (1 + g).
#' @param k Tail divisor for upper/lower excesses.
#' @param c Minimum tail scale multiplier relative to robust scale s.
#' @return A list with `transform(x)`, `inverse(y)`, and metadata `params`.
oakq_fit <- function(tr, star = FALSE, k = 2.0, c = 1.0) {
  clean <- tr[is.finite(tr)]
  if (length(clean) == 0L) stop("Training vector contains no finite values.")

  qs <- stats::quantile(clean, probs = c(0.25, 0.50, 0.75), names = FALSE, type = 7)
  q1 <- qs[1]; q2 <- qs[2]; q3 <- qs[3]
  iqr_scale <- (q3 - q1) / 1.349
  span <- max(clean) - min(clean)
  s <- if (iqr_scale > 1e-12) iqr_scale else max(span / 1.349, 1e-9)
  deg <- isTRUE(iqr_scale <= 1e-12 && span == 0)

  eps <- 1e-6 * s
  d21 <- max(q2 - q1, eps)
  d32 <- max(q3 - q2, eps)
  dp <- max(max(clean) - q3, c * s) / k
  dm <- max(q1 - min(clean), c * s) / k

  transform_fn <- function(x) {
    out <- rep(NA_real_, length(x))
    ok <- is.finite(x)
    if (!any(ok)) return(out)
    xm <- x[ok]
    if (deg) {
      out[ok] <- 0
      return(out)
    }
    ph <- ifelse(xm < q1, -1 - (q1 - xm) / dm,
          ifelse(xm < q2, (xm - q2) / d21,
          ifelse(xm <= q3, (xm - q2) / d32, 1 + (xm - q3) / dp)))
    g <- asinh(abs(xm - q2) / s)
    out[ok] <- if (isTRUE(star)) ph * (1 + g) else ph * g
    out
  }

  inverse_scalar <- function(y) {
    if (!is.finite(y)) return(NA_real_)
    if (y == 0 && !isTRUE(star)) return(q2)
    if (deg) return(q2)

    lo <- q1; hi <- q3
    step <- max(q3 - q1, s, 1e-9)
    for (i in seq_len(250)) {
      if (transform_fn(lo) <= y) break
      lo <- lo - step; step <- step * 2
    }
    step <- max(q3 - q1, s, 1e-9)
    for (i in seq_len(250)) {
      if (transform_fn(hi) >= y) break
      hi <- hi + step; step <- step * 2
    }

    f <- function(xv) transform_fn(xv) - y
    flo <- f(lo); fhi <- f(hi)
    if (flo == 0) return(lo)
    if (fhi == 0) return(hi)
    if (flo * fhi > 0) return(min(max(q2, lo), hi))
    stats::uniroot(f, interval = c(lo, hi), tol = 1e-12, maxiter = 500)$root
  }

  list(
    transform = transform_fn,
    inverse = function(y) vapply(y, inverse_scalar, numeric(1)),
    params = list(q1 = q1, q2 = q2, q3 = q3, s = s, star = isTRUE(star), degenerate = deg)
  )
}

#' Fit OAK-S (K-knot monotonic spline normalizer with linear tail extrapolation)
oaks_fit <- function(tr, probs = c(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)) {
  clean <- tr[is.finite(tr)]
  if (length(clean) == 0L) stop("Training vector contains no finite values.")

  t_knots <- stats::quantile(clean, probs = probs, names = FALSE, type = 7)
  z_knots <- stats::qnorm(probs)
  keep <- !duplicated(t_knots)
  ut <- t_knots[keep]; uz <- z_knots[keep]
  deg <- length(ut) < 2L

  if (!deg) {
    sp <- stats::splinefun(ut, uz, method = "monoH.FC")
    span <- max(ut[length(ut)] - ut[1], 1e-12)
    base <- (uz[length(uz)] - uz[1]) / span
    cL <- max(sp(ut[1], deriv = 1), 0.05 * base)
    cR <- max(sp(ut[length(ut)], deriv = 1), 0.05 * base)
  }

  function(x) {
    out <- rep(NA_real_, length(x))
    ok <- is.finite(x)
    if (!any(ok)) return(out)
    xm <- x[ok]
    if (deg) {
      out[ok] <- 0
      return(out)
    }
    clipped <- pmin(pmax(xm, ut[1]), ut[length(ut)])
    ym <- sp(clipped)
    left <- xm < ut[1]
    right <- xm > ut[length(ut)]
    if (any(left)) ym[left] <- uz[1] + cL * (xm[left] - ut[1])
    if (any(right)) ym[right] <- uz[length(uz)] + cR * (xm[right] - ut[length(ut)])
    out[ok] <- ym
    out
  }
}

#' Ordered Quantile Normalization (ORQ) baseline with linear tail extrapolation
fit_orq <- function(tr) {
  clean <- tr[is.finite(tr)]
  if (length(clean) == 0L) stop("Training vector contains no finite values.")
  xs <- sort(clean)
  n <- length(xs)
  ranks <- rank(xs, ties.method = "average")
  z <- stats::qnorm(ranks / (n + 1))
  keep <- !duplicated(xs)
  ux <- xs[keep]; uz <- z[keep]
  if (length(ux) < 2L) {
    return(function(x) ifelse(is.finite(x), 0, NA_real_))
  }
  k <- min(max(2L, as.integer(ceiling(0.05 * length(ux)))), length(ux) - 1L)
  sL <- (uz[1 + k] - uz[1]) / max(ux[1 + k] - ux[1], 1e-12)
  m <- length(ux)
  sR <- (uz[m] - uz[m - k]) / max(ux[m] - ux[m - k], 1e-12)

  function(x) {
    out <- rep(NA_real_, length(x))
    ok <- is.finite(x)
    if (!any(ok)) return(out)
    xm <- x[ok]
    ym <- stats::approx(ux, uz, xout = xm, rule = 2)$y
    left <- xm < ux[1]
    right <- xm > ux[m]
    if (any(left)) ym[left] <- uz[1] + sL * (xm[left] - ux[1])
    if (any(right)) ym[right] <- uz[m] + sR * (xm[right] - ux[m])
    out[ok] <- ym
    out
  }
}

#' Yeo-Johnson baseline (MLE via stats::optim)
fit_yj_approx <- function(tr) {
  clean <- tr[is.finite(tr)]
  if (length(clean) == 0L || stats::sd(clean) == 0) {
    return(function(x) ifelse(is.finite(x), 0, NA_real_))
  }
  yj_vec <- function(v, lam) {
    pos <- v >= 0
    out <- numeric(length(v))
    if (any(pos)) {
      vp <- v[pos]
      out[pos] <- if (abs(lam) < 1e-8) log1p(vp) else ((vp + 1)^lam - 1) / lam
    }
    if (any(!pos)) {
      vn <- v[!pos]
      out[!pos] <- if (abs(lam - 2) < 1e-8) -log1p(-vn) else -((-vn + 1)^(2 - lam) - 1) / (2 - lam)
    }
    out
  }
  nll <- function(lam) {
    zt <- yj_vec(clean, lam)
    s <- stats::sd(zt)
    if (!is.finite(s) || s <= 1e-12) return(1e12)
    jac <- sum(ifelse(clean >= 0, (lam - 1) * log1p(pmax(clean, 0)), (1 - lam) * log1p(pmax(-clean, 0))))
    0.5 * length(clean) * log(2 * pi * s^2) + sum((zt - mean(zt))^2) / (2 * s^2) - jac
  }
  lam_hat <- stats::optim(1.0, nll, method = "Brent", lower = -3, upper = 3)$par
  function(x) {
    out <- rep(NA_real_, length(x))
    ok <- is.finite(x)
    if (any(ok)) out[ok] <- yj_vec(x[ok], lam_hat)
    out
  }
}

#' Shifted Box-Cox baseline (MLE via stats::optim)
fit_bc_approx <- function(tr) {
  clean <- tr[is.finite(tr)]
  if (length(clean) == 0L || stats::sd(clean) == 0) {
    return(function(x) ifelse(is.finite(x), 0, NA_real_))
  }
  qs <- stats::quantile(clean, probs = c(0.25, 0.75), names = FALSE)
  shift <- -min(clean) + 0.01 * max(qs[2] - qs[1], 1e-6)
  xs <- pmax(clean + shift, 1e-8)
  nll <- function(lam) {
    zt <- if (abs(lam) < 1e-8) log(xs) else (xs^lam - 1) / lam
    s <- stats::sd(zt)
    if (!is.finite(s) || s <= 1e-12) return(1e12)
    0.5 * length(xs) * log(2 * pi * s^2) + sum((zt - mean(zt))^2) / (2 * s^2) - (lam - 1) * sum(log(xs))
  }
  lam_hat <- stats::optim(1.0, nll, method = "Brent", lower = -3, upper = 3)$par
  function(x) {
    out <- rep(NA_real_, length(x))
    ok <- is.finite(x)
    if (any(ok)) {
      xv <- pmax(x[ok] + shift, 1e-8)
      out[ok] <- if (abs(lam_hat) < 1e-8) log(xv) else (xv^lam_hat - 1) / lam_hat
    }
    out
  }
}
