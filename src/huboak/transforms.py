"""Anchored, order-preserving, knot-based normalizations and baseline wrappers."""
from __future__ import annotations

import numpy as np
from scipy import optimize, stats
from scipy.interpolate import PchipInterpolator


def _clean_train(tr: np.ndarray) -> np.ndarray:
    arr = np.asarray(tr, dtype=float).ravel()
    finite = arr[np.isfinite(arr)]
    if finite.size == 0:
        raise ValueError("Training array contains no finite values.")
    return finite


class OAKQ:
    """Quartile-anchored arcsinh transformation with exact bracketing inverse.

    Parameters
    ----------
    tr : array-like
        Training sample used to estimate quartiles and tail scales.
    star : bool, default=False
        If True, uses the OAK-Q* multiplicative factor ``ph * (1 + g)``.
    k : float, default=2.0
        Tail scale divisor for upper/lower excesses.
    c : float, default=1.0
        Minimum tail scale multiplier relative to robust scale ``s``.
    """

    def __init__(self, tr, star: bool = False, k: float = 2.0, c: float = 1.0):
        clean = _clean_train(tr)
        self.star = bool(star)
        self.k = float(k)
        self.c = float(c)

        self.q1, self.q2, self.q3 = np.percentile(clean, [25.0, 50.0, 75.0])
        iqr_scale = (self.q3 - self.q1) / 1.349
        span = float(clean.max() - clean.min())
        fallback_scale = span / 1.349 if span > 0 else 1.0
        self.s = float(iqr_scale if iqr_scale > 1e-12 else max(fallback_scale, 1e-9))
        self.degenerate = bool(iqr_scale <= 1e-12 and span == 0.0)

        eps = 1e-6 * self.s
        self.d21 = float(max(self.q2 - self.q1, eps))
        self.d32 = float(max(self.q3 - self.q2, eps))
        self.dp = float(max(clean.max() - self.q3, self.c * self.s) / self.k)
        self.dm = float(max(self.q1 - clean.min(), self.c * self.s) / self.k)

    def _transform_finite(self, x: np.ndarray) -> np.ndarray:
        v = np.abs(x - self.q2)
        ph = np.where(
            x < self.q1,
            -1.0 - (self.q1 - x) / self.dm,
            np.where(
                x < self.q2,
                (x - self.q2) / self.d21,
                np.where(x <= self.q3, (x - self.q2) / self.d32, 1.0 + (x - self.q3) / self.dp),
            ),
        )
        g = np.arcsinh(v / self.s)
        f = (1.0 + g) if self.star else g
        # CORREÇÃO 1: sinal explícito garante monotonicidade para x < q2.
        return np.sign(x - self.q2) * np.abs(ph) * f

    def __call__(self, x) -> np.ndarray:
        arr = np.asarray(x, dtype=float)
        out = np.full(arr.shape, np.nan, dtype=float)
        mask = np.isfinite(arr)
        if np.any(mask):
            out[mask] = self._transform_finite(arr[mask])
        return out

    def transform(self, x) -> np.ndarray:
        return self(x)

    def inverse_scalar(self, y: float) -> float:
        if not np.isfinite(y):
            return float("nan")
        # CORREÇÃO 2: y == 0 -> q2 para ambos star=False e star=True.
        if y == 0.0:
            return float(self.q2)
        if self.degenerate:
            return float(self.q2)

        lo, hi = float(self.q1), float(self.q3)
        step = max(float(self.q3 - self.q1), self.s, 1e-9)
        for _ in range(250):
            if self._transform_finite(np.array([lo]))[0] <= y:
                break
            lo -= step
            step *= 2.0

        step = max(float(self.q3 - self.q1), self.s, 1e-9)
        for _ in range(250):
            if self._transform_finite(np.array([hi]))[0] >= y:
                break
            hi += step
            step *= 2.0

        f_lo = self._transform_finite(np.array([lo]))[0] - y
        f_hi = self._transform_finite(np.array([hi]))[0] - y
        if abs(f_lo) == 0.0:
            return lo
        if abs(f_hi) == 0.0:
            return hi
        # CORREÇÃO 3: bracketing falho retorna NaN (não mascara com q2).
        if f_lo * f_hi > 0:
            return float("nan")

        return float(
            optimize.brentq(
                lambda xv: float(self._transform_finite(np.array([xv]))[0] - y),
                lo,
                hi,
                xtol=1e-13,
                rtol=1e-13,
                maxiter=500,
            )
        )

    def inverse(self, y) -> np.ndarray:
        arr = np.asarray(y, dtype=float)
        out = np.full(arr.shape, np.nan, dtype=float)
        mask = np.isfinite(arr)
        if np.any(mask):
            flat = arr[mask].ravel()
            inv_flat = np.array([self.inverse_scalar(float(v)) for v in flat], dtype=float)
            out[mask] = inv_flat.reshape(arr[mask].shape)
        return out


class OAKS:
    """Compact PCHIP quantile-knot normalizer (OAK-S) with linear tail extrapolation."""

    def __init__(self, tr, probs=(0.01, 0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95, 0.99)):
        clean = _clean_train(tr)
        ps = np.asarray(probs, dtype=float)
        t = np.quantile(clean, ps)
        z = stats.norm.ppf(ps)

        ut, idx = np.unique(t, return_index=True)
        uz = z[idx]
        self.ut = ut
        self.uz = uz
        self.degenerate = len(ut) < 2

        if not self.degenerate:
            self.pch = PchipInterpolator(ut, uz, extrapolate=False)
            span = max(float(ut[-1] - ut[0]), 1e-12)
            base = float((uz[-1] - uz[0]) / span)
            deriv = self.pch.derivative()
            self.cL = max(float(deriv(ut[0])), 0.05 * base)
            self.cR = max(float(deriv(ut[-1])), 0.05 * base)
        else:
            self.pch = None
            self.cL = 1.0
            self.cR = 1.0

    def __call__(self, x) -> np.ndarray:
        arr = np.asarray(x, dtype=float)
        out = np.full(arr.shape, np.nan, dtype=float)
        mask = np.isfinite(arr)
        if not np.any(mask):
            return out

        xm = arr[mask]
        if self.degenerate:
            out[mask] = 0.0
            return out

        clipped = np.clip(xm, self.ut[0], self.ut[-1])
        ym = self.pch(clipped)
        left = xm < self.ut[0]
        right = xm > self.ut[-1]
        if np.any(left):
            ym[left] = self.uz[0] + self.cL * (xm[left] - self.ut[0])
        if np.any(right):
            ym[right] = self.uz[-1] + self.cR * (xm[right] - self.ut[-1])
        out[mask] = ym
        return out

    def transform(self, x) -> np.ndarray:
        return self(x)

    def inverse_scalar(self, y: float) -> float:
        if not np.isfinite(y):
            return float("nan")
        if self.degenerate:
            return float(self.ut[0])

        z_lo, z_hi = float(self.uz[0]), float(self.uz[-1])
        x_lo, x_hi = float(self.ut[0]), float(self.ut[-1])

        if y < z_lo:
            return x_lo + (y - z_lo) / self.cL
        if y > z_hi:
            return x_hi + (y - z_hi) / self.cR

        f_lo = float(self.pch(x_lo)) - y
        f_hi = float(self.pch(x_hi)) - y
        if f_lo == 0.0:
            return x_lo
        if f_hi == 0.0:
            return x_hi

        return float(
            optimize.brentq(
                lambda xv: float(self.pch(xv)) - y,
                x_lo,
                x_hi,
                xtol=1e-13,
                rtol=1e-13,
                maxiter=500,
            )
        )

    def inverse(self, y) -> np.ndarray:
        arr = np.asarray(y, dtype=float)
        out = np.full(arr.shape, np.nan, dtype=float)
        mask = np.isfinite(arr)
        if np.any(mask):
            flat = arr[mask].ravel()
            inv_flat = np.array([self.inverse_scalar(float(v)) for v in flat], dtype=float)
            out[mask] = inv_flat.reshape(arr[mask].shape)
        return out


def fit_yj(tr):
    clean = _clean_train(tr)
    if np.allclose(clean, clean[0]):
        return lambda x: np.where(np.isfinite(x), 0.0, np.nan)
    lam = float(stats.yeojohnson(clean)[1])
    return lambda x: stats.yeojohnson(np.asarray(x, dtype=float), lmbda=lam)


def fit_bc(tr):
    clean = _clean_train(tr)
    q25, q75 = np.percentile(clean, [25.0, 75.0])
    # CORREÇÃO 4: shift nunca negativo (evita distorcer dados positivos).
    shift = max(0.0, -float(clean.min()) + 0.01 * max(float(q75 - q25), 1e-6))
    shifted = np.maximum(clean + shift, 1e-8)
    if np.allclose(shifted, shifted[0]):
        return lambda x: np.where(np.isfinite(x), 0.0, np.nan)
    lam = float(stats.boxcox(shifted)[1])

    def transform(x):
        arr = np.asarray(x, dtype=float)
        out = np.full(arr.shape, np.nan, dtype=float)
        mask = np.isfinite(arr)
        if np.any(mask):
            out[mask] = stats.boxcox(np.maximum(arr[mask] + shift, 1e-8), lmbda=lam)
        return out

    return transform


def fit_orq(tr):
    clean = _clean_train(tr)
    xs = np.sort(clean)
    n = xs.size
    ranks = stats.rankdata(xs, method="average")
    z = stats.norm.ppf(ranks / (n + 1.0))
    ux, idx = np.unique(xs, return_index=True)
    uz = z[idx]
    if ux.size < 2:
        return lambda x: np.where(np.isfinite(x), 0.0, np.nan)

    k = max(2, int(np.ceil(0.05 * ux.size)))
    k = min(k, ux.size - 1)
    sL = (uz[k] - uz[0]) / max(float(ux[k] - ux[0]), 1e-12)
    sR = (uz[-1] - uz[-k - 1]) / max(float(ux[-1] - ux[-k - 1]), 1e-12)

    def transform(x):
        arr = np.asarray(x, dtype=float)
        out = np.full(arr.shape, np.nan, dtype=float)
        mask = np.isfinite(arr)
        if np.any(mask):
            xm = arr[mask]
            ym = np.interp(xm, ux, uz)
            ym = np.where(xm < ux[0], uz[0] + sL * (xm - ux[0]), ym)
            ym = np.where(xm > ux[-1], uz[-1] + sR * (xm - ux[-1]), ym)
            out[mask] = ym
        return out

    return transform


def fit_shash(tr):
    clean = _clean_train(tr)
    q1, q2, q3 = np.percentile(clean, [25.0, 50.0, 75.0])
    scale0 = max(float((q3 - q1) / 1.349), 1e-6)

    def unpack(p):
        return p[0], float(np.exp(p[1])), p[2], float(np.exp(p[3]))

    def nll(p):
        mu, sg, nu, ta = unpack(p)
        u = (clean - mu) / (sg * ta)
        a = ta * np.arcsinh(u) - nu
        z = np.sinh(a)
        ll = (
            stats.norm.logpdf(z)
            + np.log(np.maximum(np.cosh(a), 1e-12))
            + np.log(ta)
            - 0.5 * np.log1p(u * u)
            - np.log(sg * ta)
        )
        val = -float(np.sum(ll))
        return val if np.isfinite(val) else 1e12

    p0 = [float(q2), float(np.log(scale0)), 0.0, 0.0]
    res = optimize.minimize(
        nll,
        p0,
        method="Nelder-Mead",
        options={"maxiter": 1500, "xatol": 1e-6, "fatol": 1e-8},
    )
    mu, sg, nu, ta = unpack(res.x)

    def transform(x):
        arr = np.asarray(x, dtype=float)
        out = np.full(arr.shape, np.nan, dtype=float)
        mask = np.isfinite(arr)
        if np.any(mask):
            xm = arr[mask]
            out[mask] = np.sinh(ta * np.arcsinh((xm - mu) / (sg * ta)) - nu)
        return out

    return transform
