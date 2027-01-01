"""Out-of-sample normality and round-trip audit metrics."""
from __future__ import annotations

import numpy as np
from scipy import stats

PROBS = np.linspace(0.05, 0.95, 19)
QN = stats.norm.ppf(PROBS)


def robust_std(z) -> np.ndarray:
    arr = np.asarray(z, dtype=float)
    finite = arr[np.isfinite(arr)]
    q1, q2, q3 = np.percentile(finite, [25.0, 50.0, 75.0])
    scale = max(float((q3 - q1) / 1.349), 1e-12)
    return (arr - q2) / scale


def central_err(z) -> float:
    arr = np.asarray(z, dtype=float)
    finite = arr[np.isfinite(arr)]
    if finite.size < 5:
        return float("nan")
    rz = robust_std(finite)
    return float(np.mean(np.abs(np.quantile(rz, PROBS) - QN)))


def ad_stat(z) -> float:
    arr = np.asarray(z, dtype=float)
    finite = arr[np.isfinite(arr)]
    sd = float(finite.std(ddof=1)) if finite.size > 1 else 0.0
    if finite.size < 8 or sd <= 1e-12:
        return float("nan")
    zn = (finite - finite.mean()) / sd
    return float(stats.anderson(zn, "norm").statistic)


def shapiro_p(z) -> float:
    arr = np.asarray(z, dtype=float)
    finite = arr[np.isfinite(arr)]
    if finite.size < 3:
        return float("nan")
    return float(stats.shapiro(finite).pvalue)


def roundtrip_rel_err(original, reconstructed) -> float:
    x = np.asarray(original, dtype=float)
    xr = np.asarray(reconstructed, dtype=float)
    mask = np.isfinite(x) & np.isfinite(xr)
    if not np.any(mask):
        return float("nan")
    return float(np.max(np.abs(xr[mask] - x[mask]) / (1.0 + np.abs(x[mask]))))


# CORREÇÃO 5: nova métrica P/df (não existia no huboak).
def pearson_p_df(z, max_bins: int = 10) -> float:
    """Pearson/df statistic with robust median/MAD standardization.

    Scale-invariant version of the Pearson chi-square goodness-of-fit
    statistic for normality, using ``max_bins`` equiprobable bins on the
    standard normal quantiles. Returns ``nan`` if the sample is too small.
    """
    arr = np.asarray(z, dtype=float)
    finite = arr[np.isfinite(arr)]
    n = finite.size
    if n < 15:
        return float("nan")
    med = float(np.median(finite))
    sc = float(stats.median_abs_deviation(finite, scale="normal"))
    if not np.isfinite(sc) or sc <= 1e-12:
        med = float(np.mean(finite))
        sc = float(np.std(finite, ddof=1))
        if not np.isfinite(sc) or sc <= 1e-12:
            return float("nan")
    zs = (finite - med) / sc
    k = min(max_bins, max(3, int(n // 5)))
    breaks = stats.norm.ppf(np.linspace(0.0, 1.0, k + 1))
    obs, _ = np.histogram(zs, bins=breaks)
    exp_n = n / k
    return float(np.sum((obs - exp_n) ** 2 / exp_n) / (k - 1))
