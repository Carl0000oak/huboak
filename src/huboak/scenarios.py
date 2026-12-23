"""Canonical simulated scenarios and synthetic stress scenarios."""
from __future__ import annotations

import numpy as np
from scipy import stats

SIMULATED_SCENARIOS = [
    "Normal",
    "Lognormal",
    "Gamma(2)",
    "Chi2(1)",
    "t(3)",
    "SkewNormal(5)",
    "N + 5% outliers",
    "Bimodal",
]

SYNTHETIC_SCENARIOS = [
    "ZeroInflatedGamma",
    "HeavyTies",
    "ExtremeScale1e6",
    "ConstantDegenerate",
]

ALL_SCENARIOS = SIMULATED_SCENARIOS + SYNTHETIC_SCENARIOS


def generate_scenario(name: str, n: int, rng: np.random.Generator) -> np.ndarray:
    if name == "Normal":
        return rng.normal(size=n)
    if name == "Lognormal":
        return rng.lognormal(0.0, 1.0, size=n)
    if name == "Gamma(2)":
        return rng.gamma(2.0, 1.0, size=n)
    if name == "Chi2(1)":
        return rng.chisquare(1.0, size=n)
    if name == "t(3)":
        return rng.standard_t(3.0, size=n)
    if name == "SkewNormal(5)":
        return stats.skewnorm.rvs(5.0, size=n, random_state=rng)
    if name == "N + 5% outliers":
        mask = rng.random(n) < 0.05
        return np.where(mask, rng.normal(8.0, 1.0, size=n), rng.normal(0.0, 1.0, size=n))
    if name == "Bimodal":
        mask = rng.random(n) < 0.5
        return np.where(mask, rng.normal(-2.0, 1.0, size=n), rng.normal(2.0, 1.0, size=n))
    if name == "ZeroInflatedGamma":
        zeros = rng.random(n) < 0.35
        vals = rng.gamma(1.5, 2.0, size=n)
        return np.where(zeros, 0.0, vals)
    if name == "HeavyTies":
        pool = np.array([-5.0, -1.0, 0.0, 2.0, 9.0])
        return rng.choice(pool, size=n, p=[0.1, 0.2, 0.45, 0.15, 0.1])
    if name == "ExtremeScale1e6":
        return rng.normal(loc=1e6, scale=1e4, size=n)
    if name == "ConstantDegenerate":
        return np.full(n, 42.0, dtype=float)
    raise ValueError(f"Unknown scenario: {name}")
