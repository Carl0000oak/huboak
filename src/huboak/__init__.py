"""huboak — Anchored, order-preserving, knot-based normalizations."""
from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("huboak")
except PackageNotFoundError:
    # CORREÇÃO 6: levanta exceção em vez de mascarar com "0.2.0".
    raise PackageNotFoundError(
        "huboak não está instalado. Instale com: pip install huboak==0.2.2"
    )

from .transforms import (
    OAKQ,
    OAKS,
    fit_yj,
    fit_bc,
    fit_orq,
    fit_shash,
)
from .metrics import (
    robust_std,
    central_err,
    ad_stat,
    shapiro_p,
    roundtrip_rel_err,
    pearson_p_df,  # CORREÇÃO 5: nova métrica
)
from .scenarios import (
    SIMULATED_SCENARIOS,
    SYNTHETIC_SCENARIOS,
    ALL_SCENARIOS,
    generate_scenario,
)

__all__ = [
    "__version__",
    "OAKQ",
    "OAKS",
    "fit_yj",
    "fit_bc",
    "fit_orq",
    "fit_shash",
    "robust_std",
    "central_err",
    "ad_stat",
    "shapiro_p",
    "roundtrip_rel_err",
    "pearson_p_df",
    "SIMULATED_SCENARIOS",
    "SYNTHETIC_SCENARIOS",
    "ALL_SCENARIOS",
    "generate_scenario",
]
