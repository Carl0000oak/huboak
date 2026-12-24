from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("huboak")
except PackageNotFoundError:
    __version__ = "0.2.0"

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
    "SIMULATED_SCENARIOS",
    "SYNTHETIC_SCENARIOS",
    "ALL_SCENARIOS",
    "generate_scenario",
]
