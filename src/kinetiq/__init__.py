"""kinetiq: reproducible enzyme kinetics and dose-response analysis.

Quick start
-----------
>>> import kinetiq
>>> data = kinetiq.read_data("examples/data/michaelis_menten.csv")   # doctest: +SKIP
>>> result = kinetiq.fit(data, "michaelis_menten", bootstrap=1000, seed=1)  # doctest: +SKIP
>>> print(result.summary())  # doctest: +SKIP
"""

__version__ = "0.2.0"

from .fitting import FitResult, compare_models, fit  # noqa: E402
from .io import read_data  # noqa: E402
from .models import MODELS, get_model  # noqa: E402

__all__ = ["__version__", "fit", "compare_models", "FitResult", "read_data", "MODELS", "get_model",
           "plot_fit", "write_report"]


def __getattr__(name):
    # Plotting and reports pull in matplotlib; import them only when first used.
    if name == "plot_fit":
        from .plotting import plot_fit
        return plot_fit
    if name == "write_report":
        from .report import write_report
        return write_report
    raise AttributeError(f"module 'kinetiq' has no attribute {name!r}")
