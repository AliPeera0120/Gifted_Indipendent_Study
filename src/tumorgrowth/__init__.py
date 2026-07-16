"""
tumorgrowth
===========

A compact, well-documented toolkit for modelling solid-tumor volume dynamics
with classical growth laws (exponential, logistic, Gompertz, von Bertalanffy,
power law), fitting them to data, layering on chemotherapy / radiotherapy, and
performing local and global parameter-sensitivity analysis.

Developed for a year-long Gifted Independent Study on modelling tumor growth
with the Gompertz model.

Author: Alijawad Peera, 2025-2026.
"""
from . import models, treatment, data, fitting, sensitivity, plotting

__all__ = ["models", "treatment", "data", "fitting", "sensitivity", "plotting"]
__version__ = "1.0.0"
