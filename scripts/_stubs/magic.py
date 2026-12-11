# -*- coding: utf-8 -*-
"""
Minimal stub of the `magic` package (magic-impute), used only so that scFEA can
be imported on Python 3.13 where magic-impute fails to build. scFEA is always run
with --sc_imputation False in this project, so these methods are never called.
"""


class MAGIC:  # noqa: N801 - mirror upstream class name
    def __init__(self, *args, **kwargs):
        raise RuntimeError(
            "magic stub has no implementation; install magic-impute and rerun "
            "with --sc_imputation True if imputation is needed."
        )

    def fit_transform(self, data, *args, **kwargs):
        raise RuntimeError("magic stub has no implementation.")
