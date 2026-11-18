"""Target definitions."""
import pandas as pd

from . import config as C


def age_binary(meta: pd.DataFrame) -> pd.Series:
    """1 = old (60-79), 0 = young (20-39), NaN = middle ages (excluded)."""
    y = pd.Series(pd.NA, index=meta.index, dtype="Int64")
    y[meta["age_bracket"].isin(C.YOUNG)] = 0
    y[meta["age_bracket"].isin(C.OLD)] = 1
    return y.rename("old")


def age_3group(meta: pd.DataFrame) -> pd.Series:
    """'20-39' / '40-59' / '60-79'."""
    return meta["age_bracket"].map(C.AGE_3GROUPS).rename("age_group")


def age_midpoint(meta: pd.DataFrame) -> pd.Series:
    """Bracket midpoint in years (24.5 ... 74.5) for the regression check."""
    return meta["age_mid"].rename("age_mid")
