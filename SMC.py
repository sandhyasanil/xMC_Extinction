"""SMC average extinction curve (Gordon et al. 2024 steep sample) in CCM form."""
from __future__ import annotations

from _common import BaseMCExtinction


class SMCExtinction(BaseMCExtinction):
    """A(x)/A(V) for SMC-type dust with R(V) as the single shape parameter.

    Parameters
    ----------
    x : array_like or astropy Quantity
        Wavenumber in micron^-1, or a Quantity with length/wavenumber units.
    rv : float, optional
        Default 3.02, the R(V) at which this curve reproduces the Gordon et al.
        (2024) SMC Average curve.  (Note 3.02 is also the R(V) quoted by Gordon
        et al. 2024 for that average; 2.74 is the older G03 "SMCBar" value and
        should not be used as the default here.)
    """

    NAME = "SMC"
    A_PARS = (0.78789, -0.036257, -0.011264, -0.089128, 0.0)
    B_PARS = (-4.3313, 2.3726, 0.065313, 0.48075, 0.0)
    GAMMA = 0.13793
    RV_DEFAULT = 3.02
    X_RANGE = (0.3, 8.7)
    RV_RANGE = (2.0, 5.6)
