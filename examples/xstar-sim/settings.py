"""Edit these values in the copied campaign directory."""

from pathlib import Path

from iongrid.sampling import cartesian, lhs
from iongrid.sed import native, table, agn_sed

import numpy as np
import astropy.units as u
import scipy, astropy

VERSIONS = ("1.18.1", "2.5.4", "8.0.2")   # scipy, numpy, astropy
assert (scipy.__version__, np.__version__, astropy.__version__) == VERSIONS, \
    f"Need scipy/numpy/astropy {VERSIONS}, got {(scipy.__version__, np.__version__, astropy.__version__)}"

ROOT = Path(__file__).resolve().parent
ENGINE = "xstar"
EXECUTABLE = "/data-fast/dragon/software/heasoft-6.37/x86_64-pc-linux-gnu-libc2.39/bin/xstar"
TEMPLATE = ROOT / "xstar.par"

# Fixed SED parameters (alpha_ox and gamma_x are varied below):
ENERGY = np.logspace(-4, 3, 1000)                                          # keV (0.1 eV to 1 MeV)
T_IR = (0.01 * u.Ry).to(u.K, equivalencies=u.temperature_energy()).value   # 0.01 Ry ~ 0.136 eV ~ 1578.88 K
T_BB = (1 * u.Ry).to(u.K, equivalencies=u.temperature_energy()).value      # 1 Ry ~ 13.6 eV ~ 1.58 × 10⁵ K
LOWCUT_X = 0.05                                                            # 0.05 keV = 50 eV
HIGHCUT_X = 100.0                                                          # 100 keV
SED = agn_sed(energy=ENERGY, t_bb=T_BB, t_ir=T_IR, alpha_uv=-0.5, lowcut_x=LOWCUT_X, highcut_x=HIGHCUT_X)

# Sampling:
SAMPLING = "sobol"       # "sobol", "lhs", or "cartesian"
SOBOL_EXPONENT = 14      # main Sobol population has 2**SOBOL_EXPONENT points

if SAMPLING == "cartesian":
    PARAMS = cartesian(
        alpha_ox=[-2.4, -1.75, -1.1],
        gamma_x=[1.4, 2.6],
        alphaabund=[1/3, 1.0, 3.0],
        feabund=[1/3, 1.0, 3.0],
        nifeabund=[0.5, 1.25, 2.0],
        lognh=[19.0, 22.5, 25.0],
        logxi=[0.0, 4.0, 8.0],
        vturb=[50.0, 5000.0, 10000.0],
    )

elif SAMPLING in ("lhs", "sobol"):
    # Full parameter space. Every population is sampled inside these bounds:
    BOUNDS = {
        # SED:
        "alpha_ox":   (-2.4, -1.1),
        "gamma_x":    (1.4, 2.6),
        # Slab (not abundances):
        "lognh":      (19.0, 25.0),
        "logxi":      (0.0, 8.0),
        "vturb":      (50.0, 10000.0),
    }
    LOG_SAMPLED = ("vturb",)

    # Each population is its own LHS (or Sobol) with its own seed.
    # "bounds" only lists the parameters whose range is narrowed for that population.
    # With "sobol", every "samples" must be a power of two.
    POPULATIONS = [
        # Anchors: each parameter at its min and max at least once.
        dict(samples=2 * len(BOUNDS), seed=1, anchors=True, method="lhs"),
        # Main population:
        dict(samples=2**SOBOL_EXPONENT, seed=12345),                                   # whole space
        ]

    PARAMS = []
    for pop in POPULATIONS:
        PARAMS += lhs(
            bounds={**BOUNDS, **pop.get("bounds", {})},
            samples=pop["samples"],
            seed=pop["seed"],
            anchors=pop.get("anchors", False),
            logarithmic=LOG_SAMPLED,
            method=pop.get("method", SAMPLING),
        )
else:
    raise ValueError("SAMPLING must be 'lhs', 'sobol' or 'cartesian'")

# Cleaning spectra:
CLEAN = "both"  # "raw", "clean", or "both".
EPS_T = 1e-5
EPS_E = 1e-5
