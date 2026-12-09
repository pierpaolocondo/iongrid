"""Explicit native and tabulated incident spectra."""

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import astropy.units as u
import astropy.constants as const


@dataclass(frozen=True)
class _Table:
    source: object
    axes: tuple[str, ...]

    def resolve(self, params):
        key = tuple(params[name] for name in self.axes)
        if callable(self.source):
            return self.source(*key)
        if isinstance(self.source, Mapping):
            lookup = key[0] if len(key) == 1 else key
            try:
                return self.source[lookup]
            except KeyError as error:
                raise ValueError(f"No tabulated SED for {dict(zip(self.axes, key))}") from error
        return self.source


def native():
    """Use the engine's native SED parameters."""
    return None


def table(source, *, axes=()):
    """Select a native file or an (energy_keV, relative photons/keV) spectrum."""
    axes = tuple(axes)
    if len(set(axes)) != len(axes):
        raise ValueError("SED axes must be unique")
    if isinstance(source, Mapping) and not axes:
        raise ValueError("A SED mapping requires axes")
    if axes and not (callable(source) or isinstance(source, Mapping)):
        raise ValueError("SED axes require a mapping or callable")
    return _Table(source, axes)


def spectrum(source):
    """Validate the common array convention before engine-specific conversion."""
    arrays = np.asarray(source, dtype=float)
    if arrays.ndim != 2 or arrays.shape[0] != 2:
        raise ValueError("A tabulated SED requires two one-dimensional arrays")
    energy, photons = arrays
    if (len(energy) < 2 or not np.all(np.isfinite([energy, photons]))
            or np.any(energy <= 0) or np.any(np.diff(energy) <= 0)
            or np.any(photons < 0) or not np.any(photons > 0)):
        raise ValueError("Expected increasing positive keV and finite nonnegative photon density")
    return energy, photons


def agn_sed(energy, t_bb, t_ir, alpha_uv=-0.5, lowcut_x=0.05, highcut_x=200.0):
    """Big blue bump + X-ray power law. Free axes: log_t_bb, alpha_ox, gamma_x."""
    # Constants:
    K_BOLTZ = const.k_B.to(u.keV / u.K).value                            # Boltzmann constant (keV / K)
    E_2500A = (2500 * u.AA).to(u.keV, equivalencies=u.spectral()).value  # Energy (keV) of 2500 Å, ~0.00496 keV
    E_2KEV = 2.0                                                         # Energy (keV) of the X-ray anchor
    kt_ir = K_BOLTZ * t_ir                 # IR cutoff                            
    kt_bb = K_BOLTZ * t_bb                 # BB high-energy cut-off
    def bbb(x):
        return x**alpha_uv * np.exp(-x / kt_bb) * np.exp(-kt_ir / x)
    def pl(x, gamma_x):                    # power-law shape, = 1 at 2 keV
        return ((x / E_2KEV) ** (1.0 - gamma_x) * np.exp(-(x - E_2KEV) / highcut_x) * np.exp(-lowcut_x / x + lowcut_x / E_2KEV))
    def sed(alpha_ox, gamma_x):
        e = energy
        r = (E_2KEV / E_2500A) ** alpha_ox
        num = r * bbb(E_2500A) - bbb(E_2KEV)
        den = pl(E_2KEV, gamma_x) - r * pl(E_2500A, gamma_x)
        if den <= 0 or num <= 0:
            raise ValueError(f"alpha_ox={alpha_ox}, gamma_x={gamma_x} unreachable with lowcut_x={lowcut_x}")          # alpha_ox unreachable for this lowcut
        a_x = num / den
        return np.array([e, (bbb(e) + a_x * pl(e, gamma_x)) / e])
    return table(sed, axes=("alpha_ox", "gamma_x"))


def broken_sed(energy, e_break=(0.010, 0.300), e_range=(1e-3, 40.0)):
    """Double broken power law in photon indices, N(E) ~ E^-Gamma (energies in keV).

    Gamma_optuv below e_break[0], Gamma_uvx between the breaks, and Gamma_x above e_break[1]. 
    The spectrum is continuous at both breaks and exactly zero outside e_range. Free axes: gamma_optuv, gamma_uvx, gamma_x.
    """
    e1, e2 = e_break
    e_min, e_max = e_range
    if not 0 < e_min < e1 < e2 < e_max:
        raise ValueError("Need 0 < e_range[0] < e_break[0] < e_break[1] < e_range[1]")
    def sed(gamma_optuv, gamma_uvx, gamma_x):
        e = energy
        # Relative photons/keV, normalized to 1 at the first break (10 eV).
        n = np.where(e < e1, (e / e1) ** -gamma_optuv,
            np.where(e < e2, (e / e1) ** -gamma_uvx,
            (e2 / e1) ** -gamma_uvx * (e / e2) ** -gamma_x))
        n = np.where((e >= e_min) & (e <= e_max), n, 0.0)
        return np.array([e, n])
    return table(sed, axes=("gamma_optuv", "gamma_uvx", "gamma_x"))


def native_file(source):
    return isinstance(source, (str, Path))
