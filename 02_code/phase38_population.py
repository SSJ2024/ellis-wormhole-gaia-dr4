"""Phase 38 Objective 2: Physically motivated Galactic Ellis wormhole population models.

Implements weak-field Ellis wormhole microlensing geometry (Abe 2010, ApJ 725, 787, Eq. 7),
Galactocentric coordinate geometry, and exact differential microlensing rate and optical depth
integrals for three physical population families:
  1. `halo_isothermal`   — non-rotating cored isothermal halo (v_c=220 km/s, sigma=155.6 km/s)
  2. `galactic_disk`     — double-exponential thin+thick disk (v_c=220 km/s, sigma=35 km/s)
  3. `uniform_local_v50` — spatially uniform local density n_0, Rayleigh v_rms = 50 km/s
  4. `uniform_local_v220`— spatially uniform local density n_0, Rayleigh v_rms = 220 km/s

All rates are normalized per unit local Solar-neighborhood wormhole number density
n_0 = 1 pc^-3, so multiplying by n_0 (pc^-3) gives events per year per star.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.special import i0e

# Exact physical and astronomical constants (IAU 2012 / CODATA)
PC_KM = 3.0856775814913673e13
KPC_KM = 1.0e3 * PC_KM
AU_KM = 1.495978707e8
DAY_S = 86400.0
JULIAN_YEAR_S = 365.25 * DAY_S
JULIAN_YEAR_DAYS = 365.25
KM_S_TO_PC_YR = JULIAN_YEAR_S / PC_KM  # 1 km/s = 1.022712e-6 pc/yr
MAS_YR_KPC_TO_KM_S = 4.740470463533349  # v_t [km/s] = 4.74047 * mu [mas/yr] * D [kpc]
RAD_TO_MAS = (180.0 / math.pi) * 3600.0 * 1000.0

# Galactic structure constants
R_SUN_KPC = 8.2   # GRAVITY Collaboration (2019)
Z_SUN_KPC = 0.02  # Bennett & Bovy (2019)
V_CIRC_KM_S = 220.0
# Schönrich, Binney & Dehnen (2010) Solar peculiar velocity (U toward GC, V along rotation, W toward NGP)
V_SUN_PEC = np.array([11.1, 12.24, 7.25], dtype=float)
V_SUN_GAL = np.array([11.1, V_CIRC_KM_S + 12.24, 7.25], dtype=float)

# Default 25-point log-spaced throat radius grid [10^3, 10^7] km including exact 10^4, 10^5, 10^6 anchors
THROAT_GRID_KM = tuple(float(x) for x in np.geomspace(1.0e3, 1.0e7, 25))


@dataclass(frozen=True)
class PopulationModel:
    name: str
    label: str
    spatial_kind: str        # 'halo', 'disk', 'uniform'
    kinematic_kind: str      # 'halo_rice', 'disk_rice', 'rayleigh', 'fixed_speed'
    sigma_1d_km_s: float
    v_fixed_km_s: float | None = None
    # Halo parameters
    r_core_kpc: float = 5.0
    # Disk parameters (double exponential thin + thick)
    r_thin_kpc: float = 2.6
    h_thin_kpc: float = 0.30
    r_thick_kpc: float = 2.0
    h_thick_kpc: float = 0.90
    f_thick_local: float = 0.12


POPULATION_MODELS: dict[str, PopulationModel] = {
    'halo_isothermal': PopulationModel(
        name='halo_isothermal',
        label='Halo isothermal (v_c=220 km/s)',
        spatial_kind='halo',
        kinematic_kind='halo_rice',
        sigma_1d_km_s=V_CIRC_KM_S / math.sqrt(2.0),
    ),
    'galactic_disk': PopulationModel(
        name='galactic_disk',
        label='Galactic disk (thin+thick, σ=35 km/s)',
        spatial_kind='disk',
        kinematic_kind='disk_rice',
        sigma_1d_km_s=35.0,
    ),
    'uniform_local_v50': PopulationModel(
        name='uniform_local_v50',
        label='Uniform local (v_rms=50 km/s)',
        spatial_kind='uniform',
        kinematic_kind='rayleigh',
        sigma_1d_km_s=50.0 / math.sqrt(2.0),
    ),
    'uniform_local_v220': PopulationModel(
        name='uniform_local_v220',
        label='Uniform local (v_rms=220 km/s)',
        spatial_kind='uniform',
        kinematic_kind='rayleigh',
        sigma_1d_km_s=220.0 / math.sqrt(2.0),
    ),
}


def ellis_einstein_radius_km(
    throat_radius_km: float | np.ndarray,
    d_l_kpc: float | np.ndarray,
    d_s_kpc: float | np.ndarray,
) -> np.ndarray:
    """Weak-field Ellis Einstein radius R_E [km] from Abe (2010), Eq. 7.

    R_E^3 = (pi / 4) * a^2 * D_L * (1 - D_L / D_S).
    """
    a = np.asarray(throat_radius_km, dtype=float)
    dl = np.asarray(d_l_kpc, dtype=float) * KPC_KM
    ds = np.asarray(d_s_kpc, dtype=float) * KPC_KM
    x = np.clip(dl / ds, 0.0, 1.0)
    return np.cbrt((math.pi / 4.0) * (a * a) * dl * (1.0 - x))


def ellis_lensing_observables(
    throat_radius_km: float | np.ndarray,
    d_l_kpc: float | np.ndarray,
    d_s_kpc: float | np.ndarray,
    v_perp_km_s: float | np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (R_E_km, theta_E_mas, t_E_days, pi_E) for Ellis wormhole geometry."""
    re_km = ellis_einstein_radius_km(throat_radius_km, d_l_kpc, d_s_kpc)
    dl_km = np.asarray(d_l_kpc, dtype=float) * KPC_KM
    theta_e_mas = (re_km / dl_km) * RAD_TO_MAS
    t_e_days = re_km / (np.asarray(v_perp_km_s, dtype=float) * DAY_S)
    pi_rel_mas = 1.0 / np.asarray(d_l_kpc, dtype=float) - 1.0 / np.asarray(d_s_kpc, dtype=float)
    pi_e = pi_rel_mas / np.maximum(theta_e_mas, 1.0e-30)
    return re_km, theta_e_mas, t_e_days, pi_e


def sightline_galactocentric_rz(
    d_kpc: np.ndarray,
    l_deg: float,
    b_deg: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Map heliocentric distance d [kpc] along (l, b) to Galactocentric (x_g, y_g, R, z) [kpc].

    Right-handed Galactocentric Cartesian frame with Sun at (x_g, y_g, z_g) = (R_SUN, 0, Z_SUN),
    +x toward anti-center from GC (so Sun -> GC is -x), +y in direction of l = 90 deg (rotation),
    +z toward North Galactic Pole.
    """
    l_rad = math.radians(float(l_deg))
    b_rad = math.radians(float(b_deg))
    d = np.asarray(d_kpc, dtype=float)
    cos_b = math.cos(b_rad)
    x_g = R_SUN_KPC - d * cos_b * math.cos(l_rad)
    y_g = d * cos_b * math.sin(l_rad)
    z_g = Z_SUN_KPC + d * math.sin(b_rad)
    r_cyl = np.hypot(x_g, y_g)
    return x_g, y_g, r_cyl, z_g


def spatial_density_ratio(
    model: PopulationModel,
    d_l_kpc: np.ndarray,
    l_deg: float,
    b_deg: float,
) -> np.ndarray:
    """Dimensionless spatial number-density profile f(R, z) normalized to f(R_sun, z_sun) = 1."""
    d = np.asarray(d_l_kpc, dtype=float)
    if model.spatial_kind == 'uniform':
        return np.ones_like(d, dtype=float)
    _, _, r_cyl, z_g = sightline_galactocentric_rz(d, l_deg, b_deg)
    if model.spatial_kind == 'halo':
        r_sph2 = r_cyl * r_cyl + z_g * z_g
        r_sun2 = R_SUN_KPC * R_SUN_KPC + Z_SUN_KPC * Z_SUN_KPC
        rc2 = model.r_core_kpc * model.r_core_kpc
        return (r_sun2 + rc2) / (r_sph2 + rc2)
    if model.spatial_kind == 'disk':
        thin = np.exp(-(r_cyl - R_SUN_KPC) / model.r_thin_kpc - (np.abs(z_g) - abs(Z_SUN_KPC)) / model.h_thin_kpc)
        thick = np.exp(-(r_cyl - R_SUN_KPC) / model.r_thick_kpc - (np.abs(z_g) - abs(Z_SUN_KPC)) / model.h_thick_kpc)
        return (1.0 - model.f_thick_local) * thin + model.f_thick_local * thick
    raise ValueError(f'Unknown spatial_kind: {model.spatial_kind}')


def _sky_basis_galactic(l_deg: float, b_deg: float) -> tuple[np.ndarray, np.ndarray]:
    """Unit vectors (e_l, e_b) in the (U, V, W) Galactic velocity frame (U toward GC, V along l=90, W toward NGP)."""
    l_rad = math.radians(float(l_deg))
    b_rad = math.radians(float(b_deg))
    e_l = np.array([-math.sin(l_rad), math.cos(l_rad), 0.0], dtype=float)
    e_b = np.array([-math.sin(b_rad) * math.cos(l_rad), -math.sin(b_rad) * math.sin(l_rad), math.cos(b_rad)], dtype=float)
    return e_l, e_b


def _icrs_pm_to_gal_pm(ra_deg: float, dec_deg: float, pmra_masyr: float, pmdec_masyr: float) -> tuple[float, float]:
    """Rotate ICRS proper motion (pmra*, pmdec) to Galactic (pml*, pmb) in mas/yr."""
    if not (math.isfinite(pmra_masyr) and math.isfinite(pmdec_masyr)):
        return 0.0, 0.0
    # J2000 North Galactic Pole (IAU / Hipparcos)
    ra_ngp = math.radians(192.8594812065348)
    dec_ngp = math.radians(27.12825118085622)
    ra = math.radians(float(ra_deg))
    dec = math.radians(float(dec_deg))
    dra = ra - ra_ngp
    c1 = math.sin(dec_ngp) * math.cos(dec) - math.cos(dec_ngp) * math.sin(dec) * math.cos(dra)
    c2 = math.cos(dec_ngp) * math.sin(dra)
    norm = math.hypot(c1, c2)
    if norm <= 1.0e-12:
        return 0.0, 0.0
    cos_phi = c1 / norm
    sin_phi = c2 / norm
    pml = cos_phi * pmra_masyr + sin_phi * pmdec_masyr
    pmb = -sin_phi * pmra_masyr + cos_phi * pmdec_masyr
    return float(pml), float(pmb)


def mean_transverse_drift_km_s(
    model: PopulationModel,
    d_l_kpc: np.ndarray,
    d_s_kpc: float,
    l_deg: float,
    b_deg: float,
    ra_deg: float | None = None,
    dec_deg: float | None = None,
    pmra_masyr: float = math.nan,
    pmdec_masyr: float = math.nan,
) -> np.ndarray:
    """Magnitude of mean 2D relative transverse velocity drift ||<v_perp>|| [km/s] at each D_L."""
    dl = np.asarray(d_l_kpc, dtype=float)
    if model.kinematic_kind in ('rayleigh', 'fixed_speed'):
        return np.zeros_like(dl, dtype=float)

    e_l, e_b = _sky_basis_galactic(l_deg, b_deg)
    x_frac = dl / float(d_s_kpc)

    # Heliocentric source transverse velocity (v_S - v_sun)_perp from observed Gaia DR4 proper motion
    if ra_deg is not None and dec_deg is not None and math.isfinite(pmra_masyr) and math.isfinite(pmdec_masyr):
        pml, pmb = _icrs_pm_to_gal_pm(ra_deg, dec_deg, pmra_masyr, pmdec_masyr)
        vs_helio_l = MAS_YR_KPC_TO_KM_S * pml * float(d_s_kpc)
        vs_helio_b = MAS_YR_KPC_TO_KM_S * pmb * float(d_s_kpc)
        # Cap extreme outlier proper motions only if unphysically large (> 600 km/s)
        spd = math.hypot(vs_helio_l, vs_helio_b)
        if spd > 600.0:
            vs_helio_l *= 600.0 / spd
            vs_helio_b *= 600.0 / spd
    else:
        vs_helio_l = 0.0
        vs_helio_b = 0.0

    # Mean lens velocity in (U, V, W) Galactic frame
    if model.kinematic_kind == 'halo_rice':
        # Non-rotating halo: <v_L> = 0 -> <v_L - v_sun> = -V_SUN_GAL
        vl_helio_l = np.full_like(dl, -float(np.dot(V_SUN_GAL, e_l)), dtype=float)
        vl_helio_b = np.full_like(dl, -float(np.dot(V_SUN_GAL, e_b)), dtype=float)
    elif model.kinematic_kind == 'disk_rice':
        # Flat circular rotation v_c = 220 km/s in the Galactocentric azimuthal direction
        x_g, y_g, r_cyl, _ = sightline_galactocentric_rz(dl, l_deg, b_deg)
        r_safe = np.maximum(r_cyl, 1.0e-6)
        # Tangent to clockwise rotation in (x_g, y_g) with Sun at (+R_sun, 0) moving in +y:
        # e_phi = (-y_g/R, x_g/R, 0) in (x_g, y_g, z_g). Since U = -x_g_dot and V = +y_g_dot:
        u_rot = V_CIRC_KM_S * (y_g / r_safe)
        v_rot = V_CIRC_KM_S * (x_g / r_safe)
        w_rot = np.zeros_like(dl)
        dv_u = u_rot - V_SUN_GAL[0]
        dv_v = v_rot - V_SUN_GAL[1]
        dv_w = w_rot - V_SUN_GAL[2]
        vl_helio_l = dv_u * e_l[0] + dv_v * e_l[1] + dv_w * e_l[2]
        vl_helio_b = dv_u * e_b[0] + dv_v * e_b[1] + dv_w * e_b[2]
    else:
        raise ValueError(f'Unknown kinematic_kind: {model.kinematic_kind}')

    drift_l = vl_helio_l - x_frac * vs_helio_l
    drift_b = vl_helio_b - x_frac * vs_helio_b
    return np.hypot(drift_l, drift_b)


def rice_pdf(v: np.ndarray, drift: np.ndarray, sigma: float) -> np.ndarray:
    """Numerically stable 2D Rice speed PDF p(v | drift, sigma) using scaled Bessel i0e."""
    v = np.asarray(v, dtype=float)
    nu = np.asarray(drift, dtype=float)
    s2 = float(sigma) * float(sigma)
    arg = (v * nu) / s2
    exponent = -((v - nu) ** 2) / (2.0 * s2)
    return (v / s2) * np.exp(exponent) * i0e(arg)


def optical_depth_per_unit_n0(
    model: PopulationModel,
    throat_radius_km: float,
    l_deg: float,
    b_deg: float,
    d_s_kpc: float,
    n_x: int = 80,
) -> float:
    """Instantaneous lensing optical depth tau (u <= 1) per unit local density n_0 = 1 pc^-3.

    Units: pc^3 (multiply by n_0 [pc^-3] to get dimensionless optical depth tau).
    """
    # Gauss-Legendre quadrature on x = D_L / D_S in (0, 1)
    nodes, weights = np.polynomial.legendre.leggauss(n_x)
    x = 0.5 * (nodes + 1.0)
    wx = 0.5 * weights
    dl_kpc = x * float(d_s_kpc)
    f_sp = spatial_density_ratio(model, dl_kpc, l_deg, b_deg)
    re_pc = ellis_einstein_radius_km(throat_radius_km, dl_kpc, d_s_kpc) / PC_KM
    ds_pc = float(d_s_kpc) * 1000.0
    integrand = f_sp * math.pi * (re_pc ** 2) * ds_pc
    return float(np.sum(wx * integrand))


def event_rate_and_mean_te_per_unit_n0(
    model: PopulationModel,
    throat_radius_km: float,
    l_deg: float,
    b_deg: float,
    d_s_kpc: float,
    ra_deg: float | None = None,
    dec_deg: float | None = None,
    pmra_masyr: float = math.nan,
    pmdec_masyr: float = math.nan,
    u_max: float = 1.0,
    n_x: int = 64,
    n_v: int = 64,
) -> dict[str, float]:
    """Compute raw (efficiency=1) event rate Gamma [pc^3/yr] and rate-weighted <t_E> [days].

    Multiply `rate_per_n0_pc3_yr` by n_0 [pc^-3] to get events/yr/star with |u_0| <= u_max.
    Satisfies exact Paczynski identity for u_max=1:
        rate_per_n0 * (pi/2) * (mean_tE_days / 365.25) == tau_per_n0.
    """
    nodes, weights = np.polynomial.legendre.leggauss(n_x)
    x = 0.5 * (nodes + 1.0)
    wx = 0.5 * weights
    dl_kpc = x * float(d_s_kpc)
    ds_pc = float(d_s_kpc) * 1000.0

    f_sp = spatial_density_ratio(model, dl_kpc, l_deg, b_deg)
    re_km = ellis_einstein_radius_km(throat_radius_km, dl_kpc, d_s_kpc)
    re_pc = re_km / PC_KM
    drift = mean_transverse_drift_km_s(
        model, dl_kpc, d_s_kpc, l_deg, b_deg, ra_deg, dec_deg, pmra_masyr, pmdec_masyr,
    )

    if model.kinematic_kind == 'fixed_speed' and model.v_fixed_km_s is not None:
        v_km_s = np.full_like(dl_kpc, float(model.v_fixed_km_s))
        dgamma_dx = 2.0 * float(u_max) * f_sp * re_pc * (v_km_s * KM_S_TO_PC_YR) * ds_pc
        te_days = re_km / (v_km_s * DAY_S)
        rate = float(np.sum(wx * dgamma_dx))
        mean_te = float(np.sum(wx * dgamma_dx * te_days)) / max(rate, 1.0e-300)
        mean_v = float(model.v_fixed_km_s)
    else:
        sig = float(model.sigma_1d_km_s)
        v_hi = float(np.max(drift)) + 7.5 * sig
        v_grid = np.linspace(0.5, v_hi, n_v)
        dv = float(v_grid[1] - v_grid[0])
        # Broadcast (n_x, n_v)
        pdf = rice_pdf(v_grid[None, :], drift[:, None], sig)
        # Normalize each row numerically so tail truncation does not bias the identity
        row_norm = np.sum(pdf, axis=1, keepdims=True) * dv
        pdf = pdf / np.maximum(row_norm, 1.0e-300)

        dgamma_dxdv = (
            2.0 * float(u_max) * f_sp[:, None] * re_pc[:, None]
            * (v_grid[None, :] * KM_S_TO_PC_YR) * pdf * ds_pc
        )
        te_days = re_km[:, None] / (v_grid[None, :] * DAY_S)
        w2 = wx[:, None] * dv
        rate = float(np.sum(w2 * dgamma_dxdv))
        mean_te = float(np.sum(w2 * dgamma_dxdv * te_days)) / max(rate, 1.0e-300)
        mean_v = float(np.sum(w2 * dgamma_dxdv * v_grid[None, :])) / max(rate, 1.0e-300)

    tau = optical_depth_per_unit_n0(model, throat_radius_km, l_deg, b_deg, d_s_kpc, n_x=n_x)
    return {
        'tau_per_n0_pc3': tau,
        'rate_per_n0_pc3_yr': rate,
        'mean_tE_days': mean_te,
        'mean_v_perp_km_s': mean_v,
    }
