"""Fit the compressed microwave sky with the vacuum term of the screen fixed at sizes 201, 202 and 203.

Run from the repository root with CAMB 1.6.6, NumPy and SciPy. The first run downloads the data of
other laboratories into the cache directory and checks the SHA-256 of every file:

    python code/cosmology/level202_screen/sky_fitted_screen.py --cache /tmp/level202-sky-inputs

The receipt is written to runtime/sky_fitted_screen.json beside this file.

What is supplied. The screen of size L sets the vacuum term of a flat expansion history through
the premise that its area, 20*4**L calibrated cells of area P*l_P**2, is the horizon a late observer
reads (discrete_spherical_refinement.py). CAMB computes the background, the decoupling redshift, the
distances and the spectra, with a 2.7255 K radiation temperature, one massive neutrino of 0.06 eV,
N_eff = 3.046 and helium from CAMB's nucleosynthesis table. The spectra also use the fixed
primordial amplitude, tilt, optical depth and Planck calibration of SPECTRUM.

What is fitted. The fit varies the physical densities omega_m and omega_b to match the three
correlated distance priors of Chen, Huang and Wang (arXiv:1808.05724), and flat closure fixes h.
Sizes 201 and 203 change the vacuum term of the same flat model by factors of 4 and 1/4. No settled
screen of size 201 or 203 enters, and no galaxy distance or band power enters a fit.

Two readouts. The priors are read in the convention in which Chen, Huang and Wang made them
(prior_readings), with CAMB's z_* and their own radiation term and sound-horizon integral. At Planck's
means this readout returns the published R and l_A. CAMB's own distance and sound horizon r_*
(camb_readings) give l_A about 0.32 higher at the same parameters. The block camb_readout_check of the
receipt repeats every fit, band score, ladder and galaxy forecast with that readout as a check.
"""

import argparse
from hashlib import sha256
import io
import json
from math import asinh, log, pi, sqrt
from pathlib import Path
import platform
import sys
import tarfile
from urllib.request import urlopen
import zipfile

import numpy as np
import scipy
from scipy.integrate import quad
from scipy.linalg import solve_triangular
from scipy.optimize import brentq, least_squares
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from discrete_spherical_refinement import report as screen_report  # noqa: E402

OUTPUT = HERE / "runtime" / "sky_fitted_screen.json"
CAMB_VERSION = "1.6.6"
LEVELS = (201, 202, 203)

# Table I of Chen, Huang and Wang (arXiv:1808.05724) for flat LCDM and Planck 2018 TT,TE,EE+lowE, in
# the order shift parameter R, acoustic scale l_A and omega_b. The table prints l_A = 301.471 +0.089
# -0.090, and the larger side serves as the symmetric error. The covariance is sigma_i rho_ij sigma_j.
PRIOR = dict(
    source="https://arxiv.org/abs/1808.05724",
    table="Table I, LCDM, Planck 2018 TT,TE,EE+lowE",
    quantities=["R", "l_A", "omega_b"],
    mean=[1.7502, 301.471, 0.02236],
    marginal_sigma=[0.0046, 0.090, 0.00015],
    correlation=[[1.0, 0.46, -0.66], [0.46, 1.0, -0.33], [-0.66, -0.33, 1.0]],
)
MEAN = np.array(PRIOR["mean"])
COVARIANCE = np.array(PRIOR["correlation"]) * np.outer(PRIOR["marginal_sigma"], PRIOR["marginal_sigma"])
LOWER = np.linalg.cholesky(COVARIANCE)

TEMPERATURE_K = 2.7255
NEUTRINO_MASS_EV = 0.06
N_EFF = 3.046
# Held fixed for the spectra and never fitted. Amplitude, tilt and optical depth agree with Planck's
# 2018 best fit (arXiv:1807.06209, Table 1, TT,TE,EE+lowE+lensing) at its printed precision.
SPECTRUM = dict(
    scalar_amplitude=2.100549e-9,
    scalar_tilt=0.9660499,
    optical_depth=0.05430842,
    planck_calibration=1.000442,
    lmax=2600,
    lens_potential_accuracy=1,
    halofit_version="mead2016",
    accuracy_boost=1.0,
)

ORIGINAL_BOUNDS = ([0.09, 0.015], [0.20, 0.030])
WIDER_BOUNDS = ([0.05, 0.010], [0.34, 0.036])
STARTS = ([0.11, 0.020], [0.185, 0.026])
FIT_OPTIONS = dict(diff_step=5e-5, ftol=1e-10, xtol=1e-10, gtol=1e-8)
# The control with the horizon free fits (h, omega_m, omega_b) to the same three numbers.
FREE_BOUNDS = ([0.55, 0.09, 0.015], [0.85, 0.20, 0.030])
FREE_STARTS = ([0.65, 0.13, 0.021], [0.70, 0.16, 0.024])
FREE_OPTIONS = dict(diff_step=1e-4, ftol=1e-10, xtol=1e-10, gtol=1e-8)
# Central-difference steps for the sky and galaxy Jacobians, in the fitted parameters.
FIXED_STEPS = np.array([5e-5, 1e-5])
FREE_STEPS = np.array([1.5e-4, 5e-5, 1e-5])
# Means of the Planck 2018 TT,TE,EE+lowE chains from which Chen, Huang and Wang made the priors. They serve
# only to check which readout of the priors returns the published R and l_A.
PLANCK_MEANS = dict(source="https://arxiv.org/abs/1807.06209", table="Table 2, TT,TE,EE+lowE",
                    H0=67.27, omega_b=0.02236, omega_c=0.1202)
# Planck 2018 with lensing, the values the fits are compared with (central value and error). Its matter share is
# the copied comparison value.
PLANCK = dict(source="https://arxiv.org/abs/1807.06209", table="Table 2, TT,TE,EE+lowE+lensing",
              H0_km_s_Mpc=[67.36, 0.54], matter_share=[0.3153, 0.0073], age_Gyr=[13.797, 0.023],
              thetastar_100=[1.04110, 0.00031])
COPIED_SHARE = PLANCK["matter_share"][0]
# The distance ladder of Cepheids and supernovae.
LADDER = dict(source="https://arxiv.org/abs/2112.04510", H0_km_s_Mpc=[73.04, 1.04])

C_KM_S = 299792.458
MPC_M = 3.0856775814913673e22
GYR_S = 365.25 * 86400 * 1e9
GLY_MPC = 299792458 * GYR_S / MPC_M  # one billion Julian light years in megaparsecs

DESI_COMMIT = "bb0c1c9009dc76d1391300e169e8df38fd1096db"
DESI_URL = f"https://raw.githubusercontent.com/CobayaSampler/bao_data/{DESI_COMMIT}/desi_bao_dr2/"
DESI_MEAN = "desi_gaussian_bao_ALL_GCcomb_mean.txt"
DESI_COV = "desi_gaussian_bao_ALL_GCcomb_cov.txt"
DESI_FILES = {
    DESI_MEAN: "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    DESI_COV: "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
}
PLANCK_ARCHIVE = (
    "https://pla.esac.esa.int/pla/aio/product-action?COSMOLOGY.FILE_ID=COM_Likelihood_Data-baseline_R3.00.tar.gz"
)
PLANCK_DIRECTORY = "baseline/plc_3.0/hi_l/plik_lite/plik_lite_v22_TTTEEE.clik/clik/"
PLANCK_FILES = {
    "lkl_0/_external/blmin.dat": "325b351cbf8f694556bb13e98f285344e8d66811bb8eef18bcdcf1626518719d",
    "lkl_0/_external/blmax.dat": "c28ade0fa5270c7e87ba07bdcb68aef8783b132b352bfaa36c04d17694ab4014",
    "lkl_0/_external/bweight.dat": "8afcbd8bad769e2de96bacd80177e6543f96b2b406e6c2da1fd0d26718c9e415",
    "lkl_0/_external/cl_cmb_plik_v22.dat": "dac0d9d493213e77c940a10a968cf0da3c5730bae60e1356c4cd8bcff96377ff",
    "lkl_0/_external/c_matrix_plik_v22.dat": "ad90378c50bd67841764179c90ae6711fa4317c649966ab2b0712143b31e0a32",
    "check_param": "6f1a480375631e0643b9717e458b1fa3055a65589348d8cb88d2f39fd8af4400",
    "_mdb": "1809ef0dd82f6c47cf97bad20822fef1453b65d1b0ba8154e0677c8403d11a8a",
}
# Byte-identical copies of the five data files (not the self-test) in the Cobaya data release.
PLANCK_MIRROR = "https://github.com/CobayaSampler/planck_native_data/releases/download/v1/plik_lite_2018_AL.zip"
PLANCK_MIRROR_SHA256 = "06304103221bc692e280fb4ac92b9834fd3f6e2e27a7926fed71aadfabc08fe7"
BANDS = (("TT", 215), ("TE", 199), ("EE", 199))


def load_camb():
    import camb

    if camb.__version__ != CAMB_VERSION:
        raise SystemExit(f"The receipt needs CAMB {CAMB_VERSION}, found {camb.__version__}")
    return camb


def digest(data):
    return sha256(data).hexdigest()


def download(url, timeout=180):
    with urlopen(url, timeout=timeout) as response:
        return response.read()


def stored(path, expected):
    return path.is_file() and digest(path.read_bytes()) == expected


def desi_release(cache):
    """Thirteen DESI DR2 distances in units of the drag ruler and their covariance."""
    folder = cache / "desi_bao_dr2"
    folder.mkdir(parents=True, exist_ok=True)
    for name, expected in DESI_FILES.items():
        if not stored(folder / name, expected):
            data = download(DESI_URL + name)
            if digest(data) != expected:
                raise ValueError(f"{name} differs from the pinned commit")
            (folder / name).write_bytes(data)
    table = np.loadtxt(folder / DESI_MEAN, dtype=str, skiprows=1)
    covariance = np.loadtxt(folder / DESI_COV)
    if table.shape != (13, 3) or covariance.shape != (13, 13) or not np.array_equal(covariance, covariance.T):
        raise ValueError("Unexpected DESI DR2 layout")
    return table[:, 0].astype(float), table[:, 2], table[:, 1].astype(float), covariance


def planck_files(cache, mirror):
    """Plik-lite v22 files from the Planck Legacy Archive, or their copies in the Cobaya release."""
    folder = cache / "planck_plik_lite_v22"
    folder.mkdir(parents=True, exist_ok=True)
    wanted = PLANCK_FILES if not mirror else {k: v for k, v in PLANCK_FILES.items() if k.endswith(".dat")}
    path = {name: folder / name.rsplit("/", 1)[-1] for name in wanted}
    missing = {name for name in wanted if not stored(path[name], wanted[name])}
    if missing and mirror:
        raw = download(PLANCK_MIRROR)
        if digest(raw) != PLANCK_MIRROR_SHA256:
            raise ValueError("The Cobaya copy of Plik-lite differs from the pinned release")
        with zipfile.ZipFile(io.BytesIO(raw)) as archive:
            for name in missing:
                path[name].write_bytes(archive.read(path[name].name))
    elif missing:
        # The members sit near the start of the archive, so the stream stops after about 10 MB.
        with urlopen(PLANCK_ARCHIVE, timeout=180) as stream, tarfile.open(fileobj=stream, mode="r|gz") as archive:
            for entry in archive:
                name = entry.name.removeprefix(PLANCK_DIRECTORY)
                if entry.name.startswith(PLANCK_DIRECTORY) and name in missing:
                    path[name].write_bytes(archive.extractfile(entry).read())
                    missing.discard(name)
                    if not missing:
                        break
    for name, expected in wanted.items():
        if not stored(path[name], expected):
            raise ValueError(f"{name} differs from the Planck Legacy Archive release")
    return folder, dict(wanted)


class PlanckBands:
    """The 613 Plik-lite bands (215 TT, 199 TE, 199 EE) with their full covariance (arXiv:1907.12875)."""

    def __init__(self, folder):
        self.observation = np.loadtxt(folder / "cl_cmb_plik_v22.dat")
        starts = np.loadtxt(folder / "blmin.dat").astype(int)
        ends = np.loadtxt(folder / "blmax.dat").astype(int)
        weights = np.loadtxt(folder / "bweight.dat")
        # The files repeat one binning for TT, TE and EE, offset by 2479 multipoles per block.
        for block in (1, 2):
            same = slice(215 * block, 215 * (block + 1))
            if not (
                np.array_equal(starts[same] - 2479 * block, starts[:215])
                and np.array_equal(ends[same] - 2479 * block, ends[:215])
                and np.array_equal(weights[2479 * block : 2479 * (block + 1)], weights[:2479])
            ):
                raise ValueError("The three spectra use different bins")
        self.starts, self.weights = starts[:215], weights[:2479]
        if self.starts[0] != 0 or ends[214] != 2478 or not np.array_equal(ends[:214] + 1, self.starts[1:]):
            raise ValueError("Bins do not tile multipoles 30 to 2508")
        raw = (folder / "c_matrix_plik_v22.dat").read_bytes()
        size = 613 * 613 * 8
        if int.from_bytes(raw[:4], "little") != size or int.from_bytes(raw[-4:], "little") != size:
            raise ValueError("Unexpected covariance record")
        lower = np.frombuffer(raw, "<f8", offset=4, count=613 * 613).reshape(613, 613)
        if np.any(np.triu(lower, 1) != 0):
            raise ValueError("Expected one stored triangle")
        self.covariance = lower + np.tril(lower, -1).T
        self.cholesky = np.linalg.cholesky(self.covariance)
        self.sigma = np.sqrt(np.diag(self.covariance))
        self.folder = folder

    def binned(self, cl, calibration):
        """Band powers of C_l (l = 0 to 2508) in the Plik-lite windows, divided by the calibration squared."""
        return np.concatenate(
            [np.add.reduceat(c[30:2509] * self.weights, self.starts)[:n] for c, (_, n) in zip(cl, BANDS, strict=True)]
        ) / calibration**2

    def score(self, predicted):
        residual = predicted - self.observation[:, 1]
        whitened = solve_triangular(self.cholesky, residual, lower=True)
        pulls = residual / self.sigma
        parts = np.split(whitened, [215, 414])
        return dict(
            chi_squared=float(whitened @ whitened),
            successive_contributions=dict(
                TT=float(parts[0] @ parts[0]),
                TE_given_TT=float(parts[1] @ parts[1]),
                EE_given_TT_TE=float(parts[2] @ parts[2]),
            ),
            bands=613,
            within_one_marginal_sigma=int(np.sum(np.abs(pulls) <= 1)),
            within_two_marginal_sigma=int(np.sum(np.abs(pulls) <= 2)),
            largest_pull=float(np.max(np.abs(pulls))),
        )

    def official_check(self):
        """Replay the likelihood self-test that the Planck release ships beside the data."""
        rows = (self.folder / "_mdb").read_text().splitlines()
        expected = float(next(row.split()[-1] for row in rows if row.startswith("check_value ")))
        header = (self.folder / "check_param").read_bytes()
        if not header.startswith(b"SIMPLE") or b"-64 " not in header[80:160] or b"7528" not in header[240:320]:
            raise ValueError("Unexpected check file")
        end = next(i for i in range(0, len(header), 80) if header[i : i + 8] == b"END     ")
        offset = 2880 * ((end + 80 + 2879) // 2880)
        values = np.frombuffer(header, ">f8", count=7528, offset=offset).astype(float)
        cl = values[:-1].reshape(3, 2509)[[0, 2, 1]]  # stored as TT, EE, TE
        whitened = solve_triangular(self.cholesky, self.observation[:, 1] - self.binned(cl, values[-1]), lower=True)
        computed = -0.5 * float(whitened @ whitened)
        if abs(computed - expected) > 1e-5:
            raise ValueError(f"Plik-lite self-test failed: {computed} against {expected}")
        return dict(release_log_likelihood=expected, replayed_log_likelihood=computed)


def background(h, matter, baryons):
    """CAMB background and recombination of the supplied flat model; matter includes the neutrino."""
    camb = load_camb()
    params = camb.CAMBparams()
    params.set_cosmology(
        H0=100 * h,
        ombh2=baryons,
        omch2=matter - baryons,
        TCMB=TEMPERATURE_K,
        mnu=NEUTRINO_MASS_EV,
        nnu=N_EFF,
        num_massive_neutrinos=1,
    )
    params.omch2 -= params.omnuh2
    return camb.get_background(params)


def radiation_term():
    """omega_r of photons and the massless neutrino species, from CAMB's own flat closure."""
    h, matter = 0.67, 0.143
    return h * h * (1 - background(h, matter, 0.02236).get_Omega("de")) - matter


def flat_model(vacuum, matter, baryons, radiation):
    """Flat closure h**2 = omega_m + omega_r + omega_Lambda, checked against CAMB's vacuum density."""
    h = sqrt(matter + radiation + vacuum)
    bg = background(h, matter, baryons)
    if abs(h * h * bg.get_Omega("de") - vacuum) > 1e-8:
        raise ValueError("CAMB's flat closure differs from the screen's vacuum term")
    return h, bg


def camb_readings(bg, matter, baryons):
    """R, l_A and omega_b with CAMB's comoving distance and sound horizon r_* at CAMB's z_*, the check readout."""
    derived = bg.get_derived_params()
    distance = bg.comoving_radial_distance(derived["zstar"])
    readings = np.array([100 * sqrt(matter) * distance / C_KM_S, pi * distance / derived["rstar"], baryons])
    if abs(readings[1] - 100 * pi / derived["thetastar"]) > 1e-3:
        raise ValueError("Acoustic scale and CAMB's angle disagree")
    return readings, derived


def prior_readings(bg, matter, baryons):
    """R, l_A and omega_b as Chen, Huang and Wang made the priors (their Section II A), the main readout.

    z_* comes from CAMB's recombination, as in the Planck chains they read. D_M(z_*) and r_s(z_*) come from
    their flat E(a), whose radiation is Omega_m / (1 + z_eq) with z_eq = 2.5e4 omega_m (T / 2.7 K)**-4,
    and from their sound speed with 3 omega_b / (4 omega_gamma) = 31500 omega_b (T / 2.7 K)**-4.
    """
    derived = bg.get_derived_params()
    h = bg.Params.H0 / 100
    t = TEMPERATURE_K / 2.7
    share = matter / h**2
    radiation = share / (1 + 2.5e4 * matter * t**-4)
    vacuum = 1 - share - radiation

    def rate(a):
        return sqrt(radiation / a**4 + share / a**3 + vacuum)

    decoupling = 1 / (1 + derived["zstar"])
    loading = 31500 * baryons * t**-4
    hubble = C_KM_S / (100 * h)
    sound = quad(lambda a: 1 / (a * a * rate(a) * sqrt(3 * (1 + loading * a))), 0, decoupling,
                 epsabs=0, epsrel=1e-12, limit=400)[0]
    distance = quad(lambda a: 1 / (a * a * rate(a)), decoupling, 1, epsabs=0, epsrel=1e-12, limit=400)[0]
    readings = np.array([100 * sqrt(matter) * hubble * distance / C_KM_S, pi * distance / sound, baryons])
    return readings, derived


def whiten(readings):
    return solve_triangular(LOWER, readings - MEAN, lower=True)


def readout_check():
    """R and l_A at the Planck means in both readouts, in units of the published errors."""
    h, baryons = PLANCK_MEANS["H0"] / 100, PLANCK_MEANS["omega_b"]
    matter = baryons + PLANCK_MEANS["omega_c"] + float(background(h, 0.143, baryons).Params.omnuh2)
    bg = background(h, matter, baryons)
    out = dict(PLANCK_MEANS, omega_m_with_neutrino=matter, published=dict(R=MEAN[0], l_A=MEAN[1]))
    for name, readout in (("prior_readout", prior_readings), ("camb_readout", camb_readings)):
        readings = readout(bg, matter, baryons)[0]
        pulls = (readings - MEAN) / np.sqrt(np.diag(COVARIANCE))
        out[name] = dict(R=readings[0], l_A=readings[1], R_pull=pulls[0], l_A_pull=pulls[1])
    return out


def drag_distances(bg, z, kinds, ruler):
    """D_M/r_d, D_H/r_d and D_V/r_d at the DESI redshifts."""
    unique, index = np.unique(z, return_inverse=True)
    transverse = bg.comoving_radial_distance(unique)[index]
    radial = C_KM_S / bg.hubble_parameter(unique)[index]
    modes = {"DM_over_rs": transverse, "DH_over_rs": radial, "DV_over_rs": np.cbrt(z * transverse**2 * radial)}
    return np.array([modes[kind][i] for i, kind in enumerate(kinds)]) / ruler


def summary(h, matter, baryons, radiation, readings, derived):
    return dict(
        h=h,
        H0_km_s_Mpc=100 * h,
        omega_m=matter,
        omega_b=baryons,
        omega_Lambda=h * h - matter - radiation,
        matter_share=matter / h**2,
        readings=readings.tolist(),
        residual_in_marginal_sigma=((readings - MEAN) / np.sqrt(np.diag(COVARIANCE))).tolist(),
        chi_squared=float(whiten(readings) @ whiten(readings)),
        age_Gyr=float(derived["age"]),
        z_star=float(derived["zstar"]),
        thetastar_100=float(derived["thetastar"]),
        r_star_Mpc=float(derived["rstar"]),
        r_drag_Mpc=float(derived["rdrag"]),
    )


def fixed_screen_fit(vacuum, radiation, bounds, starts=STARTS, readout=prior_readings):
    """Fit omega_m and omega_b at a fixed vacuum term from each start; keep the lower chi-squared."""
    memo = {}

    def readings(x):
        key = (float(x[0]), float(x[1]))
        if key not in memo:
            memo[key] = readout(flat_model(vacuum, *key, radiation)[1], *key)[0]
        return memo[key]

    runs = []
    for start in starts:
        result = least_squares(lambda x: whiten(readings(x)), start, bounds=bounds, **FIT_OPTIONS)
        if not result.success:
            raise ArithmeticError(result.message)
        runs.append(result)
    best = min(runs, key=lambda r: r.fun @ r.fun)
    matter, baryons = (float(v) for v in best.x)
    h, bg = flat_model(vacuum, matter, baryons, radiation)
    out = summary(h, matter, baryons, radiation, *readout(bg, matter, baryons))
    out["active_bounds"] = [int(v) for v in best.active_mask]
    out["starts"] = [
        dict(start=list(start), end=[float(v) for v in r.x], chi_squared=float(r.fun @ r.fun),
             active_bounds=[int(v) for v in r.active_mask])
        for start, r in zip(starts, runs, strict=True)
    ]
    return out


def free_horizon_fit(radiation, readout=prior_readings):
    """The control: h, omega_m and omega_b fitted to the same three numbers, the vacuum term free."""

    def error(x):
        h, matter, baryons = x
        return whiten(readout(background(h, matter, baryons), matter, baryons)[0])

    runs = []
    for start in FREE_STARTS:
        result = least_squares(error, start, bounds=FREE_BOUNDS, **FREE_OPTIONS)
        if not result.success:
            raise ArithmeticError(result.message)
        runs.append(result)
    if np.max(np.abs(runs[0].x - runs[1].x)) > 1e-6:
        raise ArithmeticError("The two starts of the free fit disagree")
    h, matter, baryons = (float(v) for v in min(runs, key=lambda r: r.fun @ r.fun).x)
    bg = background(h, matter, baryons)
    out = summary(h, matter, baryons, radiation, *readout(bg, matter, baryons))
    if abs(h * h * bg.get_Omega("de") - out["omega_Lambda"]) > 1e-8:
        raise ValueError("CAMB's flat closure differs from the radiation term")
    out["starts"] = [
        dict(start=list(start), end=[float(v) for v in r.x], chi_squared=float(r.fun @ r.fun))
        for start, r in zip(FREE_STARTS, runs, strict=True)
    ]
    return out


def sky_at(vacuum, matter, baryons, radiation, readout=prior_readings):
    return readout(flat_model(vacuum, matter, baryons, radiation)[1], matter, baryons)[0]


def ladder_test(vacuum202, fixed202, free, radiation, readout=prior_readings):
    """Where the rung of size 202 lies among the vacuum terms that the three numbers admit."""

    def profile(vacuum, start):
        return fixed_screen_fit(vacuum, radiation, WIDER_BOUNDS, starts=(start,), readout=readout)["chi_squared"]

    centre = free["omega_Lambda"]
    start = [free["omega_m"], free["omega_b"]]
    ends = []
    for edge in (0.85 * centre, 1.15 * centre):
        low, high = sorted((edge, centre))
        root = brentq(lambda v: profile(v, start) - 1, low, high, xtol=1e-9, rtol=1e-12)
        # A second start must find the same profile at the edge of the interval.
        if abs(profile(root, STARTS[1]) - 1) > 1e-4:
            raise ArithmeticError("The profile depends on the start")
        ends.append(root)
    low, high = sorted(ends)
    # Linear check from the curvature of chi-squared in (omega_Lambda, omega_m, omega_b) at the free fit.
    point = np.array([centre, free["omega_m"], free["omega_b"]])
    columns = []
    for i, step in enumerate([2e-4, 5e-5, 1e-5]):
        shift = np.zeros(3)
        shift[i] = step
        plus = sky_at(*(point + shift), radiation, readout)
        minus = sky_at(*(point - shift), radiation, readout)
        columns.append((plus - minus) / (2 * step))
    white = solve_triangular(LOWER, np.array(columns).T, lower=True)
    linear_sigma = float(sqrt(np.linalg.inv(white.T @ white)[0, 0]))
    width = log(high / low)
    rung = vacuum202
    return dict(
        residual_at_202_in_combined_errors=sqrt(fixed202["chi_squared"]),
        omega_Lambda_rung_202=rung,
        omega_Lambda_free_fit=centre,
        one_error_interval_omega_Lambda=[low, high],
        one_error_interval_relative_to_free_fit=[low / centre - 1, high / centre - 1],
        linear_one_sigma_omega_Lambda=linear_sigma,
        rung_offset_in_linear_sigma=(rung - centre) / linear_sigma,
        rung_spacing_factor=4,
        chance_that_a_randomly_offset_ladder_has_a_rung_inside=width / log(4),
        definition=(
            "The interval holds every vacuum term at which the best flat fit of omega_m and omega_b leaves "
            "chi-squared at most 1 on the three numbers. Rungs are spaced by a factor 4 in Lambda, so a ladder "
            "with a uniformly random logarithmic offset has a rung inside with probability ln(high/low)/ln 4."
        ),
    )


def galaxy_forecast(fit, radiation, z, kinds, observed, covariance, vacuum=None, readout=prior_readings):
    """Forecast the thirteen DESI distances from the sky fit and carry the sky-fit uncertainty along.

    With a vacuum term the screen is fixed and omega_m, omega_b vary; without one h varies as well.
    """
    fixed = vacuum is not None

    def readings(p):
        if fixed:
            matter, baryons = p
            h, bg = flat_model(vacuum, matter, baryons, radiation)
        else:
            h, matter, baryons = p
            bg = background(h, matter, baryons)
        sky, derived = readout(bg, matter, baryons)
        return np.concatenate([sky, drag_distances(bg, z, kinds, derived["rdrag"])])

    point = np.array([fit["omega_m"], fit["omega_b"]] if fixed else [fit["h"], fit["omega_m"], fit["omega_b"]])
    steps = FIXED_STEPS if fixed else FREE_STEPS
    central = readings(point)

    def propagated(scale):
        columns = []
        for i, step in enumerate(steps * scale):
            shift = np.zeros(len(point))
            shift[i] = step
            columns.append((readings(point + shift) - readings(point - shift)) / (2 * step))
        jacobian = np.array(columns).T
        sky = solve_triangular(LOWER, jacobian[:3], lower=True)
        parameter_covariance = np.linalg.inv(sky.T @ sky)
        return jacobian[3:] @ parameter_covariance @ jacobian[3:].T, parameter_covariance

    extra, parameter_covariance = propagated(1.0)
    extra_half, _ = propagated(0.5)
    residual = central[3:] - observed

    def score(c):
        white = solve_triangular(np.linalg.cholesky(c), residual, lower=True)
        return float(white @ white)

    point_chi2, predictive = score(covariance), score(covariance + extra)
    # Six transverse to radial contrasts at the paired redshifts; the common ruler cancels.
    rows = []
    for redshift in np.unique(z):
        where = np.flatnonzero(z == redshift)
        if len(where) == 2:
            (m,) = where[kinds[where] == "DM_over_rs"]
            (r,) = where[kinds[where] == "DH_over_rs"]
            row = np.zeros(len(z))
            row[m], row[r] = 1, -central[3 + m] / central[3 + r]
            rows.append(row)
    contrast = np.array(rows)
    difference = contrast @ observed
    shape = float(difference @ np.linalg.solve(contrast @ covariance @ contrast.T, difference))
    i = int(np.flatnonzero((z == 0.934) & (kinds == "DM_over_rs"))[0])
    return dict(
        parameters=["omega_m", "omega_b"] if fixed else ["h", "omega_m", "omega_b"],
        derivative_steps=steps.tolist(),
        sky_parameter_covariance=parameter_covariance.tolist(),
        forecast=central[3:].tolist(),
        forecast_spread=np.sqrt(np.diag(extra)).tolist(),
        propagated_forecast_covariance=extra.tolist(),
        residual_in_marginal_survey_sigma=(residual / np.sqrt(np.diag(covariance))).tolist(),
        point_chi_squared=point_chi2,
        point_tail_13=float(chi2.sf(point_chi2, 13)),
        predictive_chi_squared=predictive,
        predictive_tail_13=float(chi2.sf(predictive, 13)),
        predictive_chi_squared_with_half_steps=score(covariance + extra_half),
        ruler_free_contrasts=len(rows),
        ruler_free_chi_squared=shape,
        ruler_free_tail_6=float(chi2.sf(shape, 6)),
        transverse_at_z_0_934=dict(
            forecast=float(central[3 + i]),
            forecast_spread=float(sqrt(extra[i, i])),
            DESI=float(observed[i]),
            DESI_sigma=float(sqrt(covariance[i, i])),
        ),
    )


def onset_and_horizon(h0, matter, radiation, vacuum):
    """Acceleration onset, event horizon and age of H(a)**2 = H0**2 (O_L + O_m a**-3 + O_r a**-4)."""
    onset = 1 / brentq(lambda a: matter / (2 * a**3) + radiation / a**4 - vacuum, 0.1, 1.0, xtol=1e-14) - 1
    # The proper distance today to the event horizon is c times the integral of da / (a**2 H) from a = 1 on.
    horizon = C_KM_S / h0 * quad(lambda u: 1 / sqrt(vacuum + matter * u**3 + radiation * u**4), 0, 1, epsabs=1e-13)[0]
    age = quad(lambda a: a / sqrt(radiation + matter * a + vacuum * a**4), 0, 1, epsabs=1e-13)[0]
    return dict(
        acceleration_onset_redshift=onset,
        event_horizon_Gly=horizon / GLY_MPC,
        age_Gyr=age * MPC_M / (h0 * 1e3 * GYR_S),
    )


def camb_expansion(bg, h):
    """Age, acceleration onset and event horizon of a CAMB background."""
    shares = {k: float(bg.get_Omega(k)) for k in ("photon", "neutrino", "nu", "baryon", "cdm", "de")}
    matter = shares["baryon"] + shares["cdm"] + shares["nu"]
    radiation = shares["photon"] + shares["neutrino"]
    h0 = 100 * h

    def deceleration(z):
        # q = d ln H / d ln(1+z) - 1, from CAMB's expansion rate.
        x, eps = np.log1p(z), 1e-4
        up, down = bg.hubble_parameter(np.expm1(x + eps)), bg.hubble_parameter(np.expm1(x - eps))
        return (np.log(up) - np.log(down)) / (2 * eps) - 1

    onset = brentq(deceleration, 0.2, 1.5, xtol=1e-10)
    # Below redshift 3 the massive neutrino is cold, so three density terms describe H there and for
    # every a >= 1 that the event horizon needs. The check below compares them with CAMB.
    zs = np.linspace(0, 3, 31)
    closed = h0 * np.sqrt(shares["de"] + matter * (1 + zs) ** 3 + radiation * (1 + zs) ** 4)
    if np.max(np.abs(closed / bg.hubble_parameter(zs) - 1)) > 1e-5:
        raise ValueError("Three density terms do not describe CAMB's expansion")
    analytic = onset_and_horizon(h0, matter, radiation, shares["de"])
    # CAMB's derived age integrates dt in one call at its default tolerance, good to a few parts in 1e5.
    # The converged integral of CAMB's own H(z) is recorded beside it.
    integral = quad(lambda x: 1 / bg.hubble_parameter(np.expm1(x)), 0, np.log(1e9), limit=400, epsrel=1e-11)[0]
    integrated = integral * MPC_M / 1e3 / GYR_S
    age = float(bg.get_derived_params()["age"])
    if abs(integrated / age - 1) > 5e-5 or abs(analytic["acceleration_onset_redshift"] - onset) > 1e-4:
        raise ValueError("CAMB's age or onset disagrees with the three-term description")
    return dict(
        matter_share=matter,
        H0_km_s_Mpc=h0,
        age_Gyr=age,
        age_Gyr_converged_integral_of_CAMB_H=integrated,
        acceleration_onset_redshift=float(onset),
        acceleration_onset_redshift_three_terms=analytic["acceleration_onset_redshift"],
        event_horizon_Gly=analytic["event_horizon_Gly"],
    )


def massless_radiation():
    """omega of photons at 2.7255 K and N_eff = 3.046 massless neutrino species, from SI constants."""
    k, hbar, c, g = 1.380649e-23, 6.62607015e-34 / (2 * pi), 299792458.0, 6.67430e-11
    density = pi**2 * k**4 * TEMPERATURE_K**4 / (15 * hbar**3 * c**5)
    photons = 8 * pi * g * density / 3 / (1e5 / MPC_M) ** 2
    return photons * (1 + 7 / 8 * (4 / 11) ** (4 / 3) * N_EFF)


def dust_and_vacuum(vacuum, share):
    """H_0, age, onset and event horizon of matter and vacuum alone at a given share."""
    h_lambda = 100 * sqrt(vacuum)
    ratio = share / (1 - share)
    horizon = C_KM_S / h_lambda * quad(lambda u: 1 / sqrt(1 + ratio * u**3), 0, 1, epsabs=1e-13)[0]
    return dict(
        H0_km_s_Mpc=h_lambda / sqrt(1 - share),
        age_Gyr=2 * asinh(1 / sqrt(ratio)) / 3 * MPC_M / (h_lambda * 1e3 * GYR_S),
        acceleration_onset_redshift=(2 / ratio) ** (1 / 3) - 1,
        event_horizon_Gly=horizon / GLY_MPC,
    )


def fitted_background(vacuum, fit, radiation):
    """Age, acceleration onset and event horizon of the background that a sky fit assigns."""
    _, bg = flat_model(vacuum, fit["omega_m"], fit["omega_b"], radiation)
    return dict(camb=camb_expansion(bg, fit["h"]), dust_and_vacuum=dust_and_vacuum(vacuum, fit["matter_share"]))


def against_earth(fit):
    """The conclusions of a sky fit beside Planck's and the distance ladder's, in their standard errors."""
    out = {}
    for key in ("H0_km_s_Mpc", "matter_share", "age_Gyr", "thetastar_100"):
        centre, sigma = PLANCK[key]
        out[key] = dict(fit=fit[key], planck=centre, sigma=sigma, standard_errors=(fit[key] - centre) / sigma)
    centre, sigma = LADDER["H0_km_s_Mpc"]
    out["H0_against_distance_ladder"] = dict(fit=fit["H0_km_s_Mpc"], ladder=centre, sigma=sigma,
                                             standard_errors=(fit["H0_km_s_Mpc"] - centre) / sigma)
    return out


def copied_share(vacuum, radiation):
    """The flat model at the screen's vacuum term with Planck's matter share copied into it."""
    share = COPIED_SHARE
    h = sqrt((vacuum + radiation) / (1 - share))
    matter, baryons = share * h * h, float(MEAN[2])
    _, bg = flat_model(vacuum, matter, baryons, radiation)
    light = massless_radiation()
    h_light = sqrt((vacuum + light) / (1 - share))
    acoustic = dict(omega_b=baryons)
    for name, readout in (("prior_readout", prior_readings), ("camb_readout", camb_readings)):
        readings, derived = readout(bg, matter, baryons)
        white = whiten(readings)
        acoustic[name] = dict(l_A=readings[1], l_A_pull=(readings[1] - MEAN[1]) / sqrt(COVARIANCE[1, 1]),
                              chi_squared=float(white @ white))
    angle = float(derived["thetastar"])
    centre, sigma = PLANCK["thetastar_100"]
    acoustic.update(thetastar_100=angle, thetastar_pull_against_planck=(angle - centre) / sigma)
    return dict(
        matter_share=share,
        camb=camb_expansion(bg, h),
        photons_and_massless_neutrinos=dict(
            omega_radiation=light, H0_km_s_Mpc=100 * h_light,
            **onset_and_horizon(100 * h_light, share, light / h_light**2, vacuum / h_light**2)),
        dust_and_vacuum=dust_and_vacuum(vacuum, share),
        acoustic_readings=acoustic,
    )


def spectrum_cl(fit):
    """Lensed TT, TE and EE C_l in muK**2 at l = 0 to 2508 for the supplied spectral settings."""
    camb = load_camb()
    h, matter, baryons = fit["h"], fit["omega_m"], fit["omega_b"]
    params = camb.CAMBparams()
    params.set_cosmology(
        H0=100 * h,
        ombh2=baryons,
        omch2=matter - baryons,
        TCMB=TEMPERATURE_K,
        tau=SPECTRUM["optical_depth"],
        nnu=N_EFF,
        mnu=NEUTRINO_MASS_EV,
        num_massive_neutrinos=1,
    )
    params.omch2 = matter - baryons - params.omnuh2
    params.InitPower.set_params(As=SPECTRUM["scalar_amplitude"], ns=SPECTRUM["scalar_tilt"])
    params.set_for_lmax(SPECTRUM["lmax"], lens_potential_accuracy=SPECTRUM["lens_potential_accuracy"])
    params.NonLinearModel.set_params(halofit_version=SPECTRUM["halofit_version"])
    boost = SPECTRUM["accuracy_boost"]
    params.set_accuracy(AccuracyBoost=boost, lAccuracyBoost=boost, lSampleBoost=boost)
    dl = camb.get_results(params).get_total_cls(lmax=2508, CMB_unit="muK")[:, [0, 3, 1]].T
    ell = np.arange(2509)
    factor = np.zeros(2509)
    factor[2:] = 2 * pi / (ell[2:] * (ell[2:] + 1))
    return dl * factor


READOUTS = dict(
    prior_readout=(
        "R and l_A as Chen, Huang and Wang define them (arXiv:1808.05724, Section II A). z_* comes from CAMB's "
        "recombination, as in the Planck chains they read. D_M and r_s come from their flat E(a) with radiation "
        "Omega_m/(1+z_eq), z_eq = 2.5e4 omega_m (T/2.7 K)**-4, and their sound speed."
    ),
    camb_readout="R and l_A with CAMB's comoving distance and sound horizon r_* at CAMB's z_*.",
)


def calculation(readout, vacuum, radiation, screens, desi):
    """Fits in both boxes, free control, ladder, galaxy forecast and background of the 202 fit for one readout."""
    z, kinds, observed, covariance = desi
    levels = {}
    for level in LEVELS:
        levels[str(level)] = dict(
            vacuum_rate_km_s_Mpc=float(screens[str(level)]["H_dS_km_s_Mpc"]),
            omega_Lambda=vacuum[level],
            original_bounds=fixed_screen_fit(vacuum[level], radiation, ORIGINAL_BOUNDS, readout=readout),
            wider_bounds=fixed_screen_fit(vacuum[level], radiation, WIDER_BOUNDS, readout=readout),
        )
    fit202 = levels["202"]["wider_bounds"]
    free = free_horizon_fit(radiation, readout=readout)
    return dict(
        levels=levels,
        free_horizon_control=free,
        ladder=ladder_test(vacuum[202], fit202, free, radiation, readout=readout),
        galaxy_forecast_at_202_sky_fit=dict(
            fixed_screen=galaxy_forecast(fit202, radiation, z, kinds, observed, covariance, vacuum=vacuum[202],
                                         readout=readout),
            free_horizon=galaxy_forecast(free, radiation, z, kinds, observed, covariance, readout=readout),
        ),
        background_of_202_fit=fitted_background(vacuum[202], fit202, radiation),
        against_earth_at_202=against_earth(fit202),
    )


def run(cache, mirror):
    camb = load_camb()
    desi = desi_release(cache)
    folder, planck_digests = planck_files(cache, mirror)
    bands = PlanckBands(folder)
    official = None if mirror else bands.official_check()
    screens = {str(row["level"]): row for row in screen_report()["levels"]}
    vacuum = {level: (float(screens[str(level)]["H_dS_km_s_Mpc"]) / 100) ** 2 for level in LEVELS}
    radiation = radiation_term()

    # Every background is computed before the first spectrum. A CAMB spectrum in the same process moves
    # later recombination readings by about 1e-7, and background_order_check records that shift.
    main = calculation(prior_readings, vacuum, radiation, screens, desi)
    check = calculation(camb_readings, vacuum, radiation, screens, desi)
    copied = copied_share(vacuum[202], radiation)
    at_means = readout_check()
    fit202 = main["levels"]["202"]["wider_bounds"]

    def derived202():
        return background(fit202["h"], fit202["omega_m"], fit202["omega_b"]).get_derived_params()

    before = derived202()
    # Each wider-box fit and each free control, frozen, scored on the 613 bands without any refit.
    for block in (main, check):
        for row in [*(block["levels"][str(level)] for level in LEVELS), block["free_horizon_control"]]:
            cl = spectrum_cl(row.get("wider_bounds", row))
            row["planck_613_bands_at_frozen_fit"] = bands.score(bands.binned(cl, SPECTRUM["planck_calibration"]))
    after = derived202()
    z, kinds, _, _ = desi

    return dict(
        software=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                      camb=camb.__version__),
        inputs=dict(
            distance_priors=dict(PRIOR, covariance=COVARIANCE.tolist()),
            desi_dr2=dict(source="https://arxiv.org/abs/2503.14738", commit=DESI_COMMIT,
                          files={name: dict(url=DESI_URL + name, sha256=value) for name, value in DESI_FILES.items()}),
            planck_plik_lite=dict(
                source="https://arxiv.org/abs/1907.12875",
                archive=PLANCK_MIRROR if mirror else PLANCK_ARCHIVE,
                directory=PLANCK_DIRECTORY,
                sha256=planck_digests,
                official_self_test=official,
            ),
            planck_2018_comparison=PLANCK,
            distance_ladder=LADDER,
        ),
        supplied=dict(
            geometry="spatially flat; the vacuum term is the screen's, 3/R_L**2 with R_L = l_P sqrt(20*4**L*P/4pi)",
            horizon_premise="the screen area is the horizon a late observer reads",
            cell_area="P*l_P**2 per cell, P and l_P as in discrete_spherical_refinement.py",
            radiation_temperature_K=TEMPERATURE_K,
            neutrinos=dict(massive=1, mass_eV=NEUTRINO_MASS_EV, N_eff=N_EFF),
            recombination="CAMB 1.6.6 with its nucleosynthesis helium; z_* from CAMB",
            omega_radiation_from_CAMB_closure=radiation,
            spectra=SPECTRUM,
            settled_screens_of_size_201_or_203="none",
        ),
        screen=dict(
            source="discrete_spherical_refinement.py",
            P=screen_report()["inputs"]["pixel"],
            # The vacuum term is proportional to 1/P; the longer value of P moves it by about 3e-12.
            relative_change_of_vacuum_term_with_P_1_6309682414045266=1.6309682414 / 1.6309682414045266 - 1,
        ),
        bounds=dict(original=ORIGINAL_BOUNDS, wider=WIDER_BOUNDS, free_horizon=FREE_BOUNDS),
        starts=dict(fixed_screen=STARTS, free_horizon=FREE_STARTS),
        readout=dict(definition=READOUTS["prior_readout"], check_at_planck_means=at_means),
        **main,
        galaxy_distances=dict(
            redshifts=z.tolist(), quantities=kinds.tolist(),
            assumptions=(
                "Independent Gaussian releases, locally flat parameter priors, linear response around each sky fit "
                "and fixed nuisance settings. The predictive covariance is C_B + B V B^T with V = (S^T C_S^-1 S)^-1."
            ),
        ),
        copied_share=copied,
        ages_and_horizons=(
            "Ages are elapsed proper time on comoving clocks of the flat reconstruction from a = 0 to a = 1, in "
            "Julian gigayears. age_Gyr is CAMB's derived age, integrated in one call; the converged integral of "
            "CAMB's H(z) is recorded beside it. The event horizon is c times the integral of dt/a from a = 1 on, "
            "the proper distance at a = 1 beyond which light emitted at a = 1 never reaches the comoving observer, "
            "in billions of Julian light years."
        ),
        camb_readout_check=dict(definition=READOUTS["camb_readout"], **check),
        background_order_check=dict(
            relative_change_after_spectra={
                k: float(after[k] / before[k] - 1) for k in ("age", "zstar", "rstar", "rdrag")
            }
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--cache", type=Path, required=True, help="directory for the downloaded inputs")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    parser.add_argument("--plik-mirror", action="store_true",
                        help="take the five Plik-lite data files from the Cobaya copy; skips the Planck self-test")
    args = parser.parse_args()
    report = run(args.cache.resolve(), args.plik_mirror)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    for level in LEVELS:
        row, same = report["levels"][str(level)], report["camb_readout_check"]["levels"][str(level)]
        print(level, round(row["original_bounds"]["chi_squared"], 2), round(row["wider_bounds"]["chi_squared"], 8),
              round(row["planck_613_bands_at_frozen_fit"]["chi_squared"], 2), "| CAMB readout",
              round(same["original_bounds"]["chi_squared"], 2), round(same["wider_bounds"]["chi_squared"], 8),
              round(same["planck_613_bands_at_frozen_fit"]["chi_squared"], 2))
