"""Discrete horizon, absolute distance checks and a native protected-record test."""

import hashlib
import json
import math
import os
import sys
from decimal import Decimal, localcontext
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp
from mpmath import iv
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.stats import chi2, norm

HERE = Path(__file__).resolve().parent
RER = HERE.parents[5]
BAO = RER / "code/cosmology/paid_trail_bao"
USB = Path(
    os.environ.get(
        "MV_ARCHIVE",
        "/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129",
    )
)
P = Decimal("1.6309682414")
LP = Decimal("1.616255e-35")
LP_SIG = Decimal("0.000018e-35")
PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494")
MPC_M = Decimal("3.0856775814913673e22")
C = Decimal(299792458)
CLIPPED = {2, 3, 8, 14, 15, 16, 18, 21, 22, 24, 31, 32, 33, 36, 37, 42, 55}
MEAN = BAO / "desi_gaussian_bao_ALL_GCcomb_mean.txt"
COV = BAO / "desi_gaussian_bao_ALL_GCcomb_cov.txt"
assert (
    hashlib.sha256(MEAN.read_bytes()).hexdigest(),
    hashlib.sha256(COV.read_bytes()).hexdigest(),
) == (
    "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
    "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
)


def level(k):
    cells = 20 * 4**k
    nats = P * cells / 4
    lam = 3 * PI / nats
    si = lam / LP**2
    h = C * (si / 3).sqrt() * MPC_M / 1000
    return dict(
        L=k,
        cells=str(cells),
        nats=nats,
        Lambda_lP2=lam,
        Lambda_m2=si,
        H_Lambda_km_s_Mpc=h,
        H_Lambda_s1=h * 1000 / MPC_M,
        geometric_SI_sigma_relative_from_lP=2 * LP_SIG / LP,
    )


def source_roots():
    rc = json.loads((RER / "model/candidate_laws/interval_echo/openwave/row_28_acceleration/anchor_calibration/rc_load_source_only_certificate.json").read_bytes())
    others = json.loads((RER / "code/capacity_readback/manifests/n_closure_branch_certificate.json").read_bytes())
    pix = Decimal(others["source_inputs"]["P"])
    # Compare branches using their own pixel, avoiding a mixed P convention.
    target = 5 * pix * 4**202
    roots = {row["branch_id"]: Decimal(row["N"]) for row in others["branches"]}
    roots["RC_LOAD"] = PI * Decimal(rc["fixed_point"]["X"]["lo"]).exp()
    roots["electroweak_baseline"] = Decimal(others["conditional_baseline"]["N0"])
    values = []
    for name, val in roots.items():
        real_level = (val / (5 * pix)).ln() / Decimal(4).ln()
        values.append(
            dict(
                branch=name,
                nats=val,
                fractional_level=real_level,
                relative_to_level202=val / target - 1,
                log_nearest_level=int(real_level.to_integral_value()),
                between_201_and_203=target / 4 < val < target * 4,
            )
        )
    return dict(
        source_pixel=pix,
        consistent_level202_target=target,
        branches=values,
        log_nearest_basin=[target / 2, 2 * target],
    )


def physical_grids():
    n = level(202)
    planck = 3 * Decimal("0.6847") * (Decimal("67.36") * 1000 / MPC_M) ** 2 / C**2
    cap = 3 * PI / (LP**2 * planck)
    # Chronometer and BAO-CMB comparison used in the paper. The chain statistic is
    # replayed from the archived weighted primary-sample summary.
    ref = (
        RER
        / "code/cosmology/fixed_capacity_wlaw/runtime/official_desi_dr2_fz13_retrospective.json"
    )
    chain = json.loads(ref.read_text())["base_lcdm_capacity_display"]["combined"][
        "Lambda_lP2"
    ]
    cmean, cstd = [Decimal(str(chain[x])) for x in ("weighted_mean", "weighted_std")]
    return dict(
        grid=[level(k) for k in (122, 201, 202, 203)],
        calibration=dict(pixel=P, ell_P_m=LP),
        Planck_TTTEEE_lowE_lensing=dict(
            capacity_from_centrals=cap,
            lambda_m2=planck,
            level202_capacity_relative=n["nats"] / cap - 1,
            level202_lambda_relative=n["Lambda_m2"] / planck - 1,
        ),
        BAO_CMB_flat_LCDM=dict(
            mean_Lambda_lP2=cmean,
            standard_deviation=cstd,
            posterior_sd_offset=(n["Lambda_lP2"] - cmean) / cstd,
            effective_pixel_for_level202_at_posterior_mean=P * n["Lambda_lP2"] / cmean,
            effective_pixel_conditional_95=[
                P
                * n["Lambda_lP2"]
                / Decimal(str(chain["weighted_step_cdf_quantiles"][u]))
                for u in ("0.975", "0.025")
            ],
            central_95=chain["weighted_step_cdf_quantiles"],
        ),
        source_branches=source_roots(),
    )


def data():
    table = np.loadtxt(MEAN, dtype=str, skiprows=1)
    return (
        table[:, 0].astype(float),
        table[:, 1].astype(float),
        table[:, 2],
        np.loadtxt(COV),
    )


def clock_window():
    """Exact least-squares functional on the 53 retained plotted ages."""
    z = [sp.Rational(305 + 10 * i, 1000) for i in range(70) if i not in CLIPPED]
    x = sp.Matrix(
        [
            [1, u, max(0, u - sp.Rational(55, 100)), max(0, u - sp.Rational(78, 100))]
            for u in z
        ]
    )
    weights = list(((x.T * x).inv() * x.T).row(1))
    assert sum(weights) == 0 and sum(w * u for w, u in zip(weights, z)) == 1
    return z, weights


def rational_iv(x):
    return iv.mpf(int(x.p)) / int(x.q)


def window_range(mu):
    """Enclose the response of H(window 1) / H_Lambda for every admitted matter ratio."""
    iv.dps = 38
    z, weights = clock_window()
    q = [(1 + rational_iv(v)) ** 3 for v in z]
    w = [rational_iv(v) for v in weights]
    # Cover the Fieller interval outwards, including numerical rounding at its endpoints.
    lo, hi = [
        iv.mpf(str(v))
        for v in (math.floor(mu[0] * 1e8) / 1e8, math.ceil(mu[1] * 1e8) / 1e8)
    ]
    # For f_i(mu) = 2/3 asinh(1/sqrt(mu*(1+z_i)^3)), S=sum(w_i f_i).
    # S'=-sum(w_i/sqrt(1+mu*q_i))/(3*mu). Verify monotonicity on every subinterval.
    derivative_low = math.inf
    slices = 128
    for j in range(slices):
        left, right = lo + (hi - lo) * j / slices, lo + (hi - lo) * (j + 1) / slices
        box = iv.mpf([left.a, right.b])
        deriv = -sum(v / iv.sqrt(1 + box * t) for v, t in zip(w, q)) / (3 * box)
        derivative_low = min(derivative_low, float(deriv.a))
        assert deriv.a > 0

    def response(x):
        vec = [1 / iv.sqrt(x * t) for t in q]
        slope = sum(
            v * (iv.mpf(2) / 3) * iv.ln(u + iv.sqrt(1 + u * u)) for v, u in zip(w, vec)
        )
        assert slope.b < 0
        return -1 / (iv.mpf("1.46") * slope)

    low, high = response(lo), response(hi)
    assert high.a >= low.b
    return [
        math.floor(float(low.a) * 1e8) / 1e8,
        math.ceil(float(high.b) * 1e8) / 1e8,
    ], derivative_low


def fieller(z, y, kind, cov, confidence):
    indices = np.flatnonzero(kind == "DH_over_rs")
    i, j = indices[z[indices].argmin()], indices[z[indices].argmax()]
    # Give alpha/2 to the BAO ratio and alpha/2 to the absolute age reading.
    h = norm.isf((1 - confidence) / 4)
    den = y[j] ** 2 - h**2 * cov[j, j]
    mid = y[i] * y[j] - h**2 * cov[i, j]
    const = y[i] ** 2 - h**2 * cov[i, i]
    assert den > 0 and mid**2 > den * const
    r = np.array(
        [
            (mid - math.sqrt(mid**2 - den * const)) / den,
            (mid + math.sqrt(mid**2 - den * const)) / den,
        ]
    )
    u = (1 + z[i]) ** 3
    v = (1 + z[j]) ** 3
    assert r[0] > 1 and r[1] < math.sqrt(v / u)
    mu = (r * r - 1) / (v - r * r * u)
    window, minimum_derivative = window_range(mu)
    sigma = math.hypot(0.57, 12.32)
    absolute = [88.48 - h * sigma, 88.48 + h * sigma]
    rate = [absolute[0] / window[1], absolute[1] / window[0]]
    # Every L smaller than 201 or larger than 203 lies farther outside if these exclude.
    h202 = float(level(202)["H_Lambda_km_s_Mpc"])
    integer_interval = [
        math.ceil(202 - math.log2(rate[1] / h202)),
        math.floor(202 - math.log2(rate[0] / h202)),
    ]
    return dict(
        joint_coverage_at_least=confidence,
        BAO_redshifts=[z[i], z[j]],
        BAO_Hubble_distances=[y[i], y[j]],
        covariance_two_bins=cov[np.ix_([i, j], [i, j])].tolist(),
        gaussian_z=h,
        ratio=r.tolist(),
        mu_matter_over_vacuum=mu.tolist(),
        first_clock_window_factor=window,
        interval_proof_minimum_S_derivative=minimum_derivative,
        absolute_clock_interval=absolute,
        H_Lambda_interval_km_s_Mpc=rate,
        admissible_integer_levels_inclusive=integer_interval,
    )


def bao_profiles(z, y, kind, cov):
    chol = np.linalg.cholesky(cov)
    ruler = 147.09
    result = []
    for k in (201, 202, 203):
        b = float(level(k)["Lambda_m2"]) * (ruler * float(MPC_M)) ** 2 / 3

        def mean(a):
            def law(u):
                return 1 / math.sqrt(a * (1 + u) ** 3 + b)

            out = []
            for u, meter in zip(z, kind):
                dm = quad(law, 0, u, epsabs=1e-13, epsrel=1e-13)[0]
                dh = law(u)
                out.append(
                    {
                        "DH_over_rs": dh,
                        "DM_over_rs": dm,
                        "DV_over_rs": (u * dm * dm * dh) ** (1 / 3),
                    }[meter]
                )
            return np.array(out)

        def score(log_a):
            resid = np.linalg.solve(chol, y - mean(math.exp(log_a)))
            return float(resid @ resid)

        opt = minimize_scalar(
            score, bounds=(-20.0, -5.0), method="bounded", options={"xatol": 1e-13}
        )
        assert opt.success and -19.9 < opt.x < -5.1
        a = math.exp(opt.x)
        result.append(
            dict(
                level=k,
                BAO_vacuum_B=b,
                matter_A=a,
                chi2=opt.fun,
                nominal_dof=12,
                nominal_p=chi2.sf(opt.fun, 12),
                expansion_H0_km_s_Mpc=299792.458 * math.sqrt(a + b) / ruler,
                best_means=mean(a).tolist(),
            )
        )
    return result


def unlabelled_base(cfg):
    graph = nx.Graph()
    for i, adj in enumerate(cfg["root_neighbor"]):
        graph.add_edges_from((i, j) for j in adj)
    assert len(graph) == 20 and all(deg == 3 for _, deg in graph.degree())
    cycle_hist = {}
    for perm in nx.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter():
        unseen = set(graph.nodes)
        cycles = 0
        while unseen:
            j = next(iter(unseen))
            cycles += 1
            while j in unseen:
                unseen.remove(j)
                j = perm[j]
        cycle_hist[cycles] = cycle_hist.get(cycles, 0) + 1
    group = sum(cycle_hist.values())
    weighted = sum(count * 2**cycles for cycles, count in cycle_hist.items())
    assert group == 120 and weighted % group == 0
    orbits = weighted // group
    return dict(
        automorphisms=group,
        cycles_per_permutation={str(k): v for k, v in sorted(cycle_hist.items())},
        binary_parity_orbits=orbits,
        log_orbits_per_cell=math.log(orbits) / 20,
    )


def native():
    archive = USB / "manifest.json"
    manifest = json.loads(archive.read_bytes())["files"]
    cfg = USB / "protocol.json"
    assert hashlib.sha256(cfg.read_bytes()).hexdigest() == manifest[cfg.name]["sha256"]
    screens = []
    for k in (0, 1, 2, 6):
        path = USB / f"L{k}.internal"
        raw = path.read_bytes()
        assert hashlib.sha256(raw).hexdigest() == manifest[path.name]["sha256"]
        n = 20 * 4**k
        records = np.frombuffer(raw, np.uint8).reshape(n, 9).astype(np.uint16)
        words = records[:, 0] + 256 * records[:, 1]
        assert np.max(words) < 4096
        # Use all sectors of the same addressed port, grouped by genuine four-child parent.
        port0 = words % 2
        parities = np.bitwise_count(words) % 2
        if k:
            sibling_words = port0.reshape(-1, 4) @ np.array([1, 2, 4, 8])
            distinct = int(np.unique(sibling_words).size)
            parity_hist = np.bincount(
                parities.reshape(-1, 4) @ np.array([1, 2, 4, 8]), minlength=16
            ).tolist()
        else:
            distinct = None
            parity_hist = None
        screens.append(
            dict(
                level=k,
                cells=n,
                port0_ones=int(port0.sum()),
                distinct_twelve_port_words=int(np.unique(words).size),
                odd_cell_parities=int(parities.sum()),
                four_child_parity_histogram=parity_hist,
                distinct_four_child_port0_words=distinct,
                sha256=manifest[path.name]["sha256"],
            )
        )
    # A single independently available retained sector letter per address
    # suffices for the information-density bound. Fixed-state native writes leave it unchanged.
    one_bit = Decimal(2).ln()
    return dict(
        archive_manifest_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
        screens=screens,
        unlabelled_level0=unlabelled_base(json.loads(cfg.read_bytes())),
        all_level_relabelling_floor_nats_per_cell=(Decimal(13) / 20) * one_bit,
        exact_at_least_nats_per_cell_L0=one_bit - Decimal(120).ln() / 20,
        target_nats_per_carrier=P / 4,
        possible_sector_nats_per_cell=12 * one_bit,
        one_port_lower_bound_nats_per_cell=one_bit,
        one_port_ratio_to_proposed_allocation=4 * one_bit / P,
        twelve_port_ratio_to_proposed_allocation=48 * one_bit / P,
        allowed_one_bit_fraction_of_addresses=P / (4 * one_bit),
        fixed_herald_sector_messages_under_native_continuations=1,
    )


def plain(x):
    if isinstance(x, dict):
        return {k: plain(v) for k, v in x.items()}
    if isinstance(x, list):
        return [plain(v) for v in x]
    if isinstance(x, Decimal):
        return format(x, ".16e")
    if isinstance(x, float):
        return float(format(x, ".12g"))
    return x


def main():
    with localcontext() as ctx:
        ctx.prec = 60
        z, y, kind, cov = data()
        record = plain(
            dict(
                grid=physical_grids(),
                sound_ruler_free_clock_comparison=[
                    fieller(z, y, kind, cov, c) for c in (0.95, 0.99)
                ],
                Planck_drag_ruler_Mpc=147.09,
                BAO_DR2_full=bao_profiles(z, y, kind, cov),
                native_formation=native(),
            )
        )
    path = HERE / "results.json"
    if "--write" in sys.argv:
        path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    elif json.loads(path.read_text()) != record:
        raise AssertionError("The whole-screen receipt differs")
    print(
        "Reproduced the capacity grid, two sound-ruler-free clock confidence sets, DESI profiles and USB sector census."
    )


if __name__ == "__main__":
    main()
