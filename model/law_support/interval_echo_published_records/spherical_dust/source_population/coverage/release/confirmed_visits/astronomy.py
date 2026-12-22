"""Transfer the same-identifier visit and clock law to the ten enrolled galaxy mass maps."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from numpy.polynomial.legendre import leggauss

from cosmology.rar_deep_regime import rar_deep_regime_diagnostic as sparc
from cosmology.rar_deep_regime.boundary_source import source as leroy
from cosmology.rar_deep_regime.compensation import measure as optical

HERE = Path(__file__).resolve().parent
CAL = "NGC3198"
G = sparc.M_SUN_GM / sparc.KPC_M / 1e6


def capture(radius, t, a, k):
    """Solid-angle mean of min(1,a/d)^k for an emitter on a spherical shell."""
    r = np.asarray(radius)[:, None]
    t = np.asarray(t)[None, :]
    lo = abs(r - t)
    hi = r + t
    u = np.maximum(lo, a)
    v = np.maximum(hi, a)
    flat = np.maximum(0.0, np.minimum(hi, a) ** 2 - np.minimum(lo, a) ** 2) / 2
    if k == 4:
        tail = a**4 * (v - u) * (v + u) / (2 * u**2 * v**2)
    elif k == 2:
        tail = a * a * np.log1p((v - u) / u)
    elif k == 1:
        tail = a * (v - u)
    else:
        raise ValueError("Unregistered visit multiplicity")
    return (flat + tail) / (2 * r * t)


def response(exposure, L):
    h = -np.expm1(-exposure)
    q = np.sqrt(np.minimum(1.0, h))
    # Integer-length return also has an exact finite binomial expression.
    with np.errstate(divide="ignore"):
        return q * np.tanh(L * np.arctanh(q))


def load():
    kept, _ = leroy.enroll()
    from cosmology.paid_trail_bao import __file__ as bao_file

    enrolled = Path(bao_file).parent / "source_profile.json"
    kinematics = json.loads(enrolled.read_bytes())["resolved_maps"]["inputs"]
    lensfile = optical.HERE / "inputs.json"
    a0file = sparc.HERE / "receipts/stellar_lensing.json"
    raw = json.loads(lensfile.read_bytes())
    records = sparc.read_table2()
    maps = {}
    for name, (catalogue, source, rows, _, _) in kept.items():
        radii = (
            np.array([float(r["r"]) for r in rows])
            * catalogue["dist_mpc"]
            / float(source["Dist"])
        )
        bounds = leroy.edges(radii)
        table = [
            leroy.filled(radii, rows, key)[0]
            for key in ("Sigma*", "SigmaHI", "SigmaH2")
        ]
        surface = sum(table)
        assert min(surface) >= 0
        obs = kinematics[name]
        # Cross-check each borrowed selection/ordinary force against the original SPARC table.
        by_r = {x["rad_kpc"]: x for x in records if x["name"] == name}
        for radius, v, e, b in zip(
            *(
                obs[key]
                for key in ("radius_kpc", "observed_kms", "error_kms", "baryons_kms")
            ),
            strict=True,
        ):
            row = by_r[radius]
            assert (v, e) == (row["vobs_kms"], row["e_vobs_kms"])
            speed = np.array([row[z] for z in ("vgas_kms", "vdisk_kms", "vbul_kms")])
            assert abs(b * b - np.dot([1, 0.5, 0.7], speed * abs(speed))) < 1e-6
        maps[name] = dict(
            edges=bounds.tolist(), surface_msun_pc2=surface.tolist(), **obs
        )
    assert len(maps) == 10 and sum(len(v["radius_kpc"]) for v in maps.values()) == 369
    inputs = (
        [leroy.HERE / n for n in ("leroy_table7.dat", "leroy_sample.dat")]
        + [sparc.DATA / n for n in ("table1.dat", "table2.dat")]
        + [enrolled, lensfile, a0file]
    )
    return dict(
        maps=maps,
        lens=raw["mistele_all"]["outer"],
        lens_table_sha256=raw["mistele_table1_sha256"],
        log_mass_edges=[9.0, 10.5, 10.8, 11.1, 11.5],
        a0=a0_value(a0file),
        G=G,
        input_sha256={p.name: sha256(p.read_bytes()).hexdigest() for p in inputs},
    )


def a0_value(path):
    def seek(x):
        if isinstance(x, dict):
            if "a0_m_s2" in x:
                return [x["a0_m_s2"]]
            return [t for v in x.values() for t in seek(v)]
        if isinstance(x, list):
            return [t for v in x for t in seek(v)]
        return []

    (v,) = set(seek(json.loads(path.read_bytes())))
    return v


class Profile:
    def __init__(self, row, a, k, order):
        radii = np.array(row["radius_kpc"])
        b = np.asarray(row["edges"])
        surface = np.array(row["surface_msun_pc2"])
        nodes, w = leggauss(order)
        t = (b[1:, None] + b[:-1, None]) / 2 + np.diff(b)[:, None] * nodes / 2
        m = np.pi * 1e6 * np.diff(b)[:, None] * surface[:, None] * w * t
        self.mass = float(m.sum())
        self.radius = radii
        self.observed = np.array(row["observed_kms"])
        self.error = np.array(row["error_kms"])
        self.baryon = np.array(row["baryons_kms"])
        grid = np.unique(np.r_[0.0, radii, np.arange(0, radii[-1], a / 2)])
        qr, qw = leggauss(4)
        r = (grid[1:, None] + grid[:-1, None]) / 2 + np.diff(grid)[:, None] * qr / 2
        self.volume = 2 * np.pi * np.diff(grid)[:, None] * qw * r * r
        self.J = np.empty(r.size)
        for i in range(0, r.size, 512):
            self.J[i : i + 512] = (
                capture(r.ravel()[i : i + 512], t.ravel(), a, k) @ m.ravel()
            )
        self.J = self.J.reshape(r.shape)
        self.end = np.searchsorted(grid, radii) - 1
        assert self.J.min() >= 0

    def kernel(self, L, m0, deep=False):
        if deep:
            v = np.sqrt(self.J)
        elif m0 == "dilute":
            v = self.J
        elif m0 == "saturated":
            v = np.ones_like(self.J)
        else:
            v = response(0.25 * self.J / m0, L)
        mass = np.cumsum((self.volume * v).sum(1))[self.end]
        return G * mass / self.radius


def calibrate(profile, L, deep=False):
    y = profile.observed**2 - profile.baryon**2
    w = (2 * profile.observed * profile.error) ** -2

    def fit(m0):
        f = profile.kernel(L, m0, deep)
        A = max(0.0, float(sum(w * f * y) / sum(w * f * f)))
        return float(sum(w * (A * f - y) ** 2)), A

    if deep:
        return "rms", *fit("rms")
    grid = np.linspace(-4, 24, 141)
    vals = [fit(10.0**x)[0] for x in grid]
    trials = [("dilute", *fit("dilute")), ("saturated", *fit("saturated"))]
    for i in range(1, len(grid) - 1):
        if vals[i] < vals[i - 1] and vals[i] <= vals[i + 1]:
            f = minimize_scalar(
                lambda x: fit(10.0**x)[0],
                bounds=(grid[i - 1], grid[i + 1]),
                method="bounded",
            )
            m = 10.0**f.x
            trials.append((m, *fit(m)))
    return min(trials, key=lambda v: v[1])


def summary(v, b, e):
    d = v - b
    return dict(
        rings=len(d),
        within_2=int(sum(abs(d) <= 2 * e)),
        median_absolute_kms=float(np.median(abs(d))),
        root_mean_square_kms=float(np.sqrt(np.mean(d * d))),
        median_signed_kms=float(np.median(d)),
    )


def point_lens(r, m, a, L, m0, A):
    def rate(t):
        J = m * min(1.0, a / max(t, 1e-30)) ** 4
        if m0 == "dilute":
            v = J
        elif m0 == "saturated":
            v = 1.0
        else:
            v = float(response(0.25 * J / m0, L))
        return 4 * np.pi * t * t * v

    edges = [
        0.0,
        a,
        *[
            u
            for u in (2 * a, 4 * a, 8 * a, 16 * a, 32 * a, 64 * a, 128 * a)
            if a < u < r
        ],
        r,
    ]
    dark = A * sum(
        quad(rate, x, y, epsabs=1e-8, epsrel=2e-11)[0] for x, y in zip(edges, edges[1:])
    )
    return float(np.sqrt(G * (m + dark) / r)), float(dark)


def extended_total(D, m, a, L, m0, A):
    """Maximize the hit probability at each point for all emitters contained in radius D."""
    c = 0.25 * m / m0
    near = D + a
    stock = near**3 * float(response(c, L)) / 3

    # In the tail put u=a/(r-D). The limit at u=0 is L*c*a^3.
    def integrand(u):
        return (
            a * (D * u + a) ** 2 * (float(response(c * u**4, L)) / u**4 if u else L * c)
        )

    stock += quad(integrand, 0, 1, epsrel=1e-11)[0]
    return 4 * np.pi * A * stock


def stock_envelope(D, m, a, L, m0, A):
    """Integral of the pointwise saturation, long-clock and finite-clock bounds."""
    t = a * (0.25 * m / m0) ** 0.25
    s = np.sqrt(L)
    return (
        4
        * np.pi
        * A
        * (
            D**3 / 3
            + (2 - 2 / (3 * s)) * D**2 * t
            + (2 + np.log(L)) * D * t * t
            + (2 * s - 2 / 3) * t**3
        )
    )


def reach(data, result, a, L, m0, A):
    if not isinstance(m0, float):
        raise ValueError("An interior physical scale is required for the reach test")
    # R=1-E exp(-lambda*T) <= E(T)*lambda with E(T)=L.
    unrestricted = A * L * 0.25 / m0 * (16 * np.pi / 3) * a**3
    a0_native = G * (4 * np.pi * A * a * a) ** 2 * 0.25 / m0 / sparc.KPC_M * 1e6
    for row in result["compact_lenses"]:
        R = row["radius_kpc"]
        M = row["bin_edge_masses"][1]
        v, err, system = row["measured"]
        stock = extended_total(0.0, M, a, L, m0, A)
        row["global_finite_compact_upper_kms"] = float(
            np.sqrt(G * (M + stock) * (1001 / 999) / R)
        )
        row["all_clock_compact_upper_kms"] = float(
            np.sqrt(G * M / R + 4 * np.pi * G * A * a * a * np.sqrt(0.25 * M / m0))
        )
        bounds = {}
        for name, scale, sigma in (
            ("nominal_bin_ceiling", 1.0, 2.0),
            ("doubled_baryons", 2.0, 2.0),
            ("simultaneous_doubled", 2.0, 2.2414027276),
        ):
            mass = scale * M
            needed = (
                R / G * max(0.0, v * v - 2 * v * (sigma * err + system)) * 999 / 1001
            )
            threshold = max(0.0, needed - mass)
            compact = extended_total(0.0, mass, a, L, m0, A)
            size = (
                0.0
                if compact >= threshold
                else brentq(
                    lambda D: extended_total(D, mass, a, L, m0, A) - threshold,
                    0.0,
                    2000.0,
                )
            )
            loose = (
                0.0
                if stock_envelope(0.0, mass, a, L, m0, A) >= threshold
                else brentq(
                    lambda D: stock_envelope(D, mass, a, L, m0, A) - threshold,
                    0.0,
                    2000.0,
                )
            )
            # Put all baryons at the origin for the first term, which can only
            # increase it if a fraction is actually moved into a diffuse component.
            fraction = max(0.0, (threshold - compact) / (unrestricted * mass))
            bounds[name] = dict(
                minimum_total_mass_msun=needed,
                compact_total_mass_msun=mass + compact,
                minimum_support_radius_kpc=size,
                analytic_support_lower_kpc=loose,
                minimum_noncentral_fraction=fraction,
            )
        row["extent_bounds"] = bounds
    result["derived_deep_a0_m_s2"] = float(a0_native)
    result["absolute_additional_to_baryonic_ceiling_any_placement"] = float(
        unrestricted
    )


def run(data):
    outputs = {}
    for a, k, L, deep in (
        (0.8, 4, 23, False),
        (0.4, 4, 23, False),
        (1.6, 4, 23, False),
        (0.8, 4, 3, False),
        (0.8, 4, 92, False),
        (0.8, 2, 23, False),
        (0.8, 1, 23, False),
        (0.8, 4, 23, True),
    ):
        profiles = {n: Profile(v, a, k, 12) for n, v in data["maps"].items()}
        m0, loss, A = calibrate(profiles[CAL], L, deep)
        held = []
        per = {}
        for n, P in profiles.items():
            speed = np.sqrt(P.baryon**2 + A * P.kernel(L, m0, deep))
            per[n] = dict(
                summary=summary(speed, P.observed, P.error),
                predicted=speed.tolist(),
                mapped_mass_msun=P.mass,
            )
            if n != CAL:
                held.append(np.array([speed, P.observed, P.error, P.baryon]))
        v, b, e, bary = np.hstack(held)
        tag = f"a{a}/v{k}/L{L}/" + ("rms" if deep else "finite")
        result = dict(
            receiver_kpc=a,
            visits=k,
            L=L,
            deep=deep,
            emitter_mass_msun=m0,
            density_coefficient=A,
            calibration_score=loss,
            calibrator=CAL,
            by_galaxy=per,
            held=summary(v, b, e),
            ordinary_only=summary(bary, b, e),
        )
        if (a, k, L, deep) == (0.8, 4, 23, False):
            quality = []
            for n, P in profiles.items():
                finer = Profile(data["maps"][n], a, k, 24)
                vv = np.sqrt(P.baryon**2 + A * finer.kernel(L, m0))
                quality.append(float(np.max(abs(vv - np.array(per[n]["predicted"])))))
            result["max_speed_quadrature_change_kms"] = max(quality)
            R = data["lens"]["radius_kpc"]
            result["compact_lenses"] = []
            for i, (v0, err, syst) in enumerate(data["lens"]["v_stat_syst_kms"]):
                ends = [10.0**x for x in data["log_mass_edges"][i : i + 2]]
                ranges = [point_lens(R, M, a, L, m0, A)[0] for M in ends]
                deep_speed = [
                    float(
                        np.sqrt(
                            G * M / R + np.sqrt(G * M * data["a0"] * sparc.KPC_M / 1e6)
                        )
                    )
                    for M in ends
                ]
                result["compact_lenses"].append(
                    dict(
                        radius_kpc=R,
                        measured=[v0, err, syst],
                        bin_edge_masses=ends,
                        finite_speed_range=ranges,
                        deep_compact_speed_range=deep_speed,
                    )
                )
            reach(data, result, a, L, m0, A)
        outputs[tag] = result
    return outputs


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    inputs = load()
    j = run(inputs)
    from .. import transport

    for name, val in (("maps.json", inputs), ("galaxies.json", j)):
        path = HERE / name
        if a.write:
            path.write_text(json.dumps(val, separators=(",", ":")) + "\n")
        else:
            transport.source.exterior_reader.check_archive(
                val, json.loads(path.read_bytes())
            )
    for k, v in j.items():
        print(k, v["emitter_mass_msun"], v["density_coefficient"], v["held"])
