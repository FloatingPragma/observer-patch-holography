"""Fresh terminal records on the released packet. No source drive after count zero."""

import argparse
import json
from math import cosh, exp, sinh, sqrt, tanh
from pathlib import Path

import numpy as np
from scipy.special import i0, j0, roots_laguerre
from scipy.stats import beta

from .receivers import Paths, norm as norm2
from .launch import H, PIN, SLICE, aperture, complete, require

HERE = Path(__file__).parent
TIMES = (*range(152), 256, 1024)
HELD = (0, 13, 150, 151, 256, 1024)
SEED = 2026121204
SHOTS = 2**28
WEIGHT = 2 * (4 * exp(-0.5) - 1)
Y, W = roots_laguerre(32)
# At most 67 sources, 6 times, 7 settings, two tails each.
TAIL = 0.01 / (67 * 6 * 7 * 2)


def one(s, overlap):
    """One in a selected receive mode, arbitrarily many elsewhere."""
    return s * overlap * cosh(s * (1 - overlap)) / sinh(s)


def fringe(s, overlap):
    """Integrate the angle-averaged Weyl reading directly from the two paths."""
    z = 2 * np.sqrt(Y * s * overlap)
    r = exp(-2 * s)
    return float((W * (1 - Y)) @ (j0(z) - r * i0(z)) / (1 - r))


def gf(s, tag, z):
    """Probability generating function of all incident quanta."""
    if tag == "odd":
        return sinh(s * z) / sinh(s)
    if tag == "even":
        return cosh(s * z) / cosh(s)
    if tag == "marked":
        return exp(s * (z - 1))
    if tag == "matched":
        return exp((s / tanh(s)) * (z - 1))
    if tag == "dark":
        return 1.0
    raise ValueError(tag)


def splitter(s, tag="odd", efficiency=1.0):
    g0 = gf(s, tag, 1 - efficiency)
    side = gf(s, tag, 1 - efficiency / 2) - g0
    return np.array([g0, side, side, 1 - g0 - 2 * side])


def coherent_ports(mean):
    dark = exp(-mean / 2)
    return [dark**2, dark * (1 - dark), dark * (1 - dark), (1 - dark) ** 2]


def lower(n, k):
    return beta.ppf(TAIL, k, n + 1 - k) if k else 0.0


def upper(n, k):
    return 1 - lower(n, n - k)


def rounded(x):
    return round(float(x), 10)


def banks(rng, paths, settings):
    """Analytic marginalization of a fresh meter draw before binomial sampling."""
    hits = int(rng.binomial(SHOTS, paths.z / 4))
    port = paths.ports()
    counts = rng.multinomial(hits, port)
    # Lower bound uses unconditional probabilities within the heralded ensemble.
    total = max(0.0, 1 - upper(hits, int(counts[0])) - 2 * upper(hits, int(counts[-1])))
    signed = []
    for detector in settings:
        signed_mean = paths.laguerre(detector)
        fresh = int(rng.binomial(SHOTS, paths.z / 4))
        n = int(rng.binomial(fresh, (1 + signed_mean / WEIGHT) / 2))
        lo = max(0.0, WEIGHT * (2 * lower(fresh, n) - 1))
        hi = min(1.0, WEIGHT * (2 * upper(fresh, n) - 1))
        signed.append([n, rounded(lo), rounded(hi), fresh])
    return dict(
        heralds=hits,
        split=counts.tolist(),
        one_min=rounded(total),
        quadratures=signed,
        joint_min=rounded(max(0.0, total + signed[0][1] - 1)),
    )


def one_kick(field, d):
    """Keep the magnetic kick but omit its electric return once."""
    s = float(np.vdot(d, d).real)
    g = H * field.k / (2 * field.nu)
    mu, b = 1 - 1j * g, -1j * g
    squeeze = np.prod(1 / abs(mu))
    vacuum = squeeze * exp(-s - float(np.real(np.sum((b / mu).conj() * d**2))))
    exact = vacuum * 2 * np.sum(abs(d / mu) ** 2) / (-np.expm1(-2 * s))
    ceiling = squeeze * exp(s) * s / sinh(s)
    require(0 < exact <= ceiling, "missing return")
    return [rounded(exact), rounded(ceiling)]


def read(field, case, rng):
    face, station, route, d, e, flux, extra, mid = case
    # Three-face replication uses the old matched origin. Complete sphere
    # runs directly on the unequal coherent arms with zero radiative reference.
    origin = mid if extra else np.zeros_like(mid)
    source = Paths(origin + d, origin - d)
    ports = source.ports()
    g = H * field.k / (2 * field.nu)
    if not extra:
        np.testing.assert_allclose(source.kick(g), one_kick(field, d)[0], atol=1e-9)
    s = float(np.vdot(d, d).real)
    require(s > 0, "empty herald")
    f = d / sqrt(s)
    ids = [field.edges.index(tuple(sorted(edge))) for edge in route]
    outside = [i for i in range(len(field.edges)) if i not in ids]
    # A fixed launch seam and the first seam without an owner on this rim.
    away = next(
        i
        for i in outside
        if np.any(field.c[i]) and set(field.edges[i]).isdisjoint(dict(route))
    )
    norm = np.linalg.norm(field.field, axis=1, keepdims=True)
    readouts = field.field / np.where(norm > 0, norm, 1)
    profile = []
    held = {}
    for t in range(max(TIMES) + 1):
        if t in TIMES:
            wave = f * field.phase**t
            np.testing.assert_allclose(
                2 * sqrt(s) * field.field @ wave.real, e, atol=2e-10
            )
            # E is stored once per reciprocal pair in the shared orientation.
            np.testing.assert_allclose(np.linalg.norm(wave), 1, atol=5e-12)
            home = abs(np.vdot(f, wave)) ** 2
            reverse = abs(np.vdot(f * field.phase ** (-t), wave)) ** 2
            x = abs(readouts @ wave) ** 2
            # Positive position frame obtained by whitening the free oscillators.
            w = abs((field.u / np.sqrt(field.k)) @ wave) ** 2
            np.testing.assert_allclose(w.sum(), 1.0, atol=1e-11)
            rim = w[ids].sum()
            profile.append([home, reverse, rim, x[ids[0]], x[away]])
            if t in HELD:
                q = field.u.T @ e / field.k
                p = field.v.T @ (flux / np.sqrt(field.area))
                pred = ((field.nu - 0.5j * H * field.k) * q + 1j * p) / np.sqrt(
                    36 * field.nu
                )
                template = pred / np.linalg.norm(pred)
                np.testing.assert_allclose(template, wave, atol=2e-10)
                paths = Paths(source.a * field.phase**t, source.b * field.phase**t)
                settings = [
                    template,
                    f,
                    f * field.phase ** (-t),
                    readouts[ids[0]],
                    readouts[away],
                ]
                held[t] = banks(rng, paths, settings)
                held[t]["exact_template"] = rounded(
                    abs(np.vdot(template, paths.single)) ** 2
                )
                held[t]["overlaps"] = list(map(rounded, profile[-1]))
                held[t]["signed_arm_difference"] = [
                    rounded(2 * e[i]) for i in (ids[0], away)
                ]
        flux = flux - H * (field.c.T @ e)
        e = e + H * (field.c @ (flux / field.area))
    profile = np.array(profile)
    require(np.max(profile) <= 1 + 1e-10, "overlap")
    return dict(
        face=face,
        station=station,
        rim_owners=list(dict(route)),
        spectators=extra,
        meters=[list(field.edges[i]) for i in (ids[0], away)],
        s=rounded(s),
        herald=rounded(-np.expm1(-2 * s) / 2),
        one=rounded(norm2(source.single)),
        centered_one=rounded(s / sinh(s)),
        common_route_norm_squared=rounded(norm2(mid)),
        split_min=rounded(1 - ports[0] - 2 * ports[-1]),
        omitted_return=rounded(source.kick(g)),
        centered_omission=one_kick(field, d),
        minimum_overlaps=list(map(rounded, profile.min(axis=0))),
        maximum_overlaps=list(map(rounded, profile.max(axis=0))),
        splitter_controls={
            tag: list(
                map(
                    rounded,
                    source.ports(setting=tag)
                    if tag in ("even", "marked")
                    else splitter(s, "dark")
                    if tag == "dark"
                    else coherent_ports(source.mean()),
                )
            )
            for tag in ("even", "dark", "matched", "marked")
        },
        half_loss=list(map(rounded, source.ports(eta=0.5))),
        banks=held,
    )


def experiment():
    f, cases = complete()
    g, earlier = aperture()
    require(len(cases) == 66, "unexpected number of sources")
    rng = np.random.default_rng(SEED)
    return dict(
        catalogue=PIN,
        aperture_manifest=SLICE,
        seed=SEED,
        times=TIMES,
        launches_per_bank=SHOTS,
        one_sided_tail=TAIL,
        level1=[read(f, c, rng) for c in cases],
        level202=read(g, earlier, rng),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    path = HERE / "readings.json"
    data = experiment()
    if parser.parse_args().write:
        path.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    else:
        require(
            json.loads(path.read_text()) == json.loads(json.dumps(data)),
            "changed readings",
        )
    for domain in (data["level1"], [data["level202"]]):
        print(len(domain), "sources")
        for key in ("herald", "one", "split_min"):
            print(key, min(x[key] for x in domain), max(x[key] for x in domain))
        for t in HELD:
            b = [x["banks"][t] for x in domain]
            o = np.array([r["overlaps"] for r in b])
            print(
                t,
                min(r["joint_min"] for r in b),
                o.min(axis=0).round(4),
                o.max(axis=0).round(4),
            )
