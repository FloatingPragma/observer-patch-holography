"""Read two output differences per pair and predict a withheld exchange echo."""

import json
from fractions import Fraction
from itertools import combinations, product
from math import exp, sqrt

import numpy as np

from . import joint_audit, light_check
from .registration import HERE, digest

RAW = "light_coherence_signs"
PIN = "3ff4c37dfe1cb680dd9a4013ac7d25010c6b0535a9f11d38179526549b3cafeb"
N = 2**56
SITES = "PKVWXHYZT"
ENTRY = 3e-8
OFF = 4.25e-8


def source(name):
    return json.loads((HERE / (name + ".json")).read_bytes())


def inputs():
    raw, table, blind, check = map(
        source, (RAW, "light_table", "light_blind", "light_check")
    )
    assert digest(HERE / (RAW + ".json")) == PIN
    assert raw["input_sha256"] == table["input"] == digest(HERE / "light_blind.json")
    assert (
        raw["manifest_sha256"] == table["manifest_sha256"] == check["manifest_sha256"]
    )
    assert raw["chart_sha256"] == check["digests"]["phase_chart"]
    assert raw["sites"] == SITES and raw["trials"] == N and raw["eyes"] == ["WZ", "XT"]
    assert set(raw["pairs"]) == {"".join(p) for p in combinations(SITES, 2)}
    for lab in "PW":
        assert [sorted(g) for g in raw["visits"]] == check["opened"][lab]["visits"]
    assert light_check.cap() < 6e-9
    assert (
        np.max(
            abs(
                np.array(raw["changes"])
                - [float(Fraction(check["last_change"][t])) for t in raw["eyes"]]
            )
        )
        < 1e-14
    )
    # Across all new bins, two-sided concentration of each frequency.
    nbin = 36 * 5 * 2 * 2 * 4 * 3 + 2 * 2 * 2 * 4 * 9
    assert 2 * nbin * exp(-2 * N * (2e-8) ** 2) < 1e-18
    assert 2e-8 + 2e-9 + 2 * 3e-9 < ENTRY and sqrt(2) * ENTRY < OFF
    return raw, table, blind


def bins(data, cols=3):
    a = np.asarray(data)
    assert a.shape == (2, 2, 4, cols) and a.min() >= 0
    assert (a.sum(axis=(1, 2, 3)) == N).all()
    return a / N


def difference(q):
    return q[..., 0] - q[..., 1]


def matrices(raw, table, blind, home):
    # Reuse N.109's joint table on its final cut. The two calibrated
    # differences add the real and imaginary parts of a single entry.
    order = [blind["opened"][home].index(i) for i in SITES]
    d = table["surveys"][home]
    diag = np.array(d["joint"][-1])[order].transpose(1, 2, 3, 0)
    c = diag[..., None] * np.eye(9, dtype=complex)
    err = {key: 0 for key in ("open", "spare", "scramble", "port_sum")}
    for (a, b), data in raw["pairs"].items():
        i, j = map(SITES.index, (a, b))
        r = {k: bins(v) for k, v in data.items()}
        c[..., i, j] = (difference(r["quarter"]) - 1j * difference(r["zero"])) / 2
        c[..., j, i] = c[..., i, j].conj()
        spare = -c[..., i, j].imag - sqrt(3) * c[..., i, j].real
        err["spare"] = max(err["spare"], abs(spare - difference(r["spare"])).max())
        err["scramble"] = max(err["scramble"], abs(difference(r["scramble"])).max())
        err["open"] = max(
            err["open"], abs(diag[..., [i, j]] - r["open"][..., :2]).max()
        )
        for v in r.values():
            err["port_sum"] = max(
                err["port_sum"],
                abs(v[..., :2].sum(axis=-1) - diag[..., i] - diag[..., j]).max(),
            )
    assert err["spare"] < (3 + sqrt(3)) * ENTRY
    assert err["scramble"] < 2 * ENTRY
    assert err["open"] < d["radius"] + ENTRY and err["port_sum"] < 2 * (
        d["radius"] + ENTRY
    )
    radius = d["radius"] + 8 * OFF
    # Additional support witnesses using only the old diagonal data.
    i, j = np.triu_indices(9, 1)
    high = diag + d["radius"]
    val = np.maximum(abs(c[..., i, j]) - OFF, 0)
    ratios = 1 + 2 * (val / np.sqrt(high[..., i] * high[..., j])).sum(axis=-1) / 9
    summed = high.sum(axis=(1, 2))
    val = np.maximum(abs(c[..., i, j].sum(axis=(1, 2))) - 8 * OFF, 0)
    totals = 1 + 2 * (val / np.sqrt(summed[:, i] * summed[:, j])).sum(axis=-1) / 9
    assert min(totals) > 8.61
    if home == "W":
        assert ratios.min() > 8.002
    lowest = float(np.linalg.eigvalsh(c).min())
    assert lowest >= -radius
    return c, {
        "errors": err,
        "witness_lower_by_cell": ratios.tolist(),
        "witness_after_discard": totals.tolist(),
        "minimum_eigenvalue": lowest,
        "operator_radius": radius,
        "bounded_score_radius": 72 * radius,
    }


def echo_order(visits):
    # Independently compute the forward exchange-only evolution. Its
    # adjoint is the reserved comparison, with neither shear inverted.
    v = np.eye(9, dtype=complex)
    for group in visits:
        for a, b in group:
            i, j = SITES.index(a), SITES.index(b)
            x, y = v[i].copy(), v[j].copy()
            v[i] = ((1 - 1j) * x + (1 + 1j) * y) / 2
            v[j] = ((1 + 1j) * x + (1 - 1j) * y) / 2
    assert np.max(abs(v.conj().T @ v - np.eye(9))) < 1e-14
    return v.conj().T


def predict(c, visits):
    u = echo_order(visits)
    return np.einsum("la,...ab,lb->...l", u.conj(), c, u).real


def echoes(raw, c, cert):
    result = {}
    for key, m in [("echo", c), ("dephased_echo", c * np.eye(9))]:
        pred = predict(m, raw["visits"])
        expected = pred.sum(axis=(1, 2))
        observed = bins(raw[key], 9)
        actual = observed.sum(axis=(1, 2))
        e = float(abs(observed - pred).max())
        assert e < cert["operator_radius"] + 6e-8
        result[key] = {
            "forecast_P": expected[:, 0].tolist(),
            "observed": actual.tolist(),
            "worst_bin": e,
        }
    assert min(result["echo"]["forecast_P"]) - 8 * cert["operator_radius"] > 0.9668
    assert (
        max(result["dephased_echo"]["forecast_P"]) + 8 * cert["operator_radius"]
        < 0.2871
    )
    return result


def audit_pair(survey, visits, pair, change):
    # Independent forward shear and ordered Weyl product, with Gaussian
    # rules fitted to simplex moments instead of the Bessel quadrature.
    _, edges, modes, means, shifts = survey
    eyes = [edges.index(e) for e in ["WZ", "XT"]]

    def one(t):
        paths = ["P"]
        for group in visits:
            prior = paths
            paths = []
            for path in prior:
                a = path[-1]
                paths.extend(
                    [path + a] + [path + e.replace(a, "") for e in group if a in e]
                )
        (route,) = [p for p in paths if p[-1] == t]
        opts = []
        drives = []
        phase = []
        active = 0
        for n, group in enumerate(visits):
            a, b = route[n : n + 2]
            (y,) = [e.replace(a, "") for e in group if a in e] or [a]
            if y == a:
                opts.append(([0], [1]))
            else:
                opts.append(joint_audit.simplex(a != b))
                active += 1
            for k in (a, y):
                jump = shifts[k] - shifts["P"]
                drives.append(-2j * joint_audit.CHI * jump @ modes[n])
                phase.append(-joint_audit.CHI * jump @ (jump + 2 * means["P"][n]))
        frac = np.array(list(product(*(row[0] for row in opts))))
        lines = np.stack([1 - frac, frac], axis=-1).reshape(len(frac), -1)
        amp = np.prod(
            np.array(list(product(*(row[1] for row in opts)))), axis=1
        ).astype(complex)
        amp *= np.exp(1j * (lines @ phase - joint_audit.G * active))
        return np.array(drives), lines, amp, active

    left, right = pair
    x, l, p, a = one(left)
    y, r, q, b = one(right)
    y = y[::-1]
    r = r[:, ::-1]
    front = (shifts[left] - shifts["P"])[eyes]
    back = (shifts[right] - shifts["P"])[eyes]
    mean = means["P"][-1, eyes]
    angles = np.array(list(product((-1, 0, 1), repeat=2))) / 8
    gram = np.vstack([-x, 1j * angles @ modes[-1, eyes], y])
    gram = gram.conj() @ gram.T
    half = -np.triu(gram, 1) - np.diag(np.diag(gram) / 2)
    # One choice of lens per word between the two histories.
    z = half[:10, -10:]
    mid = slice(10, -10)
    a0 = np.sum((l @ half[:10, :10]) * l, axis=1)
    b0 = np.sum((r @ half[-10:, -10:]) * r, axis=1)
    lc = p.conj()[:, None] * np.exp(a0[:, None] + l @ half[:10, mid])
    rc = q[:, None] * np.exp(b0[:, None] + r @ half[mid, -10:].T)
    out = np.zeros(9, complex)
    for start in range(0, len(l), 64):
        ix = slice(start, start + 64)
        out += np.sum(lc[ix] * (np.exp(l[ix] @ z @ r.T) @ rc), axis=0)
    out *= np.exp(1j * angles @ mean + np.diag(half)[mid])
    out = out.reshape(3, 3)
    result = np.empty((2, 2, 4), complex)
    for idx, eta in enumerate([1, -1j]):
        for d in (0, 1):
            for k, sign in enumerate(product((1, -1), repeat=2)):
                # Each local sign contributes a Laurent trinomial.
                coeff = np.array(
                    [
                        np.conj(eta)
                        * np.array(sign)
                        * np.exp(-1j * (front + d * change) / 8),
                        1 + np.exp(1j * (back - front) / 8),
                        eta * np.array(sign) * np.exp(1j * (back + d * change) / 8),
                    ]
                )
                result[idx, d, k] = coeff[:, 0] @ out @ coeff[:, 1] / 32
    return result, a - b


def independent(raw, c):
    source_data = source("light_capture")
    site, _ = source_data["source"]
    k, l, m = source_data["guards"]
    survey = joint_audit.survey([(k, site), (l, site), (m, l), (l, site)])
    phase = source("phase_chart")
    motion = light_check.advance(
        phase["support"], source("compass_source")["names"], source_data["source"]
    )
    assert all(w == 0 for q in motion[:3] for w in q.values())
    change = np.array([float(motion[-1][e]) for e in raw["eyes"]])
    visits = source("joint_passage")
    visits = visits["opened"][visits["registered"]]
    results = {}
    for pair in raw["pairs"]:
        e, a = audit_pair(survey, visits, pair, change)
        x, y = map(SITES.index, pair)
        seen = c[..., x, y]
        error = float(abs(seen - e).max())
        omitted = float(abs(seen - e * np.exp(-1j * joint_audit.G * a)).max())
        assert error < OFF + 1e-9
        results[pair] = {"error": error, "dropping_endpoint_phase": omitted}
    return results


def witness(raw, c):
    """Normalized l1 inequality allowing the supports to change on each term."""
    open_diag = []
    for s in SITES:
        pair = s + "T" if s != "T" else "PT"
        open_diag.append(bins(raw["pairs"][pair]["open"])[..., int(s == "T")])
    d = np.stack(open_diag, axis=-1)
    assert d.min() > ENTRY
    i, j = np.triu_indices(9, 1)
    v = np.maximum(abs(c[..., i, j]) - OFF, 0)
    upper = np.sqrt((d[..., i] + ENTRY) * (d[..., j] + ENTRY))
    lower = 1 + 2 * (v / upper).sum(axis=-1) / 9
    assert lower.min() > 8.296 and lower.max() < 9
    summed = c.sum(axis=(1, 2))
    u = d.sum(axis=(1, 2)) + 8 * ENTRY
    unconditional = (
        1
        + 2
        * (
            np.maximum(abs(summed[..., i, j]) - 8 * OFF, 0) / np.sqrt(u[:, i] * u[:, j])
        ).sum(axis=-1)
        / 9
    )
    assert min(unconditional) > 8.618
    return {
        "open_diagonal": d.tolist(),
        "lower_bounds": lower.tolist(),
        "after_discarding_both_signs_and_source": unconditional.tolist(),
        "bounded_score_radius_open": 72 * (ENTRY + 8 * OFF),
    }


def make():
    raw, table, blind = inputs()
    result = {}
    matrices_by_home = []
    for home in "PW":
        c, cert = matrices(raw, table, blind, home)
        cert["echo"] = echoes(raw, c, cert)
        result[home] = cert
        matrices_by_home.append(c)
    c = matrices_by_home[0]
    i, j = np.triu_indices(9, 1)
    values = c[..., i, j]
    total = values.sum(axis=(1, 2))
    s, t = SITES.index("K"), SITES.index("Z")
    z = c[..., s, t].sum(axis=(1, 2))
    assert float(abs(total).min()) > 8 * OFF and float(abs(values).min()) > OFF
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "counts_sha256": PIN,
        "table_sha256": digest(HERE / "light_table.json"),
        "sites": SITES,
        "pairs": ["".join(p) for p in combinations(SITES, 2)],
        "pair_order": ["cos_sin", "unchanged_changed", "++,+-,-+,--", "pair"],
        "complex_radius": OFF,
        "min_modulus_over_all_cells": float(abs(values).min()),
        "min_modulus_after_sum": float(abs(total).min()),
        "example_KZ": [[float(w.real), float(w.imag)] for w in z],
        "witness": witness(raw, c),
        "original_diagonals": result,
        "independent": independent(raw, c),
        "pair_real": values.real.tolist(),
        "pair_imag": values.imag.tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":"), allow_nan=False))
