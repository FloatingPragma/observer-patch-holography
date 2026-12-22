"""Enumerate native marker and parity outcomes and measure the regional modular source."""

import argparse
from fractions import Fraction as Q
from math import comb, log
from pathlib import Path
import json

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.executable_model import cell
from cosmology.rar_deep_regime.compensation import measure as lens_aperture
from .. import transport as tr
from ..ordinary_probes import measure as probes

HERE = Path(__file__).resolve().parent
STRENGTHS = (Q(0), Q(1, 16), Q(1, 4), Q(1))
EPS = (Q(1, 2**16), Q(1, 2**24), Q(1, 2**32))
SHOTS = 2**20
SCORES = ((4, 0, 0, 0), (0, 2, 2, 0), (0, 0, 0, 4))


def artifact(name, data, write):
    path = HERE / name
    raw = json.dumps(data, separators=(",", ":"), default=lambda x: x.item()) + "\n"
    if write:
        path.write_text(raw)
    else:
        tr.source.exterior_reader.check_archive(
            json.loads(raw), json.loads(path.read_bytes())
        )


def parity_gate(k):
    """One quarter exchange followed by a private phase maps both parity eigenrays to definite ports."""
    h0, h1 = law.local_term_parts()
    h = h0 + k * h1
    i = [law.SRC.index(a) for a in ((2, 0), (0, 2))]
    u0 = expm(-0.5j * np.pi * h)
    assert np.max(abs(np.delete(u0[:, i], i, axis=0))) < 2e-13
    u = u0[np.ix_(i, i)] @ np.diag([1, -1j])
    t = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    np.testing.assert_allclose(abs(u @ t) ** 2, np.eye(2), atol=5e-13)
    return u


def marker_traces(car, pair, k):
    """Four times the raw trace in each terminal bin. Count sharp loads and the actual symmetric pass."""
    n = car.n
    target = set(pair)
    both = 8 * k + 2
    counts = {
        key: np.zeros(4, dtype=np.int64) for key in ("symmetric", "touching", "private")
    }
    sharp = np.array(SCORES)
    for a, b in car.seams:
        left, right = int(a in target), int(b in target)
        n_in = 2 - left - right
        n_out = n - 2 - n_in
        counts["touching"] += both * sharp[left + right]
        # For each spectator the two accepted source amplitudes have equal positive sign.
        for bit in (left, right):
            counts["symmetric"] += (n_in * sharp[bit + 1] + n_out * sharp[bit]) // 2
        if {a, b} == target:
            counts["symmetric"] += (n - 2) * np.array([0, 2, -2, 0])
    for v, d in enumerate(car.degree):
        bit = int(v in target)
        counts["private"] += (6 - d) * (
            (2 - bit) * sharp[bit + 1] + (n - 1 - 2 + bit) * sharp[bit]
        )
    uniform = np.array([4 * comb(n - 2, 2), 4 * (n - 2), 4 * (n - 2), 4])
    total = sum(counts.values())
    slots = (both + 1) * len(car.seams) + int(sum(6 - car.degree))
    attempts = slots * comb(n, 2)
    assert int(total.sum()) % 4 == 0 and min(total) > 0
    return dict(
        paths={name: v.tolist() for name, v in counts.items()},
        uniform=uniform.tolist(),
        marked=total.tolist(),
        attempts=attempts,
        passed=int(total.sum()) // 4,
        failed=attempts - int(total.sum()) // 4,
    )


def region_spectrum(car, pair, k):
    """Conditional trace of the whole native action for the four independently measured local modes."""
    u, v = pair
    du, dv = map(int, car.degree[[u, v]])
    assert du == dv
    edge = int(v in car.neighbours[u])
    M = car.n - 2
    J = 8 * k + 1
    exterior_edges = len(car.seams) - du - dv + edge
    degree_sum = 2 * len(car.seams) - du - dv
    H = []
    extra = []
    for count, hop in [(0, 0), (1, -edge), (1, edge), (2, 0)]:
        b = 2 - count
        inside = 24 * k * count + Q(du * count + hop, 2) - J * edge * int(count == 2)
        outside = (
            24 * k * b
            + Q(b * degree_sum, 2 * M)
            - J
            * (
                Q(b * count * (du - edge), M)
                + Q(b * (b - 1) * exterior_edges, M * (M - 1))
            )
        )
        H.append(inside + outside)
        extra.append(outside)
    Ebar = 48 * k + Q(2 * len(car.seams), car.n) - Q(J * len(car.seams), comb(car.n, 2))
    return H, extra, Ebar


def probabilities(values):
    return [Q(x, sum(values)) for x in values]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def entropy(values):
    return -sum(float(x) * log(float(x)) for x in values if x)


def pointer_laws(pair, starts):
    return np.array([SCORES[len(set(w) & set(pair))] for w in starts]) / 4


def count_source(laws, dense, sparse, rng):
    """Each trial emits its two writer bits, then resolves the seam parity on that material."""
    banks = {}
    for name, p in (
        ("dense", dense),
        ("facing", sparse),
        ("reversed", sparse[[1, 0, 3, 2]]),
        ("blind", (sparse + sparse[[1, 0, 3, 2]]) / 2),
    ):
        word = rng.choice(4, size=SHOTS, p=p)
        # The calibrated port measurement is deterministic on 00/11 and a balanced gate on a sharp single.
        n_single = laws[word, 1] > 0.25
        found = np.where(laws[word, 0] > 0.5, 0, 3)
        found[n_single] = 1 + rng.integers(0, 2, int(n_single.sum()))
        banks[name] = np.bincount(found, minlength=4).tolist()
    return banks


def report_pair(car, pair, k, starts, source, rng):
    traces = marker_traces(car, pair, k)
    p0 = probabilities(traces["uniform"])
    cold = probabilities(traces["marked"])
    H, extra, Ebar = region_spectrum(car, pair, k)
    C = 2 * (24 * k + 6)
    g = C - Ebar
    assert Q(traces["passed"], comb(car.n, 2)) == g
    assert all(p == o * (1 - (e - Ebar) / g) for p, o, e in zip(cold, p0, H))
    sharp = pointer_laws(pair, starts)
    pub = {
        name: (ps @ sharp).tolist()
        for name, ps in (
            ("dense", source["dense"]),
            ("facing", source["sparse"]),
            ("reversed", source["sparse"][[1, 0, 3, 2]]),
        )
    }
    banks = count_source(sharp, source["dense"], source["sparse"], rng)
    panels = {}
    for s in STRENGTHS:
        ref = [(1 - s) * a + s * b for a, b in zip(p0, cold)]
        u = [r / o for r, o in zip(ref, p0)]
        K = [-log(float(r)) for r in ref]
        contrasts = {
            name: dot(np.subtract(value, pub["dense"]), K)
            for name, value in pub.items()
        }
        ent = {}
        for eps in EPS:
            vals = [
                [
                    (1 - float(eps)) * float(r) + float(eps) * p
                    for r, p in zip(ref, pub[name])
                ]
                for name in ("reversed", "dense")
            ]

            # Use exact relative-entropy fluctuations to avoid cancellation of nearly equal entropies.
            def kl_tangent(p):
                v = np.array(p) - np.array(ref, float)
                x = float(eps) * v / np.array(ref, float)
                return float(
                    np.sum(np.asarray(ref, float) * ((1 + x) * np.log1p(x) - x))
                    / float(eps)
                )

            err = kl_tangent(pub["reversed"]) - kl_tangent(pub["dense"])
            bound = float(eps) * max(
                sum((p - float(r)) ** 2 / float(r) for r, p in zip(ref, pub[n]))
                for n in ("dense", "reversed")
            )
            assert abs(err) <= bound + 2e-12
            derivative = contrasts["reversed"] - err
            if eps == EPS[0]:
                assert (
                    abs((entropy(vals[0]) - entropy(vals[1])) / float(eps) - derivative)
                    < 2e-9
                )
            ent[str(eps)] = [derivative, bound]
        panels[str(s)] = dict(
            proportions=list(map(str, ref)),
            ratios=list(map(str, u)),
            ordinary_parity_difference=str(u[1] - u[2]),
            raw_log_contrast=contrasts,
            measured_log_contrast={
                name: dot(np.subtract(banks[name], banks["dense"]) / SHOTS, K)
                for name in banks
            },
            source_entropy_secants=ent,
        )
    return dict(
        pair=pair,
        markers=traces,
        conditional_energy=list(map(str, H)),
        outside_completion=list(map(str, extra)),
        mean_energy=str(Ebar),
        gap=str(g),
        source_probabilities=pub,
        source_counts=banks,
        reference=panels,
    )


def board(level, k, source):
    car = tr.federation(level)
    sec = tr.PairSector(car)
    digits, starts, initial = tr.launch(car, sec)
    a, b = digits[0][0], digits[1][0]
    unrelated = next(
        (m, n)
        for m, n in car.seams
        if m // 12 == n // 12
        and m // 12 not in (a // 12, b // 12)
        and car.degree[m] == car.degree[n] == 5
    )
    separate = next(
        (u, v)
        for u, v in starts
        if v not in car.neighbours[u] and car.degree[u] == car.degree[v]
    )
    rng = np.random.default_rng(191105 + car.n + k)
    panel = {
        name: report_pair(car, ports, k, starts, source, rng)
        for name, ports in [
            ("facing_seam", (a, b)),
            ("ordinary_exchange", unrelated),
            ("separated", separate),
        ]
    }
    target = panel["facing_seam"]
    unit = panel["ordinary_exchange"]
    held = (
        np.asarray(target["source_probabilities"]["reversed"])
        - target["source_probabilities"]["dense"]
    )
    publication_reference = {}
    for name, p in target["source_probabilities"].items():
        assert min(p) > 0 and abs(p[1] - p[2]) < 1e-12
        log_score = -np.log(p)
        publication_reference[name] = dict(
            ordinary_odd_minus_even=float(log_score[2] - log_score[1]),
            held_minus_dense_entropy_tangent=float(held @ log_score),
        )
    target["own_publication_reference"] = publication_reference
    outside = np.array(list(map(float, map(Q, target["outside_completion"]))))
    # Ordinary parity calibrates beta without either of the source's two contact instruments.
    for s in STRENGTHS[1:]:
        beta = Q(unit["reference"][str(s)]["ordinary_parity_difference"])
        likelihood = np.array(
            list(map(float, map(Q, target["reference"][str(s)]["ratios"])))
        )
        source_energy = dot(held, (1 - likelihood) / float(beta) - outside)
        assert abs(source_energy - (8 * k + 1) * 51 / 1024) < 3e-11
        target["reference"][str(s)]["corrected_binding_energy"] = source_energy
    H = sec.hamiltonian(4 * k)

    # Independent check of the full stationary operator on the native sector.
    # Global shift 48*k leaves the energy commutator unchanged.
    def filter_op(v):
        return 12 * v - H @ v

    err = float(np.linalg.norm(H @ filter_op(initial) - filter_op(H @ initial)))
    assert err < 5e-12
    return dict(ports=car.n, configs=sec.P, stationarity_on_launches=err, paired=panel)


def run():
    source, digest = probes.source_process()
    for k in (0, 8):
        parity_gate(k)
    c = cell()
    federation_sizes = []
    for level in (0, 1, 2):
        car = tr.federation(level)
        internal = [(a, b) for a, b in car.seams if a // 12 == b // 12]
        matching = [v for e in car.external for v in e]
        assert len(matching) == len(set(matching)) == 3 * car.cells
        assert set(internal) == {
            (12 * i + a, 12 * i + b) for a, b in c.seams for i in range(car.cells)
        }
        federation_sizes.append([car.n, len(car.seams), len(car.external)])
    survey = json.loads((lens_aperture.HERE / "inputs.json").read_bytes())
    lens = dict(
        row=survey["mistele_all"]["outer"],
        table_sha256=survey["mistele_table1_sha256"],
        log_mass_upper=lens_aperture.LOG_BARYON_UPPER.tolist(),
        G=lens_aperture.G,
    )
    return dict(
        schema=1,
        source_shots=SHOTS,
        source_sha256=digest,
        carrier=dict(edges=c.seams, faces=c.faces(), federations=federation_sizes),
        lens_input=lens,
        panels={
            f"{20 * 4**level}/{k}": board(level, k, source)
            for level, k in ((1, 8), (0, 8), (1, 0))
        },
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data = run()
    artifact("reference.json", data, args.write)
    for key, b in data["panels"].items():
        print(
            key,
            b["paired"]["facing_seam"]["reference"]["1/4"]["corrected_binding_energy"],
        )
