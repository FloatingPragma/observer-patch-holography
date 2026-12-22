"""Co-booked polarization copies test conservation of a finite Gibbs collar."""

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / "Lean/lean-toolchain").is_file())
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE.parent))
from model.candidate_laws.mamenas_visser import candidate  # noqa: E402
from model.candidate_laws.mamenas_visser.openwave.stock_transport.__main__ import bases  # noqa: E402
from work import signed_axis  # noqa: E402

N = 32768
BANK = 512
EPOCHS = (0, 4, 16, 32)
SEEDS = (19190401, 19190402)
FAMILY = (
    2 * 2 * 3 * 4 * 4
)  # two repeats, two arms, three meters, four readings and four times
ALPHA = 0.01
LN2 = math.log(2)


def paths():
    edges = sorted(candidate.LABELLING)
    return [
        [
            (a, b)
            for b in sorted(q if p == a else p for p, q in edges if a in (p, q))
            if b not in (0, 5)
        ]
        for a in (0, 5)
    ]


def registrations():
    b = np.array(bases())
    projectors = np.einsum("kix,kjx->kxij", b, b.conj())
    eye = np.eye(3).reshape(-1)
    total = sum(np.kron(p, p.conj()) for group in projectors for p in group)
    design = np.max(np.abs(total - np.eye(9) - np.outer(eye, eye)))
    assert design < 2e-13
    _, _, _, modes = signed_axis((0, 5))
    # The original middle is linear; the two other signed clock modes circular.
    assert np.allclose(abs(np.diag(modes.T @ modes)) ** 2, [0, 1, 0], atol=1e-13)
    return b, modes, float(design)


def turns():
    native = paths()
    physical, conj = candidate.port_vectors()
    q = [np.outer(v, v) / np.vdot(v, v) - np.eye(3) / 3 for v in physical]
    changed = candidate.generators(physical, conj, q)
    gates = {}
    for arm in native:
        for edge in arm:
            a, b = edge
            rotation = candidate.seam_kraus(edge, math.sqrt(2))[0][:3, :3]
            alternate = candidate.seam_unitary(
                candidate.seam_terms(changed[a], changed[b]), math.sqrt(2)
            )[:3, :3]
            assert np.max(abs(rotation.imag)) < 2e-14
            for gate in (rotation, alternate):
                assert np.allclose(gate.conj().T @ gate, np.eye(3), atol=2e-14)
            gates[edge] = (rotation, alternate)
    return gates


def agreement(z, copy, frames):
    # Sum the 12 physically possible retained equal outcomes. This is the
    # Born probability of the classical event "two labels agree" after randomizing
    # the choice of one of the four shared qutrit bases. No source label enters.
    p = np.zeros(len(z))
    for basis in frames:
        first = abs(z @ basis.conj()) ** 2
        second = abs(copy @ basis) ** 2
        p += np.sum(first * second, axis=1) / 4
    return p


def read(z, copy, labels, frames, mid, rng):
    pa, pb = [agreement(left, right, frames) for left, right in zip(z, copy)]
    agreements = [rng.binomial(BANK, p) for p in (pa, pb)]
    tags = [a > 192 for a in agreements]
    pairtag = tags[0] & tags[1]
    oldmid = [rng.random(N) < abs(x @ mid.conj()) ** 2 for x in z]
    swap = rng.random(N) < np.clip(
        (1 - abs(np.einsum("ij,ij->i", z[0].conj(), z[1])) ** 2) / 2, 0, 0.5
    )
    middle = [labels // 2 == 1, labels % 2 == 0]
    margins = [
        [int(np.sum(tag)), int(np.sum(tag != truth))]
        for tag, truth in zip(tags, middle)
    ]
    by_pair = []
    for i in range(4):
        mask = labels == i
        by_pair.append(
            [int(mask.sum()), int(np.sum(pairtag[mask])), int(np.sum(swap[mask]))]
        )
    # The bank counts are independent local observer records, and the square
    # product score from their frequencies estimates the conserved quantity.
    measured = (4 * agreements[0] / BANK - 1) * (4 * agreements[1] / BANK - 1)
    return dict(
        trials=N,
        tagged=int(pairtag.sum()),
        original_frame_middle=int((oldmid[0] & oldmid[1]).sum()),
        fresh_swap_minus=int(swap.sum()),
        tag_counts_and_scored_errors=margins,
        agreements_per_endpoint=[
            sorted((int(k), int(v)) for k, v in Counter(x).items()) for x in agreements
        ],
        prepared_pair_audit=by_pair,
        continuous_estimator_sum=float(measured.sum()),
        max_difference_from_two_copy_identity=max(
            float(np.max(abs(p - (1 + abs(np.sum(a * b, axis=1)) ** 2) / 4)))
            for p, a, b in zip((pa, pb), z, copy)
        ),
    )


def acquire(seed, arm, frames, modes, gates):
    source = np.random.default_rng([seed, arm, 0])
    t = (-1, 1)[arm] / 24
    labels = source.choice(
        4, N, p=np.array([4, 2, 2, 1]) / 9 + t * np.array([1, -1, -1, 1])
    )
    first = modes[:, [0, 0, 1, 1]][:, labels].T.copy()
    second = modes[:, [1, 2, 1, 2]][:, labels].T.copy()
    stocks = [[first.copy(), second.copy()] for _ in range(3)]
    order = paths()
    shots = np.random.default_rng([seed, arm, 1])
    report = {}
    bookings = []
    for epoch in range(33):
        if epoch in EPOCHS:
            panel = {}
            for i, (label, state, copy) in enumerate(
                (
                    ("native", stocks[0], stocks[0]),
                    ("independent", stocks[0], stocks[1]),
                    ("changed", stocks[2], stocks[2]),
                )
            ):
                rng = np.random.default_rng([seed, arm, epoch, i, 2])
                panel[label] = read(state, copy, labels, frames, modes[:, 1], rng)
            report[str(epoch)] = panel
        if epoch == 32:
            break
        counts = []
        for endpoint, sequence in enumerate(order):
            for edge in sequence:
                same = shots.integers(0, 2, N, dtype=np.uint8).astype(bool)
                separate = shots.integers(0, 2, N, dtype=np.uint8).astype(bool)
                counts.append([int(same.sum()), int(separate.sum())])
                for lane, choose, gate in (
                    (0, same, 0),
                    (1, separate, 0),
                    (2, same, 1),
                ):
                    stock = stocks[lane][endpoint]
                    stock[choose] = stock[choose] @ gates[edge][gate].T
        bookings.append(counts)
    return dict(panels=report, booked_sums=bookings)


def interval(k, n):
    tail = ALPHA / (2 * FAMILY)
    return [
        k / n,
        0.0 if k == 0 else float(beta.ppf(tail, k, n - k + 1)),
        1.0 if k == n else float(beta.ppf(1 - tail, k + 1, n - k)),
    ]


def contrasts(raw):
    out = {}
    for ep in EPOCHS:
        at = str(ep)
        out[at] = {}
        for variant in ("native", "independent", "changed"):
            panel = [a["panels"][at][variant] for a in raw]
            out[at][variant] = {}
            for key in ("tagged", "original_frame_middle", "fresh_swap_minus"):
                lo, hi = [interval(p[key], p["trials"]) for p in panel]
                if key == "tagged":
                    delta = [
                        LN2 * (lo[0] - hi[0]),
                        LN2 * (lo[1] - hi[2]),
                        LN2 * (lo[2] - hi[1]),
                    ]
                else:
                    delta = [hi[0] - lo[0], hi[1] - lo[2], hi[2] - lo[1]]
                out[at][variant][key] = delta
            if variant == "native":
                measured = out[at][variant]["tagged"]
                assert measured[1] <= LN2 / 12 <= measured[2] and measured[1] > 0
                # A union of expected tag errors under this bank is tiny. Keep
                # every actual mistake and allow the 99% Markov upper threshold.
                errors = sum(
                    v[1] for p in panel for v in p["tag_counts_and_scored_errors"]
                )
                assert errors <= max(1, math.ceil(4 * N * math.exp(-16) / 0.01))
            for p in panel:
                assert p["max_difference_from_two_copy_identity"] < 2e-12
    return out


def run():
    frames, modes, identity = registrations()
    gates = turns()
    labs = []
    for seed in SEEDS:
        raw = [acquire(seed, arm, frames, modes, gates) for arm in range(2)]
        labs.append(dict(seed=seed, arms=raw, contrasts=contrasts(raw)))
    return dict(
        design_sha256=hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        law_sha256=hashlib.sha256(Path(candidate.__file__).read_bytes()).hexdigest(),
        incident_paths=paths(),
        bank=BANK,
        threshold=192,
        n_per_arm=N,
        epochs=EPOCHS,
        readout_mub_operator_residual=identity,
        per_endpoint_error_bound=math.exp(-16),
        labs=labs,
    )


def save(name, x, write):
    target = HERE / name
    normalized = json.loads(
        json.dumps(x, allow_nan=False), parse_float=lambda v: float(f"{float(v):.9g}")
    )
    # The MUB identity is a numerical integrity diagnostic. Exact values of
    # roundoff depend on BLAS implementation; only its proven bound is physical.
    if write:
        target.write_text(json.dumps(normalized, separators=(",", ":")) + "\n")
    else:
        prior = json.loads(target.read_bytes())

        def scrub(v):
            if isinstance(v, dict):
                return {
                    k: scrub(i)
                    for k, i in v.items()
                    if k
                    not in (
                        "max_difference_from_two_copy_identity",
                        "readout_mub_operator_residual",
                        "native_double_residual",
                        "largest_opposite_sign_departure",
                    )
                }
            if isinstance(v, list):
                return [scrub(i) for i in v]
            return v

        assert scrub(prior) == scrub(normalized), name


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    data = run()
    save("polarization-records.json", data, cli.parse_args().write)
    for lab in data["labs"]:
        for ep in (0, 32):
            pp = lab["contrasts"][str(ep)]
            print(
                lab["seed"],
                ep,
                {k: tuple(round(i, 6) for i in v["tagged"]) for k, v in pp.items()},
                "native fresh comparison",
                pp["native"]["fresh_swap_minus"],
            )
