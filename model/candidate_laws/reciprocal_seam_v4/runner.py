"""Repeat the two- and three-holder comparisons of Reciprocal Seam v4."""

import argparse
import json
from math import isclose
from pathlib import Path

import numpy as np

from ..reciprocal_seam.electric import repair_terms, CHARGE_THIRDS
from .dynamics import RATE, WORK_PER_PHASE, Sector
from .source import check_chart

HERE = Path(__file__).parent
FILE = HERE / "readings.json"


def bridge(spectator):
    # The small side contains 12 and 16. Hold 12 fixed on this preparation.
    e = -CHARGE_THIRDS[spectator] - CHARGE_THIRDS[1]
    s = Sector(((0, 16),), {0: 5, 16: 1}, (e,))
    observations = []
    for n in (0, 1, 2, 4, 13):
        v = s.evolve(n)
        observations.append(
            dict(count=n, lower_at_16=float(abs(v[1]) ** 2), **s.work(v, (0,)))
        )
    return dict(
        spectator_12=spectator,
        outward_0=[f[0] for f in s.fluxes],
        readings=observations,
    )


def outcomes(s):
    # One row per possible joint terminal report. Do not measure which arm in flight.
    rows = []
    for word, links in zip(s.words, s.fluxes, strict=True):
        reports = {a: [] for a in s.owners}
        for (a, b), e in zip(s.edges, links, strict=True):
            reports[a].append([b, e])
            reports[b].append([a, -e])
        rows.append(
            [
                dict(owner=i, stock=v, charge=CHARGE_THIRDS[v], seams=reports[i])
                for i, v in zip(s.owners, word, strict=True)
            ]
        )
    return rows


def path(edges):
    s = Sector(edges, {0: 5, 16: 1, 12: 1}, (-1, -2))
    banks = []
    for n in range(7):
        v = s.evolve(n)
        active = s.layers[n % len(s.layers)]
        current = s.work(v, active)
        after = s.work(s.evolve(n + 1), active)
        if not isclose(current["total"], after["total"], abs_tol=2e-12, rel_tol=0):
            raise ArithmeticError("Work changed during one matched comparison")
        switch = current["total"] - banks[-1]["end"]["total"] if n else 0.0
        banks.append(
            dict(
                count=n,
                probabilities=(abs(v) ** 2).tolist(),
                active_next=list(active),
                start=current,
                end=after,
                switch=switch,
            )
        )
    return dict(outcomes=outcomes(s), banks=banks)


def strict_source(edges):
    # Fresh double at 12. 16 and 0 are vacant. The two internal fluxes are +3.
    # Both collar alternatives must give the same normalized release.
    terms = repair_terms(0, 6, 3)
    s = Sector(edges, {0: 0, 16: 4, 12: 5}, (3, 3))
    arms = []
    for coin in (0, 1):
        state = np.zeros(len(s.words), complex)
        for t in terms:
            if t.collar[0] == coin:
                i = s.words.index((0, t.right, t.left))
                if s.fluxes[i] != (t.flux, 3):
                    raise ValueError("Birth lost its signed electric link")
                state[i] += float(t.amplitude)
        arms.append(state)
    if not np.array_equal(*arms) or not isclose(
        float(np.vdot(arms[0], arms[0]).real), 0.5
    ):
        raise ValueError("The two unobserved collars disagree")
    initial = arms[0] * np.sqrt(2)
    occupied = np.flatnonzero(initial)
    banks = []
    for n in (0, 1, 2, 3, 4, 5, 6, 13):
        p = abs(s.evolve(n, initial)) ** 2
        marked = sum(
            abs(initial[i]) ** 2 * abs(s.evolve(n, np.eye(len(initial))[i])) ** 2
            for i in occupied
        )

        def lower_at_zero(probs):
            return float(
                sum(a for a, w in zip(probs, s.words, strict=True) if w[0] == 5)
            )

        banks.append(
            dict(
                count=n,
                probabilities=p.tolist(),
                marked=marked.tolist(),
                lower_at_0=lower_at_zero(p),
                marked_lower_at_0=lower_at_zero(marked),
            )
        )
    return dict(outcomes=outcomes(s), banks=banks)


def locality(edges):
    readings = []
    for tag in (2, 3):
        s = Sector(edges, {0: tag, 16: 1, 12: 1}, (-1, -2))

        def sees_two(p):
            return float(sum(v for w, v in p.items() if w[s.owners.index(12)] == 2))

        readings.append(
            dict(
                source_at_0=tag,
                local=sees_two(s.distribution(1)),
                simultaneous=sees_two(s.simultaneous(1)),
            )
        )
    return readings


def switching(edges):
    """Read both signs and one ordered joint comparison on separate copies."""
    reports = []
    for source, tag in ((0, 1), (0, 2), (12, 2), (0, 5)):
        labels = {0: 1, 16: 1, 12: 1}
        labels[source] = tag
        s = Sector(edges, labels, (-1, -2))
        readings = []
        for n in (0, 2, 4):
            v = s.evolve(n)
            plain = s.work(v, (0, 1))
            # Compare idle against the two complete exchanges in service order.
            a, b = s.swaps
            sign = float(np.vdot(v, v[a][b]).imag)
            readings.append(
                dict(
                    count=n,
                    **plain,
                    ordered_sign=sign,
                    corrected=plain["total"] + WORK_PER_PHASE * RATE * sign,
                )
            )
        reports.append(
            dict(
                source=source,
                stock=tag,
                readings=readings,
                change=readings[1]["total"] - readings[0]["total"],
            )
        )
    return reports


def cycle_probes(edges, tag):
    """Compare a basis of address and permutation readings before and after a cycle."""
    s = Sector(edges, {0: tag, 16: 1, 12: 1}, (-1, -2))
    a, b = s.swaps
    x, y, z = (
        np.eye(3)[s.words.index(w)] for w in ((tag, 1, 1), (1, 1, tag), (1, tag, 1))
    )

    def read(v):
        joint = np.vdot(v, v[a][b])
        return np.array(
            [
                abs(x @ v) ** 2,
                abs(y @ v) ** 2,
                1 - np.vdot(v, v[a]).real,
                1 - np.vdot(v, v[b]).real,
                joint.imag,
                joint.real,
            ]
        )

    rows = []
    changes = []
    for name, launch in (
        ("x", x),
        ("x+y", x + y),
        ("x+iy", x + 1j * y),
        ("x+iz", x + 1j * z),
        ("y+z", y + z),
        ("y+iz", y + 1j * z),
    ):
        v = launch / np.linalg.norm(launch)
        before, after = read(v), read(s.evolve(2, v))
        rows.append(dict(launch=name, before=before.tolist(), after=after.tolist()))
        changes.append(after - before)
    return dict(
        tag=tag,
        addresses=[0, 16, 12],
        readings=["at_0", "at_16", "1-A", "1-B", "Im(BA)", "Re(BA)"],
        trials=rows,
        singular_values=np.linalg.svd(changes, compute_uv=False).tolist(),
    )


def cycle_reference(edges):
    """Can a supplied coherent comparison of a complete cycle carry the sharp prices?"""
    s = Sector(edges, {0: 5, 16: 1, 12: 1}, (-1, -2))
    x, y, z = (np.eye(3)[s.words.index(w)] for w in ((5, 1, 1), (1, 1, 5), (1, 5, 1)))

    def reference(v):
        overlap = np.vdot(v, s.evolve(2, v))
        return np.array([1.0, overlap.real, overlap.imag])

    def price(v):
        return s.work(v, (0, 1))["total"]

    matrix = np.array([reference(v) for v in (x, y, z)])
    sharp = [price(v) for v in (x, y, z)]
    coeff = np.linalg.solve(matrix, sharp)
    tests = []
    for name, launch in (("x+y", x + y), ("x+iy", x + 1j * y)):
        readings = []
        for n in (0, 2, 4):
            v = s.evolve(n, launch / np.sqrt(2))
            signs = reference(v)
            readings.append(
                dict(
                    count=n,
                    signs=signs[1:].tolist(),
                    predicted=float(signs @ coeff),
                    separate=price(v),
                )
            )
        tests.append(dict(launch=name, readings=readings))
    return dict(
        addresses=[0, 16, 12],
        calibration=matrix.tolist(),
        sharp=sharp,
        determinant=float(np.linalg.det(matrix)),
        coefficients=coeff.tolist(),
        comparisons=tests,
    )


def run(mounted=False):
    raw = check_chart(mounted)
    edges = tuple(tuple(p["edge"]) for p in raw["contacts"])
    if edges != ((16, 12), (0, 16)):
        raise ValueError("Priority changed on the test preparation")
    neutral, biased = bridge(1), bridge(4)
    return dict(
        law="reciprocal_seam_v4",
        source=raw,
        kind="calculated terminal probabilities",
        equal_price=neutral,
        biased=biased,
        biased_transfer=biased["readings"][2]["lower_at_16"],
        path=path(edges),
        birth=strict_source(edges),
        locality=locality(edges),
        switching=switching(edges),
        cycles=[cycle_probes(edges, tag) for tag in (2, 5)],
        cycle_reference=cycle_reference(edges),
    )


def check(actual, expected, key="root"):
    if type(actual) is not type(expected):
        raise ValueError(f"Changed type at {key}")
    if isinstance(actual, dict):
        if actual.keys() != expected.keys():
            raise ValueError(f"Changed fields at {key}")
        for k, v in actual.items():
            check(v, expected[k], f"{key}.{k}")
    elif isinstance(actual, list):
        for i, (x, y) in enumerate(zip(actual, expected, strict=True)):
            check(x, y, f"{key}[{i}]")
    elif isinstance(actual, float):
        if not isclose(actual, expected, rel_tol=0, abs_tol=2e-11):
            raise ValueError(f"Reading changed at {key}")
    elif actual != expected:
        raise ValueError(f"Record changed at {key}")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--mounted", action="store_true", help="verify the external Level 1 source"
    )
    g = p.add_mutually_exclusive_group()
    g.add_argument("--write", action="store_true", help="regenerate readings.json")
    g.add_argument(
        "--check", action="store_true", help="verify readings.json (default)"
    )
    p.add_argument("--json", action="store_true", help="print all predicted records")
    args = p.parse_args(argv)
    result = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    check(result, json.loads(FILE.read_bytes()))
    if args.json:
        print(json.dumps(result, allow_nan=False))
    else:
        print("Reciprocal Seam v4 · calculated from Level 1 contacts")
        print(
            f"Lower at 16 after two comparisons with upper at 12: {result['biased_transfer']:.9f}"
        )
        print(
            f"Lower at 0 after birth and two comparisons: {result['birth']['banks'][2]['lower_at_0']:.9f}"
        )
        print(
            "One-contact work balance verified. Switching contacts changes the work account."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
