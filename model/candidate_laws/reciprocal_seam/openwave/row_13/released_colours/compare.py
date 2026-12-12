"""Two local settings certify the three recovered colour pairs on all free waits."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from ....electric import CHARGE_THIRDS as Q
from ...row_14.invariant_recoil import recoil
from ...row_14.released_ranks import release
from .routes import exchange, neighbours, overlap, shipment

HERE = Path(__file__).resolve().parent
MOVING = recoil.HERE / "receipt.json"
FREE = release.HERE / "receipt.json"
RANKS = tuple(range(9))


def sign(w):
    return (-1) ** sum(i > j for i, j in combinations(w, 2))


def amplitude(w):
    pairs = [w[i : i + 2] for i in range(0, 6, 2)]
    if any(x == y for x, y in pairs):
        return 0
    missing = [6 - x - y for x, y in pairs]
    if sorted(missing) != [1, 2, 3]:
        return 0
    return sign(missing) * sign(pairs[0]) * sign(pairs[1]) * sign(pairs[2])


DET = {w: a for w in product((1, 2, 3), repeat=6) if (a := amplitude(w))}


def spectrum(g):
    # Distinct integer roots with their multiplicities.
    factors = sp.Matrix(g).charpoly().as_poly().factor_list()[1]
    assert all(t.degree() == 1 and t.LC() == 1 for t, n in factors)
    return {int(-t.TC()): int(n) for t, n in sorted(factors, key=lambda v: -v[0].TC())}


def certify():
    # 27 times the overlap between the two accepted spaces, over Z[z], z^2+z+1=0.
    x = np.array(list(DET), dtype=int) - 1
    r = x @ x.T % 3
    a = (r == 0).astype(int) - (r == 2)
    b = (r == 1).astype(int) - (r == 2)
    assert np.array_equal(a @ b.T, b @ a.T)
    g = a @ a.T + b @ b.T - a @ b.T
    levels = spectrum(g)
    assert levels[729] == 1 and sorted(levels)[-2:] == [243, 729]
    v = np.array(list(DET.values()))
    assert np.array_equal(g @ v, 729 * v)

    # All 31 proper unordered cuts, no preselected pair blocks.
    limits = Counter()
    for k in range(1, 4):
        for side in combinations(range(6), k):
            if k == 3 and 0 not in side:
                continue

            def index(w, cols):
                return sum(3**i * (w[j] - 1) for i, j in enumerate(cols))

            y = np.zeros((3**k, 3 ** (6 - k)), int)
            other = sorted(set(range(6)) - set(side))
            for w, c in DET.items():
                y[index(w, side), index(w, other)] = c
            limits[max(spectrum(y @ y.T))] += 1
    assert sum(limits.values()) == 31 and max(limits) == 16
    # Conservative error on a held pair of pass probabilities.
    defect = F(2, 1000) / (1 - F(578, 1000))
    assert defect < F(48, 10000)
    return dict(
        overlap_gram_x729=sorted(levels.items()),
        largest_schmidt_squared_x48=sorted(limits.items()),
        detector_failure_per_setting="1/1000",
        bad_weight_ceiling=str(defect),
        trials_for_joint_grouping_99=min(
            n for n in range(100) if 54 * 8**n * 100 < 9**n
        ),
    )


def infer(clicks):
    """Receives lists of full terminal words, ordered by occupied address."""
    x = np.array(clicks)
    assert x.ndim == 2 and x.shape[1] == 9 and np.all((1 <= x) & (x <= 5))
    weak = x > 3
    a = weak.astype(int).T @ weak
    b = sum((x == i).astype(int).T @ (x == i) for i in (1, 2, 3))

    def triples(m):
        # Equivalence must be transitive. Do not return a best fit if it fails.
        np.fill_diagonal(m, 1)
        if not np.all((m == 0).sum(axis=1) == 2):
            raise ValueError("neighbour count")
        parts = sorted(
            set(
                tuple(sorted([j, *np.flatnonzero(row == 0).tolist()]))
                for j, row in enumerate(m)
            )
        )
        if len(parts) != 3 or sorted(sum(parts, ())) != list(RANKS):
            raise ValueError("inconsistent grouping")
        return tuple(parts)

    groups = triples(a)
    if groups != triples(b):
        raise ValueError("two local comparisons disagree")
    return groups, [(int(a[i, j]), int(b[i, j])) for i, j in combinations(RANKS, 2)]


def records(p):
    words, _, f, active, *_ = release.contract(p)
    receipts = defaultdict(list)
    for k in active:
        w = tuple(int(x) for x in words[k])
        (i,) = np.flatnonzero(f[k])
        assert w[-1] == 4 + p
        receipts[int(i)].append((w[:-1], int(f[k, i])))
    # The detector has no access to the signs or minority index.
    groups, _ = infer([w for bank in receipts.values() for w, v in bank])
    assert groups == ((0, 1, 2), (3, 4, 5), (6, 7, 8))
    patterns = {}
    for i, bank in sorted(receipts.items()):
        assert len(bank) == 1296
        found, counts = infer([w for w, v in bank])
        assert found == groups and Counter(counts) == {(0, 0): 9, (144, 144): 27}
        sectors = defaultdict(dict)
        for word, v in bank:
            weak = tuple(k for k in RANKS if word[k] > 3)
            q = tuple(sum(Q[word[k]] for k in group) for group in groups)
            assert sorted(q) == sorted([2] * (1 + p) + [-1] * (2 - p))
            assert sum(q) == 3 * p and len(weak) == 3
            assert all(len(set(weak) & set(group)) == 1 for group in groups)
            sectors[weak][tuple(s for s in word if s <= 3)] = v
        assert len(sectors) == 27
        for weak, colours in sectors.items():
            assert colours.keys() == DET.keys()
            assert len({DET[c] * z for c, z in colours.items()}) == 1
        patterns[i] = [w for w, v in bank if tuple(k for k in w if k <= 3) == min(DET)]
        assert len(patterns[i]) == 27
    return groups, patterns, [entry[0] for entry in counts]


def moving(bank):
    # All rank intervals apply to each mean over three recovered ranks.
    out = []
    delta = F(2, 1000) / (1 - F(578, 1000))
    for d in bank["readings"]:
        for group in "NP":
            for pulse in d[group]["pulses"]:
                floors = [row[0] for row in pulse["each_rank_envelope_x1e6"]]
                tagged = [int(v - 10**6 * delta / 2) for v in floors]
                assert min(tagged) > 18000
                out.append(
                    dict(
                        group=group,
                        duty_x2=d["electric_duty_twice"],
                        pulse=pulse["multiple"],
                        all_floor_x1e6=floors,
                        identified_floor_x1e6=tagged,
                    )
                )
    return out


def run(archive=None):
    release.quiet()
    enrolled = release.app.check(archive)
    free = json.loads(FREE.read_text())
    bank = json.loads(MOVING.read_text())
    for k, v in bank["enrollment"].items():
        assert json.loads(json.dumps(enrolled[k])) == free[k] == v
    controls = neighbours(archive)
    out = dict(
        enrollment=bank["enrollment"],
        inputs_sha256={
            path.parent.name + "/" + path.name: sha256(path.read_bytes()).hexdigest()
            for path in (HERE / "DESIGN.md", FREE, MOVING)
        },
        calibration=certify(),
        moving_hand=bank["rank_appointments"],
        monitored=moving(bank),
        other_ring=controls,
        groups=[],
        shipments=[],
    )
    for p in range(2):
        groups, patterns, hits = records(p)
        d2 = overlap(p, patterns)
        slide = min(a["slide_floor_x1e8"][0] for a in free["readings"][p]["launches"])
        d2["record_one_slide_floor_x1e8"] = int(
            slide * release.attenuation(d2["slide"], 1)
        )
        d2["record_one_ranks_floor_x1e8"] = int(
            10**8 * release.attenuation(d2["ranks"], 1) / 27
        )
        out["groups"].append(
            dict(
                source="NP"[p],
                members=groups,
                classes_per_minority=27,
                colours_per_class=len(DET),
                pair_counts_per_1296=hits,
                exchange=exchange(p, patterns, DET),
                split_overlap=d2,
                cut_thirds=sorted([2] * (1 + p) + [-1] * (2 - p)),
                two_basis_pass=[1, 1],
                dephased_settings=["1", str(F(len(DET), 3**6))],
                undriven_opposite_address_difference=0,
            )
        )
        for marked in (True, False):
            out["shipments"].extend(shipment(p, patterns, free["readings"][p], marked))
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(args.archive), indent=2) + "\n"
    dst = HERE / "receipt.json"
    if args.write:
        dst.write_text(data)
    assert dst.read_text() == data
