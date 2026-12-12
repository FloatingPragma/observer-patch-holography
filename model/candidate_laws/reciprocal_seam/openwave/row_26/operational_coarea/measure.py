"""Sharp opening exchanges and translated comparisons on the Level 202 aperture."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
import json
from math import comb
from pathlib import Path

from sympy import factorint

from ....electric import CHARGE_THIRDS as CHARGE, swap_term
from ...experiments.shared_source_closure import native_aperture as ap
from ...experiments.shared_source_closure import outside_bit as ob

HERE = Path(__file__).resolve().parent
HUB, LEFT, SHARED, NEXT, HOME, PRIVATE = ob.sphere.TARGET
SOURCE = json.loads((ob.HERE / "comparisons.json").read_bytes())[
    "paired_guard_preparation"
]
OWNERS = SOURCE["owners"]
BOOK = ob.sphere.booking(ob.sphere.TARGET)
SLOTS = tuple((OWNERS.index(a), OWNERS.index(b)) for a, b in BOOK)
ARMS = {
    tuple(w): s
    for name, s in (("off_diagonal", 1), ("diagonal", -1))
    for w in SOURCE[name]
}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def acquire(archive, depth=7):
    banks = []
    for cut in (3000, 7904):
        at = ob.sphere.services(ob.sphere.mounted_rows(archive, cut))
        require(ob.sphere.is_source(ob.sphere.TARGET, at), "Different source")
        banks.append(
            {
                str(a): sorted(map(list, at(a).items()))
                for a in sorted(ap.depths(HUB, at, depth))
            }
        )
    require(banks[0] == banks[1], "The two cuts disagree")
    return dict(manifests=ob.sphere.MANIFESTS, contacts=banks[0])


@cache
def change(u, v, flux, mode):
    """Read both ends against the idle stop and check the reverse booking."""
    if mode == "charge_gated" and CHARGE[u] == CHARGE[v]:
        return 0
    step = swap_term(u, v, flux)
    back = swap_term(step.left, step.right, step.flux)
    require((back.left, back.right, back.flux) == (u, v, flux), "Unrestored contact")
    require(
        step.flux - flux
        == CHARGE[step.left] - CHARGE[u]
        == CHARGE[v] - CHARGE[step.right],
        "Current mismatch",
    )
    if mode == "charge_only":
        return int(
            (CHARGE[u], CHARGE[v], flux)
            != (CHARGE[step.left], CHARGE[step.right], step.flux)
        )
    return int((u, v, flux) != (step.left, step.right, step.flux))


def parity(x, y):
    """A sender's switch choices are withheld from the two terminal readers."""
    outputs = [Counter(), Counter()]
    for i, j in product(range(2), repeat=2):
        outputs[i ^ j][x * i, y * j] += 1
    a, b = outputs
    require(a == b or a.keys().isdisjoint(b), "Partly readable parity")
    return int(a != b)


def opening_words():
    menu, coarse = ob.census(BOOK, [BOOK[2], BOOK[4]], ob.coarse_rule())
    words = sorted(
        w for row in coarse for w in product(*(ob.REFINEMENTS[i] for i in row))
    )
    require(
        menu["owners"] == OWNERS
        and len(set(words)) == len(words) == 132
        and len(ARMS) == 8
        and ARMS.keys() <= set(words),
        "Source domain",
    )
    return words


def linear(*terms):
    """Exact rational coefficients of log₂(prime), including zero tests."""
    out = Counter()
    for scale, vector in terms:
        for k, value in vector.items():
            out[k] += Q(scale) * value
    return {k: v for k, v in sorted(out.items()) if v}


@cache
def surprise(p):
    return linear((-1, factorint(p.numerator)), (1, factorint(p.denominator)))


@cache
def histories(w, inside):
    return ap.local_history(w, SLOTS, inside)


def average(values, signed=False):
    return sum(
        Q(ARMS.get(w, 0), 4) * v if signed else Q(v, len(values))
        for w, v in values.items()
    )


def report(frozen, *, gradients=False):
    require(frozen["manifests"] == ob.sphere.MANIFESTS, "Unknown release")
    contacts = {int(a): dict(peers) for a, peers in frozen["contacts"].items()}
    at = contacts.__getitem__
    require(
        set(at(SHARED)) & set(at(PRIVATE)) == {HUB} and PRIVATE not in at(SHARED),
        "Another joint receiver",
    )
    words = opening_words()
    bonds = {tuple(sorted((a, b))) for a in OWNERS for b in at(a)}
    tree, donors = ob.compensation_tree(at, OWNERS, bonds)
    stations = sorted(contacts)
    all_edges = sorted({tuple(sorted((a, b))) for a in stations for b in at(a)})
    stocks, currents = {}, {}
    for w in words:
        charges = [CHARGE[u] for u in w]
        stocks[w] = dict.fromkeys(donors[: -sum(charges)], 1) | dict(
            zip(OWNERS, w, strict=True)
        )
        _, flux = ap.initial_field(
            charges, OWNERS, donors, tree, set(stations), all_edges
        )
        currents[w] = dict(zip(all_edges, flux, strict=True))

    @cache
    def heard(w, a, mode):
        def response(b):
            key = tuple(sorted((a, b)))
            f = currents[w][key] * (1 if a < b else -1)
            return change(stocks[w].get(a, 4), stocks[w].get(b, 4), f, mode)

        return frozenset(b for b in at(a) if response(b))

    def scan(w, ball, shell, mode):
        # Each variance is 0 or 1. Commands are independent conditional on w.
        volume = sum(len(heard(w, a, mode)) == 3 for a in ball)
        outside = sum(comb(len(heard(w, a, mode) & ball), 2) for a in shell)
        inside = sum(comb(len(heard(w, a, mode) - ball), 2) for a in ball)
        singles = sum(len(heard(w, a, mode) - ball) for a in ball)
        layer = sum(len(heard(w, a, mode)) == 3 for a in shell)
        return dict(V=volume, A=outside, reverse=inside, singles=singles, layer=layer)

    def panel(c, r, mode="stock"):
        ball = frozenset(ap.depths(c, at, r))
        shell = frozenset(ap.depths(c, at, r + 1)) - ball
        values = {w: scan(w, ball, shell, mode) for w in words}
        readings = {
            k: {w: val[k] for w, val in values.items()} for k in values[words[0]]
        }
        means = {k: average(x) for k, x in readings.items()}
        delta = {k: average(x, True) for k, x in readings.items()}
        if mode != "stock":
            return dict(mean=means, delta=delta)
        edges = sorted({tuple(sorted((a, b))) for a in ball for b in at(a)})
        inside = tuple(i for i, a in enumerate(OWNERS) if a in ball)
        observations, ordinary, charges = {}, Counter(), defaultdict(set)
        for w in words:
            local = tuple(CHARGE[stocks[w].get(a, 4)] for a in sorted(ball))
            initial = (local, tuple(currents[w][e] for e in edges))
            observations[w] = {(initial, h): p for h, p in histories(w, inside).items()}
            for h, p in observations[w].items():
                ordinary[h] += p / len(words)
                charges[h].add(CHARGE[w[OWNERS.index(HUB)]])
        require(sum(ordinary.values()) == 1, "Lost Born weight")
        score = {
            w: linear(*((p, surprise(ordinary[h])) for h, p in bank.items()))
            for w, bank in observations.items()
        }
        if gradients:
            return score, values
        means["S"] = linear(*((Q(1, len(words)), s) for s in score.values()))
        delta["S"] = linear(*((Q(sign, 4), score[w]) for w, sign in ARMS.items()))
        item = dict(mean=means, delta=delta)
        if r == 2:
            # A transfer between two openings of the same volume preserves its
            # whole distribution. Compare all such transfers at ordinary weight.
            gradient = {
                w: linear((1, score[w]), (readings["A"][w], {2: 1})) for w in words
            }
            pairs = [
                (a, b)
                for a, b in combinations(words, 2)
                if readings["V"][a] == readings["V"][b]
            ]
            misses = [(a, b) for a, b in pairs if gradient[a] != gradient[b]]
            item.update(equal_volume_pairs=len(pairs), unequal_gradients=len(misses))
            if misses:
                item["witness"] = [
                    dict(
                        word=w,
                        V=readings["V"][w],
                        A=readings["A"][w],
                        surprise=score[w],
                    )
                    for w in misses[0]
                ]
        if c == HOME and r == 2:
            require(
                len(ball) == 7
                and set(at(HUB)) & ball == {SHARED, PRIVATE}
                and all(len(set(at(a)) & ball) == 1 for a in shell - {HUB}),
                "Changed two-contact aperture",
            )
            for w in words:
                active = heard(w, HUB, mode)
                bit = parity(int(SHARED in active), int(PRIVATE in active))
                require(
                    all(
                        ordinary[h] == Q(len(charges[h]), 1056)
                        and len(charges[h]) == 1 + bit
                        for h in observations[w]
                    )
                    and bit == readings["A"][w],
                    "Capacity mismatch",
                )
            item["histories_by_charge_count"] = dict(
                Counter(map(len, charges.values()))
            )
            item["arms"] = {
                str(sign): [
                    dict(word=w, **values[w]) for w in words if ARMS.get(w) == sign
                ]
                for sign in (1, -1)
            }
            item["absolute_layer_matches"] = sum(
                t["layer"] == t["A"] for t in values.values()
            )
        return item

    if gradients:
        # Every exchange that can change touches an opening or a compensator.
        # A pooled field report can also see any ancestor in the Gauss tree.
        support = set(OWNERS + donors)
        for a in tuple(support):
            while tree[a] is not None:
                a = tree[a]
                support.add(a)
        centers = sorted({b for a in support for b in ap.depths(a, at, 4)})
        return words, {(c, r): panel(c, r) for c in centers for r in (1, 2, 3)}

    centers = sorted(
        set(ap.depths(SHARED, at, 2))
        | set(ap.depths(PRIVATE, at, 2))
        | set(ap.depths(HUB, at, 3))
    )
    surveys = {}
    for c in centers:
        trio = [panel(c, r) for r in (1, 2, 3)]
        for prev, after in zip(trio, trio[1:]):
            for k in ("delta", "mean"):
                require(
                    after[k]["V"] - prev[k]["V"] == prev[k]["layer"], "Shell mismatch"
                )
        surveys[c] = dict(
            r2=trio[1],
            outward=hold_volume(trio[1], trio[2]),
            inward=hold_volume(trio[1], trio[0]),
        )
    return dict(
        release="20261203-electric-seams-v1",
        manifests=ob.sphere.MANIFESTS,
        controls={m: panel(HOME, 2, m) for m in ("charge_gated", "charge_only")},
        centers=surveys,
    )


def hold_volume(base, other):
    """First-order correction by randomizing between two recorded masks."""
    x, y, d = base["mean"], other["mean"], base["delta"]
    v = y["V"] - x["V"]
    if not v:
        return dict(dV_radial=0, calibrated=False)
    lam = (y["A"] - x["A"]) / v
    q = -d["V"] / v
    s = linear((1, d["S"]), (q, y["S"]), (-q, x["S"]))
    a = d["A"] - lam * d["V"]
    return dict(
        dV_radial=v,
        lambda_area=lam,
        mask_weight=q,
        A_at_V=a,
        S_at_V=s,
        residual_bits=linear((1, s), (a, {2: 1})),
    )


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if args.record and not args.archive:
        cli.error("Recording needs both archive cuts")
    path = HERE / "contacts.json"
    frozen = acquire(args.archive) if args.archive else json.loads(path.read_bytes())
    result = report(frozen)
    for target, data in ((path, frozen), (HERE / "readings.json", result)):
        encoded = json.dumps(data, sort_keys=True, indent=2, default=str) + "\n"
        if args.record:
            with target.open("x", encoding="utf-8") as stream:
                stream.write(encoded)
        elif target.read_text() != encoded:
            raise SystemExit(f"Different {target.name}")
    print("Two-contact capacity verified. Read the radial exclusions in readings.json.")


if __name__ == "__main__":
    main()
