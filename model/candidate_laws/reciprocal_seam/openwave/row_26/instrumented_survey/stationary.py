"""Prepare and weigh an exactly stationary source on three existing material bonds."""

from collections import Counter, deque
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
import argparse
import json
from pathlib import Path

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ..rim_capacity.acquire import (
    ARCHIVE,
    MANIFESTS,
    GUARD,
    EXTERIOR,
    SHARED,
    agreement_book,
    coarse_rule,
    enrolled_graph,
    mounted_rows,
    load,
    require,
)
from model.experiments.joined_seam.replay import KAPPA

HERE = Path(__file__).resolve().parent


@cache
def stationary_copy(start):
    # A fresh ensemble of the 24 permutations of the four local stocks.
    # The local star is a tree. Each leaf charge fixes the change on its one
    # oriented seam independently of the particular exchange path.
    weights = Counter(permutations(start))
    queue = deque([start])
    reached = {start}

    def flux(s, leaf):
        return CHARGE_THIRDS[start[leaf]] - CHARGE_THIRDS[s[leaf]]

    energy = Q(0)
    while queue:
        s = queue.popleft()
        for j in (1, 2, 3):
            term = swap_term(s[0], s[j], flux(s, j))
            nxt = list(s)
            nxt[0], nxt[j] = term.left, term.right
            nxt = tuple(nxt)
            require(
                term.flux == flux(nxt, j) and weights[s] == weights[nxt],
                "The tested material orbit lost uniformity or charge custody",
            )
            # The prepared density is diagonal, uniform on this entire
            # dressed orbit. Each swap and load-contrast term commutes with it.
            if nxt not in reached:
                reached.add(nxt)
                queue.append(nxt)
            energy += Q(weights[s], 24) * (
                KAPPA * (load(s[0]) - load(s[j])) ** 2 + Q(s != nxt, 2)
            )
    require(
        reached == set(weights) and sum(weights.values()) == 24,
        "Incomplete stationary orbit",
    )
    fraction = sum(Q(n, 24) for s, n in weights.items() if load(s[3]) != 1)
    return energy, fraction


def acquire(archive):
    structures = []
    for radius in (3000, 7904):
        row = mounted_rows(archive, radius)
        owners, words, _, _ = agreement_book(row, coarse_rule())
        peers = enrolled_graph(row)
        leaves = sorted(peers(GUARD).values())
        require(
            leaves[-1] == EXTERIOR and 1597173358 in peers(EXTERIOR).values(),
            "Changed boundary control",
        )
        structures.append((owners, words, leaves))
    require(structures[0] == structures[1], "Changed stationary source enrollment")
    owners, words, leaves = structures[0]
    slots = {a: i for i, a in enumerate(owners)}
    acc = {b: Counter() for b in (True, False)}
    for w, (signs, weight) in words.items():
        same = signs[0] == signs[1]
        acc[same]["weights"] += weight
        for opening in product(*[((0,), tuple(range(1, 6)), (6,))[a] for a in w]):
            wave = {(opening, (), ()): Q(1)}
            for a, b in SHARED:
                i, j = slots[a], slots[b]
                out = Counter()
                for (s, collars, flux), amplitude in wave.items():
                    for t in repair_terms(s[i], s[j]):
                        nxt = list(s)
                        nxt[i], nxt[j] = t.left, t.right
                        marks = collars if t.collar is None else (*collars, t.collar)
                        out[tuple(nxt), marks, (*flux, t.flux)] += amplitude * Q(
                            t.amplitude
                        )
                wave = out
            sharp = Counter()
            for (s, _, _), amplitude in wave.items():
                sharp[s] += amplitude**2
            require(sum(sharp.values()) == 1, "Unnormalized sharp preparation")
            for s, p in sharp.items():
                star = tuple(s[slots[a]] if a in slots else 4 for a in (GUARD, *leaves))
                E, leaf_extreme = stationary_copy(star)
                acc[same]["stationary_energy"] += p * E
                acc[same]["outward_extreme_at_full_exchange"] += p * leaf_extreme
                acc[same]["conserved_extreme_count"] += p * sum(
                    load(q) != 1 for q in star
                )
    cols = (
        "stationary_energy",
        "conserved_extreme_count",
        "outward_extreme_at_full_exchange",
    )
    slopes = {
        k: acc[True][k] / acc[True]["weights"] - acc[False][k] / acc[False]["weights"]
        for k in cols
    }
    require(
        slopes
        == dict(
            stationary_energy=Q(81, 40),
            conserved_extreme_count=Q(1, 6),
            outward_extreme_at_full_exchange=Q(1, 24),
        ),
        "Unexpected stationary source or opened boundary",
    )
    # A full native exchange with the exterior neutral upper pilot takes the
    # source-bearing occupancy to the new receiver and an inverse restores it.
    for q in range(7):
        t = swap_term(q, 4, 0)
        u = swap_term(t.left, t.right, t.flux)
        require(
            t.right == q and (u.left, u.right, u.flux) == (q, 4, 0),
            "Boundary custody failed",
        )

    def frozen(x, k):
        return (1 - x) * acc[False][k] / acc[False]["weights"] + x * acc[True][k] / acc[
            True
        ]["weights"]

    return dict(
        manifests=MANIFESTS,
        star=[GUARD, *leaves],
        boundary_read=[EXTERIOR, 1597173358],
        columns=cols,
        ordinary={k: str(frozen(Q(6, 11), k)) for k in cols},
        held={k: str(frozen(Q(25, 44), k)) for k in cols},
        slopes={k: str(v) for k, v in slopes.items()},
        scope="Commissioned sharp acquisition, then uniform unlabelled four-stock shuffle, three internal material bonds exposed. The prepared density commutes exactly with the internal generator. Mechanical traction and the conservation of decoded spatial momentum including the supports remain unmeasured. The full boundary exchange is a separate positive sensitivity control.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    out = json.dumps(acquire(args.archive), indent=2) + "\n"
    if args.verify:
        require(
            out == (HERE / "stationary.json").read_text(),
            "Changed stationary acquisition",
        )
        print(
            "Verified exact stationarity, independent conserved source records and the opened-boundary control."
        )
    else:
        print(out, end="")
