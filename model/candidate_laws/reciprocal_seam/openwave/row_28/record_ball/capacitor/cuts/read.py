"""Replay one sharp intervention per cut and an equal-charge detour."""

import argparse
from fractions import Fraction as F
import json

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source import (
    measure as source,
)

from . import native

# Dossier row, faces, interior rim indices, preparation, replacement path.
CASES = (
    (
        6,
        [77348, 77458],
        {0, 1},
        [],
        [1360241241, 1360241574, 1360241575, 1360241572, 1360241240, 1360241243],
    ),
    (
        1,
        [38077, 38078],
        {0},
        [(1360103514, 1360103515)],
        [1360103517, 1360103519, 1360103518, 1360103513, 1360103515, 1360103514],
    ),
)


def play(rows, addresses, setup, word, inside, patch):
    edges = {tuple(sorted(e)) for e in setup + word}
    owners = {x for edge in edges for x in edge}
    field = {e: rows[e[0]]["electric.i8"][addresses[e][1]] for e in edges}
    stocks = {x: native.label(x, rows[x]) for x in owners}
    tags = {x: x for x in owners}

    def apply(steps):
        for x, y in steps:
            edge = tuple(sorted((x, y)))
            forward = 1 if x < y else -1
            term = swap_term(stocks[x], stocks[y], forward * field[edge])
            field[edge] = forward * term.flux
            stocks[x], stocks[y] = term.left, term.right
            tags[x], tags[y] = tags[y], tags[x]

    initial = field.copy(), stocks.copy(), tags.copy()
    apply(setup)
    base, prior, old = field.copy(), stocks.copy(), tags.copy()
    apply(word)
    d = {k: field[k] - base[k] for k in field if field[k] != base[k]}
    changes = {}
    for x in owners:
        q = CHARGE_THIRDS[stocks[x]] - CHARGE_THIRDS[prior[x]]
        assert q == sum((int(x == a) - int(x == b)) * z for (a, b), z in d.items())
        if q:
            changes[x] = q
    q_total = sum(changes.get(x, 0) for x in inside)
    norm = sum(z * z for z in d.values())
    price = sum(field[e] ** 2 - base[e] ** 2 for e in field)
    cross = sum(base[e] * z for e, z in d.items())
    assert price == norm + 2 * cross
    turns = [0] * len(patch["ids"])
    for t, a, b in zip(patch["taps"], patch["left"], patch["right"], strict=True):
        x, y = t[0], t[3]
        z = d.get((x, y), 0) - d.get((y, x), 0)
        if z:
            assert b >= 0 and addresses[x, y] == t[:6]
            turns[a] += z
            turns[b] -= z
    # The complete gradient proof also covers contacts outside this face list.
    moves = sorted((old[x], tags[x]) for x in owners if old[x] != tags[x])
    apply(word[::-1])
    assert (field, stocks, tags) == (base, prior, old)
    apply(setup[::-1])
    assert (field, stocks, tags) == initial
    result = dict(
        bookings=len(word),
        raw_charge=q_total,
        charges=[
            [x, CHARGE_THIRDS[prior[x]], CHARGE_THIRDS[prior[x]] + z]
            for x, z in sorted(changes.items())
        ],
        writes=[[a, b, z] for (a, b), z in sorted(d.items())],
        baseline_dot_shift=cross,
        work=str(F(price, 2 * source.KAPPA)),
        contrast_energy=str(F(norm, 2 * source.KAPPA)),
        pair_X_change=turns[0] - turns[1],
        turns=[[patch["ids"][i], v] for i, v in enumerate(turns) if v],
    )
    return result, moves, changes


def case(data, catalogue, spec):
    i, faces, rim, setup, path = spec
    pairs, patches, records = catalogue
    pair, p = pairs[i], patches[i]
    assert pair[:2] == p["ids"][:2] == faces and p["complete"]
    assert pair[6] == -3 and F(dict(records[i]["shots"])[0][0]) == -3
    assert source.sharp_copy(p, native.stock.SEED, 0) == p["e"]
    inside = {
        v
        for t, a, b in zip(p["taps"], p["left"], p["right"], strict=True)
        if a in rim or b in rim
        for v in (t[0], t[3])
    }
    rows, addresses, declined = native.links(data, inside)
    for t in pair[8]:
        x, s, _, y = t[:4]
        assert addresses[x, y] == t[:6] and rows[x]["electric.i8"][s] == t[6]
    cut = sorted((x, y) for x, y in addresses if x in inside and y not in inside)
    assert len(cut) == 3 and len({v for e in cut for v in e}) == 6
    assert all(x not in inside and y not in inside for x, y in setup)
    assert all(rows[x]["electric.i8"][addresses[x, y][1]] == 0 for x, y in cut)
    direct, labels, jumps = play(rows, addresses, setup, cut, inside, p)
    assert len(jumps) == 6 and len({jumps[x] for x, y in cut}) == 1
    assert all(jumps[x] == -jumps[y] for x, y in cut)
    assert abs(direct["raw_charge"]) == 3 and not direct["turns"]
    # The longer transposition swaps exactly the same two labels.
    along = list(zip(path, path[1:]))
    rest = cut.copy()
    rest.remove((path[0], path[-1]))
    detour, labels2, jumps2 = play(
        rows, addresses, setup, along + along[-2::-1] + rest, inside, p
    )
    assert labels == labels2 and jumps == jumps2 and detour["turns"]
    # Check every changed seam of the extra circulation on the sampled chart.
    taps = {frozenset((k[0], k[3])) for k in p["taps"]}
    assert all(frozenset(e) in taps for e in along + [(path[0], path[-1])])
    omit, _, _ = play(rows, addresses, setup, cut[1:], inside, p)
    result = dict(
        row=i,
        faces=faces,
        inside=sorted(inside),
        declined=declined,
        preparation=[addresses[e] for e in setup],
        cut=[addresses[e] for e in cut],
        charged=direct,
        resistance=str(
            F(sum(z * z for a, b, z in direct["writes"]), direct["raw_charge"] ** 2)
        ),
        detour_path=path,
        detour=detour,
        omit_first=omit,
    )
    if setup:
        result["setup_work"] = play(rows, addresses, [], setup, inside, p)[0]["work"]
        result["omit_preparation"] = play(rows, addresses, [], cut, inside, p)[0]
    return result


def measure(full=False):
    data = native.sample(full)
    catalogue = source.source_data()
    return dict(
        release=source.RELEASE,
        run=source.RUN,
        manifest_sha256=source.PIN,
        seed=native.stock.SEED,
        shot=0,
        sample_sha256=native.DIGEST,
        pairs_sha256=native.stock.PAIRS,
        kappa=source.KAPPA,
        cases=[case(data, catalogue, spec) for spec in CASES],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full", action="store_true", help="reread the mounted archive"
    )
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure(args.full)
    if args.verify:
        assert result == json.loads((native.HERE / "record.json").read_bytes())
        print("Verified both charged cuts, inverse bookings and equal-charge controls")
    else:
        print(json.dumps(result, indent=2))
