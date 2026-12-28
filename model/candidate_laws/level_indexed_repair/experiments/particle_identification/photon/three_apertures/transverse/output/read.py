"""Decode received payers, compare complete control journals and test held alternatives."""

from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PHOTON = HERE.parents[2]
R = runpy.run_path(str(PHOTON / "resonance/inquiry/read.py"))
READS = (7, 47, 51)


def identify(codes):
    groups = defaultdict(list)
    for (mouth, sense), value in codes.items():
        groups[value].append((mouth, sense))
    return list(groups.values())


def best(groups):
    return sum(max(Counter(i for i, _ in group).values()) for group in groups)


def run():
    data = R["load"](HERE / "books.json.gz")
    ref = R["load"](PHOTON / "angular_aperture/books.json.gz")
    rosters = data["rosters"]
    assert len(data["capture"]) == len(data["query"]) == 24
    samples = list(product(range(6), (-1, 1)))
    tables = {0: {}, 1: {}}
    full = {0: {}, 1: {}}
    direct = {}
    acceptors = set()
    for j, s in samples:
        old = ref["books"][f"{j}/{s}/open"].copy()
        assert old.pop("167") == "02" and old["160"] == "0403"
        old["160"] = "04"
        for f in (0, 1):
            key = f"{j}/{s}/{f}"
            before, after = data["capture"][key], data["query"][key]
            assert before == (old if f else {"417": "02", "160": "04"})
            first = R["book"](before, rosters)
            last = R["book"](after, rosters)
            R["prefix"](before, after)
            assert first[417, 160] == 1 and last >= first
            if f:
                # Every station downstream of the selected shutter, up to the shared final payer.
                track = runpy.run_path(
                    str(PHOTON / "three_apertures/transverse/read.py")
                )["trail"](ref["books"][f"{j}/{s}/open"], ref["rosters"])[0]
                acceptors.update(track[track.index(ref["shutters"][j]) + 1 : -1])
                direct[j, s] = before
            tape = bytes.fromhex(after["160"])
            credits = [i for i, op in enumerate(tape) if op >= 3]
            assert len(credits) >= 51
            full[f][j, s] = tape[: credits[50] + 1]
            payers = tuple(sorted(rosters["160"])[tape[i] - 3] for i in credits[:51])
            assert payers[0] == 417
            tables[f][j, s] = payers

    def select(f, columns):
        return {k: tuple(x[i - 1] for i in columns) for k, x in tables[f].items()}

    codes = select(1, READS)
    control = select(0, READS)
    assert set(control.values()) == {(417, 1601, 417)} and set(
        codes.values()
    ).isdisjoint(control.values())
    assert best(identify(codes)) == 12 and best(identify(control)) == 2
    assert len(set(codes.values())) == 9
    # Even using any pair of paid credit positions through 51 with unrestricted
    # decoder, two positions cannot identify all six sectors in both senses.
    two = max(best(identify(select(1, c))) for c in combinations(range(1, 52), 2))
    assert two < 12
    groups = identify(full[0])
    assert best(groups) == 8 and len(groups) == 7
    assert max(len({j for j, s in g}) for g in groups) == 3
    assert [(0, 1), (4, -1), (5, -1), (5, 1)] in groups
    assert [(0, -1), (3, -1), (4, 1)] in groups
    assert best(identify(full[1])) == 12

    def upstream(sites):
        return {k: tuple(v.get(str(u), "") for u in sites) for k, v in direct.items()}

    witnesses = (1577, 2025, 1984)
    assert set(witnesses) <= acceptors and best(identify(upstream(witnesses))) == 12
    assert all(
        best(identify(upstream(sites))) < 12 for sites in combinations(acceptors, 2)
    )
    print("Paid signatures by mouth (negative then positive sense):")
    for j in range(6):
        print(j, codes[j, -1], codes[j, 1])
    print(
        "Uniform 12 configurations; three-credits success 12/12 genuine vs 2/12 local. Best two-credit success:",
        two,
        "/12",
    )
    print(
        "Complete replacement books: 7 groups, 8/12 optimal; largest matched group spans 3 mouths."
    )
    print("Three retained downstream-collector witnesses distinguish all six.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
