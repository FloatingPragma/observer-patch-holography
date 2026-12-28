"""Read the original page actually retained by W on each credit of its shutter."""

from dataclasses import replace
from itertools import product
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from trial import X, W, OPEN, CLOSE, INPUTS, rig, physical, read  # noqa: E402

Y = rig["Y"]
MID = (32670744, 32670748)
MODES = ("relay", "local", "replace", "vacant", "late")


def run(width, modes):
    roster, cases = {}, {}
    for mode, a, i in product(modes, range(2), range(3)):
        source = INPUTS[i]
        imitate = mode == "imitate"
        original, ids, _, _ = rig["apparatus"](
            width, INPUTS[2] if imitate else source, a, "silent"
        )
        mask = original.a.mask.copy()
        marks = {X: 1, MID[0]: 2, MID[1]: 4}
        if mode != "local":
            marks[W if mode == "replace" else Y] = 8
        stock, hand = original.a.stock.copy(), original.a.hand.copy()
        clocks = [ids[OPEN], ids[CLOSE[0]]]
        pulse = [ids[source]] * 3
        if mode == "vacant" or imitate:
            stock[ids[X]] = 0
        if imitate:
            del marks[X]
            for j, v in enumerate((32670733, 32670739)):
                marks[INPUTS[j]] = 1
                stock[ids[MID[j]]] = 0
                stock[ids[v]] = 1
                hand[ids[v]] = physical.chart(v).index(MID[j])
                clocks.append(ids[v if i == j else MID[j]])
            pulse = [ids[INPUTS[a]]]
        for u, m in marks.items():
            assert mask[ids[u]] == 0
            mask[ids[u]] = m
        if not imitate:
            assert all(mask[ids[s]] == 0 for s in INPUTS)
        base = physical.Settlement(
            replace(original.a, stock=stock, mask=mask, hand=hand)
        ).advance()
        assert len(clocks + pulse) == 5
        flight = physical.reserve(base, clocks + pulse)
        delayed = mode == "late" or imitate
        trigger = ids[CLOSE[2] if imitate else rig["DELAY"]]
        physical.advance_reserved(
            flight, clocks if delayed else clocks + pulse, limit=0
        )
        old = 0
        readings = []
        sites = {j: u for u, j in ids.items()}

        # Page slots 0 and 1 correspond to source pairs {0,1} and {0,2}.
        def stamp(u):
            raw = int(flight.page[ids[u], a])
            if not raw:
                return None
            credit, j = divmod(raw, 1 << 32)
            return [sites[j - 1], credit]

        while not flight.settled:
            flight.advance(limit=1)
            if delayed and flight.credit[trigger]:
                assert flight.credit[trigger] == 1 and not flight.credit[ids[X]]
                physical.advance_reserved(flight, pulse, limit=0)
                delayed = False
            now = int(flight.credit[ids[W]])
            if now != old:
                assert now == old + 1
                old = now
                readings.append(
                    dict(credit=now, page=stamp(W), mask=int(flight.mask[ids[W]]))
                )
        assert not delayed
        record = dict(
            marks=marks,
            books=read(flight, ids, roster),
            readings=readings,
            chain=[stamp(u) for u in (MID[a], Y, W)],
        )
        if imitate:
            record["grants"] = [[sites[j] for j in b] for b in (clocks, pulse)]
        cases[f"{mode}/{a}/{i}"] = record
    return dict(roster=roster, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes a new archive.")
    for stem, modes in (("books", MODES), ("control", ("imitate",))):
        data = run(3, modes)
        assert data == run(6, modes)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"{stem}.json.gz"
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(len(data["cases"]), stem, "cases on both collars.")
