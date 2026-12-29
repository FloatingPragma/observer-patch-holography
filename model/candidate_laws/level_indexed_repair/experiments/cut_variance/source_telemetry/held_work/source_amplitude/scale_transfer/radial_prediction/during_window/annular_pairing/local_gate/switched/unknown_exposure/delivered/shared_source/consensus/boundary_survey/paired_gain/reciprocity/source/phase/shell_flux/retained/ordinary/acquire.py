"""Read a funded neighbouring receiver and a retained local balance under ordinary service."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent
N = 24


def prices(bank, h, reserve, rig):
    clone = reserve(bank, {})
    mark = rig["point"](clone)
    while True:
        try:
            rig["pay"](clone, array("i", [h]))
        except RuntimeError as e:
            assert str(e) == "native payment failed (8)"
            break
    return rig["since"](clone, mark)


def run(phase):
    survey = run_path(str(phase.parents[3] / "acquire.py"))
    rig = survey["rig"]
    reserve = survey["radial"]["reserve"]
    shape = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/10/annulus")
    out = {}
    for arm, m, parent, *_ in survey["prefix"]["prepared_frames"]():
        if arm != "annulus" or m not in (10, 11):
            continue
        initial = reserve(parent, {4: 1})
        start = rig["point"](initial)
        rig["take"](initial, {4: 1}, limit=0)
        survey["move"](initial, {4: 1}, stop=24, ring=shape)
        assert int(initial.credit[24]) == 2382
        assert int(initial.credit[24] + initial.debit[24]) == 5656
        opening = rig["point"](initial)
        out[m] = {"delivery": rig["since"](initial, start), "cases": {}}
        for p in (0, 1):
            banks = []
            for s in (0, 1):
                grants = {h: n for h, n in [(24, s), (97, p)] if n}
                b = reserve(initial, grants)
                rig["take"](b, grants, limit=0)
                banks.append(b)
                assert np.array_equal(b.progress, initial.progress)
                pre = prices(b, 24, reserve, rig)
                assert len(bytes.fromhex(pre["24"])) == 473 + s
                out[m]["cases"][f"{s}/{p}"] = {"beforePrice": pre}
            lo, hi = banks
            for _ in range(N):
                for b in banks:
                    rig["take"](b, {}, limit=1)
                assert np.array_equal(lo.sent, hi.sent) and np.array_equal(
                    lo.hand, hi.hand
                )
                assert (
                    np.flatnonzero(lo.stock != hi.stock).tolist() == [24]
                    and hi.stock[24] == lo.stock[24] + 1
                )
            words = rig["since"](lo, opening)
            assert words == rig["since"](hi, opening)
            out[m]["cases"][f"0/{p}"]["words"] = words
            for s, b in enumerate(banks):
                after = prices(b, 24, reserve, rig)
                out[m]["cases"][f"{s}/{p}"]["afterPrice"] = after
            origins = {}
            for h in words:
                u = int(h)
                origins[h] = dict(
                    page=int(opening[u]),
                    credit=int(initial.credit[u]),
                    sent=list(map(int, initial.sent[u])),
                    near=list(map(int, initial.near[u])),
                    priority=list(map(int, initial.priority[u])),
                )
            out[m]["cases"][f"0/{p}"]["origins"] = origins
            # The only possible first difference is an issue at 24. Search it on
            # the ordinary native lower bank, then advance its matched copy in bulk.
            halves = 0
            while not lo.settled:
                if lo.progress[0] % 2 == 24 % 2 and lo.stock[24] <= 3:
                    break
                rig["take"](lo, {}, limit=1)
                halves += 1
            assert not lo.settled
            rig["take"](hi, {}, limit=halves)
            assert np.array_equal(lo.sent, hi.sent)
            assert (
                np.flatnonzero(lo.stock != hi.stock).tolist() == [24]
                and hi.stock[24] == lo.stock[24] + 1
            )
            before = {
                u: (int(lo.credit[u]), int(lo.debit[u]))
                for u in (24, *map(int, lo.near[24]))
            }
            assert np.array_equal(lo.credit, hi.credit) and np.array_equal(
                lo.debit, hi.debit
            )
            for u in np.flatnonzero(lo.credit + lo.debit):
                assert np.array_equal(lo.words(int(u)), hi.words(int(u)))
            mid = rig["point"](lo)
            endprice = [prices(b, 24, reserve, rig) for b in banks]
            for b in banks:
                rig["take"](b, {}, limit=1)
            changes = np.argwhere(lo.sent != hi.sent)
            assert changes.shape == (1, 2) and int(changes[0, 0]) == 24
            door = int(changes[0, 1])
            v = int(lo.near[24, door])
            assert (
                np.flatnonzero(lo.stock != hi.stock).tolist() == [v]
                and hi.stock[v] == lo.stock[v] + 1
            )
            assert int(hi.sent[24, door]) == int(lo.sent[24, door]) + 1
            peerSlot = lo.priority[v].tolist().index(24)
            windows = []
            for b in banks:
                windows.append(
                    {h: b.words(h)[int(mid[h]) :].tobytes().hex() for h in (24, v)}
                )
            shared = [int(lo.credit[24]), int(lo.credit[v]), int(hi.credit[v])]
            out[m][f"firstDifference/{p}"] = dict(
                lastMatchedPrice=endprice,
                peer=v,
                door=door,
                slot=peerSlot,
                ordinal=int(hi.sent[24, door]),
                before=before,
                windows=windows,
                endCredits=shared,
                setupHalfIndex=N + halves + 1,
            )
            print(
                m,
                p,
                "first difference",
                N + halves + 1,
                v,
                int(hi.sent[24, door]),
                shared,
                flush=True,
            )
        if m == 11:
            break
    return out


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--phase", type=Path)
    cli.add_argument("--record", action="store_true")
    a = cli.parse_args()
    if not __debug__:
        cli.error("Run with assertions.")
    phase = a.phase or next(p for p in HERE.parents if p.name == "phase")
    raw = json.dumps(
        run(phase.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if a.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Verified all eight ordinary source/probe arms.")
