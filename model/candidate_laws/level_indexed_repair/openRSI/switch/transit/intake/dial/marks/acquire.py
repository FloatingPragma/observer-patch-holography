"""Repeat the moved purchases with eight passive registrations and retain the opening."""

from dataclasses import replace
from gzip import GzipFile, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
MARK = run_path(str(HERE.parents[1] / "marks.py"))
NATIVE = MARK["LAB"]["NATIVE"]
LAB = NATIVE["LAB"]
PAIRS = [
    (2, 233),
    (20, 233),
    (52, 233),
    (110, 233),
    (186, 233),
    (280, 233),
    (186, 37),
    (280, 37),
]


def trial(pair, priority, reverse, reference):
    physical = LAB["prepare"](202, seed=1477)
    stock = np.zeros_like(physical.stock)
    stock[list(LAB["layers"](physical))] = 1
    if priority:
        physical.priority[27] = physical.priority[27, ::-1].copy()
    mesh, ix = NATIVE["swap"](
        replace(physical, stock=stock, mask=np.zeros_like(physical.mask)), *pair
    )
    assert ix[pair[0]] == 0 and ix[pair[1]] == mesh.bea
    assert all(mesh.address(ix[u]) == physical.address(u) for u in range(mesh.sink))

    def keyed(funds):
        return {int(ix[int(u)]): n for u, n in funds.items()}

    def clear(parent, funds):
        grants = keyed(funds)
        run = LAB["reserve"](parent, grants)
        LAB["advance_reserved"](run, grants, reverse=reverse)
        assert run.settled and not run.remaining
        return run

    # Same q97 opening as listener_native.py, with books kept before the cut too.
    bank = clear(LAB["Settlement"](mesh).advance(), {5: 97})
    stop = bank.credit[ix[18]]
    bank = LAB["reserve"](bank, keyed({9: 1, 18: 1}))
    LAB["advance_reserved"](bank, keyed({9: 1}), limit=0)
    while bank.credit[ix[18]] == stop:
        assert not bank.settled
        bank.advance(limit=1, reverse=reverse)
    LAB["advance_reserved"](bank, keyed({18: 1}), reverse=reverse)
    assert bank.settled and not bank.remaining
    opened = clear(bank, {0: 1})
    before, fronts = {}, {}
    for key in ("A", "B"):
        label = MARK[key]
        row = NATIVE["SOURCE"][label]
        funds = {
            u: n
            for u, n in zip(
                (5, 12, 25, 35, 27), map(int, label.split(",")), strict=True
            )
            if n
        }
        cut = clear(clear(opened, funds), {7: 1})
        assert cut.credit[ix[18]] == 57
        start = cut.credit + cut.debit
        before[key] = {
            str(ix[h]): cut.words(h).tobytes().hex() for h in np.flatnonzero(start)
        }
        assert before[key].keys() <= row["roster"].keys()
        for name, entry in row["start"].items():
            h = ix[int(name)]
            assert [cut.credit[h], cut.debit[h], cut.stock[h], cut.hand[h]] == entry
        grants = {int(h): q for h, q in row["collar"]["grants"].items()}
        grants[46] -= 1
        grants[14] += 1
        result = clear(cut, grants)
        words = {
            str(ix[h]): result.words(h)[start[h] :].tobytes().hex()
            for h in np.flatnonzero(result.credit + result.debit != start)
        }
        assert words == reference[key]["words"]
        extra = {}
        for name in words.keys() - row["roster"].keys():
            u = int(name)
            at_cut = [
                int(v[ix[u]]) for v in (cut.credit, cut.debit, cut.stock, cut.hand)
            ]
            extra[name] = [
                physical.near[u].tolist(),
                physical.priority[u].tolist(),
                at_cut,
            ]
        assert extra == reference[key]["extra"]
        assert (
            int(result.stock[mesh.sink] - cut.stock[mesh.sink])
            == reference[key]["loss"]
        )
        fronts[key] = {
            str(v): result.front[side, : result.credit[ix[v]]].tolist()
            for side, v in enumerate(pair)
        }
    return before, fronts


def main():
    raw = decompress((HERE.parents[1] / "marks.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    records = {}
    for mode, reference in json.loads(raw).items():
        cases = records[mode] = {}
        for pair in PAIRS:
            opening, marks = trial(pair, mode == "1", False, reference)
            assert (opening, marks) == trial(pair, mode == "1", True, reference)
            assert cases.setdefault("opening", opening) == opening
            cases["-".join(map(str, pair))] = marks
            print(mode, pair, "Both purchases and both orders agree.", flush=True)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "records.json.gz"
    if sys.argv[1:] and not path.exists():
        with (
            path.open("xb") as f,
            GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z,
        ):
            z.write(raw)
    assert decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes an absent archive once.")
    main()
