"""Reverse only the counting station's intake priority and repeat the paid power test."""

import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
mounted = runpy.run_path(str(HERE / "acquire.py"))
probe = mounted["probe"]
SOURCE = mounted["SOURCE"]


def science(case, n):
    arm = case["arms"][n]
    return [*case["prefix"], arm["launch"], *arm["flight"]]


def acquire(width):
    old = json.loads(gzip.decompress((SOURCE / "books.json.gz").read_bytes()))
    _, u, t, b, *_ = old["guides"][0]
    marker = min(
        v
        for v in mounted["chart"](b)
        if v != t and not mounted["physical"].drain(v // 2)
    )
    reports = {}
    rosters = [{}, {}]

    def listen(key, bank, ids, group, roster):
        index, priority, _, _, n = key.split("/")
        if index != "0" or n != "4":
            return
        slot = 3 + list(roster[t][1]).index(u)
        power, _ = mounted["pickup"](bank.words(ids[t]), slot)
        reports[key] = mounted["transmit"](
            bank,
            ids,
            t,
            b,
            marker,
            power > mounted["CUTS"]["high"],
            rosters[int(priority)],
        )

    new = probe["run"](width, on_clear=listen, reverse_priority_at=t)
    changed = {}
    for key in reports:
        _, order, _, _, dose = key.split("/")
        case = key.rsplit("/", 1)[0]
        before = science(old["cases"][case], dose)
        after = [
            {str(v): book for v, book in cut.items()}
            for cut in science(new["cases"][case], dose)
        ]
        assert len(before) == len(after)
        for x, y in zip(before, after):
            assert {v: w for v, w in x.items() if v != str(t)} == {
                v: w for v, w in y.items() if v != str(t)
            }
        changed[key] = after
        payers = new["rosters"][int(order)][t][1]
        assert list(payers) == old["rosters"][int(order)][str(t)][1][::-1]
    assert len(reports) == 8
    return dict(science=changed, reports=reports, rosters=rosters)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    data = acquire(4)
    assert data == acquire(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "priority.json.gz"
    if "--record" in sys.argv:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Matched 8 new readouts after reversing only T's local priority.")
