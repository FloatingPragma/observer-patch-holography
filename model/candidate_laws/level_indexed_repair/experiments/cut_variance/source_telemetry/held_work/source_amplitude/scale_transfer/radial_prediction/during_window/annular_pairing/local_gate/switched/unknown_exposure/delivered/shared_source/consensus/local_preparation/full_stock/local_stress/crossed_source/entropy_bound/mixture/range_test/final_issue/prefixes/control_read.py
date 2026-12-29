"""Check all local restoration and immediate-return comparisons against the prefix books."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def run(fin):
    dec = run_path(str(fin.parent / "read.py"))
    analyse = run_path(str(HERE / "read.py"))["readings"]

    def load(file):
        with gzip.open(file, "rt") as f:
            return json.load(f)

    main = load(HERE / "books.json.gz")
    control = load(HERE / "controls.json.gz")
    parent = load(fin / "books.json.gz")
    # The per-issue acquisition reproduces both endpoints' complete probe records
    # at the earlier whole-turn cuts. No unseen new stage is used to set the dates.
    for m in ("10", "11"):
        for j, label in ((0, "93"), (-1, "94")):
            new, prior = main[m]["prefixes"][j], parent[m]["arms"][label]
            assert new["origins"] == prior["origins"] and new["words"] == prior["words"]
    out = {}
    for key, row in control.items():
        m, j = key.split("/")
        j = int(j)
        source = main[m]["prefixes"]
        prompt = row["prompt"]
        v = analyse(prompt, dec)[7]
        prompt_dates = v
        base = analyse(source[j], dec)[7]
        assert v["caller"] == [1971, 1972] and v["responder"] == [1988, 1988]
        assert (
            base["caller"][0] == v["caller"][0]
            and base["responder"][0] == v["responder"][0]
        )
        assert v["tickets"][0] == base["tickets"][0] == [45, 0, 659]
        for h, kind in ((45, "send"), (66, "receive")):
            origin = source[j]["origins"][str(h)]
            logs = [
                dec["decode"](z["words"][str(h)], origin, h)
                for z in (source[j], prompt)
            ]

            def onset(log):
                return next(
                    i
                    for i, e in enumerate(log)
                    if e["kind"] == kind
                    and e["peer"] == 111 - h
                    and e["ticket"][0] == 45
                    and e["ticket"][-1] == 659
                )

            stop = onset(logs[0]) + 1
            assert stop == onset(logs[1]) + 1 and logs[0][:stop] == logs[1][:stop]
        res = {}
        for h, cycle in row["cycles"].items():
            h = int(h)
            assert cycle["grants"] == 3
            instruments = cycle["probes"]
            assert instruments[0] == instruments[3] and len(instruments) == 4
            assert (
                len(cycle["marks"]) == 3
                and len({r["recipient"][0] for r in cycle["marks"]}) == 3
            )
            for i, t in enumerate(cycle["marks"]):
                u, k, n, clock, b = t["sender"]
                v, c, rx = t["recipient"]
                assert u == h and b & 7 == k and b >> 3 == rx >> 3
                if i:
                    assert k == (cycle["marks"][i - 1]["sender"][1] + 1) % 3
            assert instruments[0]["words"] == source[j]["words"]
            if m == "11" and j in (52, 60, 72):
                assert cycle["marks"][0] == source[j + 1]["contact"]
                assert all(
                    instruments[1][s] == source[j + 1][s] for s in ("origins", "words")
                )
            values = []
            for p in instruments:
                v = analyse(p, dec)[7]
                assert v["responder"] == [1988, 1990] and v["caller"][0] == 1971
                values.append(v["caller"][1] - v["caller"][0])
            res[h] = dict(
                creditedHomes=[r["recipient"][0] for r in cycle["marks"]],
                callerIntervals=values,
            )
        out[key] = dict(immediateSeventh=prompt_dates, extraTurns=res)
    assert set(out) == {
        "10/0",
        "10/76",
        "11/0",
        "11/52",
        "11/53",
        "11/60",
        "11/61",
        "11/72",
        "11/73",
        "11/84",
    }
    expect = {
        "10/76": {9: [3, 3, 3, 3], 19: [3, 2, 3, 3]},
        "11/52": {9: [3, 2, 2, 3]},
        "11/60": {9: [2, 3, 3, 2]},
        "11/72": {19: [3, 2, 2, 3]},
        "11/84": {9: [2, 2, 2, 2], 19: [2, 2, 2, 2]},
    }
    for k, values in expect.items():
        assert {
            h: c["callerIntervals"] for h, c in out[k]["extraTurns"].items()
        } == values
    return out


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--parent", type=Path, default=HERE.parent)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    target = HERE / "control-readings.json"
    raw = json.dumps(run(a.parent), sort_keys=True, indent=2) + "\n"
    if a.record:
        target.write_text(raw)
    assert raw == target.read_text()
    print(
        "Verified seven independently funded payer turns and ten immediate seventh responses."
    )
