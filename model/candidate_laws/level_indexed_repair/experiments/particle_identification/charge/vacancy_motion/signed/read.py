"""Score all local charge increments independently of the predicted charge flow."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
lab = runpy.run_path(str(PI / "joint/recurring_charge/read.py"))
meter, assay, decode, signed = (
    lab[k] for k in ("meter", "assay", "read_books", "signed")
)


def load(path):
    with gzip.open(path) as stream:
        return json.load(stream)


def bilateral(frame, roster, u, v):
    local, paid = decode(frame, roster)
    assert paid == {(u, v, 0): 1} and local == {u: [("out", v, 0)], v: [("in", u, 0)]}


def inventory(cut, roster, q, offset, sites):
    angles = assay(cut["assay"], roster, offset)
    measured = {}
    for u, series in zip(sites, cut["prices"], strict=True):
        cost = len(series) - 1
        assert cost in (1, 2) and series[:-1] == [{"status": 8, "books": {}}] * cost
        assert series[-1]["status"] == 0
        _, paid = decode(series[-1]["books"], roster)
        ((source, target, tag),) = paid
        assert source == u and tag == 0 and paid[(u, target, 0)] == 1
        assert angles[u] == offset[u][roster[str(u)][0].index(target)]
        measured[u] = 2 - cost
    # Every other stock has the same one resident on these settled cuts. The
    # independent science reconstruction below checks this on every active site.
    value = {u: signed(angles[u] + q.get(u, 0) * measured.get(u, 1)) for u in offset}
    return measured, value


def main():
    first = load(PI / "joint/pair_line/ring/books.json.gz")
    calibration = load(PI / "joint/recurring_charge/books.json.gz")
    new = load(HERE / "books.json.gz")
    assert set(new) == {"0/0", "1/0", "0/1", "1/1"}
    ring = first["ring"][1:] + first["ring"][:1]
    rim = first["rim"][1:] + first["rim"][:1]
    a, i, b, k, c, v = ring
    d = rim[-1]
    sp, final_pilot = 32674318, 32670723
    stops = (a, b, c, d)
    pilots = (*rim[::2], final_pilot)
    witnesses = (i, k, v, final_pilot)
    sites = (*ring, d, sp)
    for p, roster in enumerate(first["rosters"]):
        q, offset = meter(roster, calibration["support"], calibration["reporters"])
        assert len(q) == 36 and len(offset) == 85
        assert [signed(q.get(u, 0)) for u in (*ring, d, sp)] == [
            -1,
            0,
            1,
            0,
            -1,
            0,
            -1,
            -1,
        ]
        for balanced in (0, 1):
            outputs = []
            for missing, row in enumerate(new[f"{p}/{balanced}"]):
                holes = {b, c, d}
                if missing:
                    holes.add(a)
                elif balanced:
                    holes.add(sp)
                assert set(row["holes"]) == holes and len(row["cuts"]) == 4
                load_delta = Counter({u: -1 for u in holes})
                flow = Counter({u: -q.get(u, 0) for u in holes})
                credits = Counter()
                readings = []
                for step, cut in enumerate(row["cuts"]):
                    route = []
                    if step:
                        u = pilots[step - 1]
                        load_delta[u] += 1
                        flow[u] += q.get(u, 0)
                        route = [u, stops[step - 1]]
                        if not missing:
                            route.extend([witnesses[step - 1], stops[step]])
                    for f, (u, w) in zip(
                        cut["science"], zip(route, route[1:]), strict=True
                    ):
                        bilateral(f, roster, u, w)
                        assert load_delta[u] >= 1
                        load_delta[u] -= 1
                        load_delta[w] += 1
                        flow[u] -= q.get(w, 0)
                        flow[w] += q.get(w, 0)
                        credits[w] += 1
                    stock, local = inventory(cut, roster, q, offset, sites)
                    assert {u: s - 1 for u, s in stock.items() if s != 1} == {
                        u: n for u, n in load_delta.items() if n
                    }
                    target, pilot = stops[step], pilots[step]
                    task = cut["prices"][sites.index(target)][-1]
                    bilateral(task["books"], roster, target, witnesses[step])
                    assert len(cut["probe"]) == 2 - missing
                    bilateral(cut["probe"][0], roster, pilot, target)
                    assert credits[target] + 1 == (1 if missing or not step else 2)
                    if not missing:
                        bilateral(cut["probe"][1], roster, target, witnesses[step])
                    readings.append((stock, local, flow.copy()))
                outputs.append(readings)
            for step, (full, short) in enumerate(zip(*outputs, strict=True)):
                target = stops[step]
                f, fl, ff = full
                s, sl, sf = short
                assert {u: s[u] - f[u] for u in sites if s[u] != f[u]} == {
                    target: -1,
                    **({sp: 1} if balanced else {}),
                }
                measured = {u: n for u in offset if (n := signed(sl[u] - fl[u]))}
                predicted = {
                    u: n for u in sf.keys() | ff.keys() if (n := signed(sf[u] - ff[u]))
                }
                assert measured == predicted
                expected = {a: 1, **({sp: -1} if balanced else {})}
                for u, n in ((i, 1), (b, -1), (k, -1), (c, 1), (v, -1), (d, 1))[
                    : 2 * step
                ]:
                    expected[u] = n
                assert measured == expected
                region = {target, *roster[str(target)][0]}
                assert sp not in region
                two = region | {w for u in region for w in roster[str(u)][0]}
                assert len(region) == 4 and len(two) == 10 and sp not in two
                assert (a in region) == (step == 0) and a in two
                assert (
                    signed(sum(measured.get(u, 0) for u in two)) == (1, 1, 0, -1)[step]
                )
                centre = measured[target]
                radius_one = signed(sum(measured.get(u, 0) for u in region))
                outside = signed(sum(n for u, n in measured.items() if u not in region))
                outside_target = signed(
                    sum(n for u, n in measured.items() if u != target)
                )
                assert outside_target == signed((0, -1, 0, 0)[step] - balanced)
                assert (centre, radius_one, outside) == (
                    (1, -1, 1, 1)[step],
                    int(step == 0),
                    int(step > 0) - balanced,
                )
                assert signed(sum(measured.values())) == 1 - balanced
    print(
        "Shortage price 2 vs 1 at all four stops. Local ternary readings: +1,-1,+1,+1."
    )
    print("Closed one-contact regions: +1,0,0,0; outside: 0,+1,+1,+1 (isolated).")
    print("Two-contact regions: +1,+1,0,-1. Each moving stop is two contacts from A.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
