"""Score W's two receipts and audit their complete bilateral payment paths."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHARGE = HERE.parents[2]
geometry = runpy.run_path(str(CHARGE / "neighbourhood" / "check.py"))
contacts, working, calibrate = (
    geometry[k] for k in ("contacts", "working", "calibrate")
)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def visible(cuts, w, roster):
    """W knows its local payer and payee corresponding to each ticket."""
    doors, payers = roster[str(w)]
    return [
        ("out", doors[k]) if k < 3 else ("in", payers[k - 3])
        for cut in cuts
        for k in bytes.fromhex(cut.get(str(w), ""))
    ]


def validate_route(rig):
    s, u, t, b, w, z, p, r, y, end = rig["group"]
    j, h, k, path = (rig[name] for name in ("join", "helper", "turn", "path"))
    x = path[0]
    assert set(contacts(s)) == {u, j, h} and set(contacts(u)) == {s, t, x}
    assert set(contacts(j)) == {s, k, w} and set(contacts(w)) == {j, end, b}
    assert path[-1] == end and len(path) == len(set(path)) == 14
    forbidden = (set(rig["group"]) | {j, h, k}) - {end}
    assert set(path).isdisjoint(forbidden)
    assert all(working(v) for v in (*rig["group"], j, h, k, *path))
    assert all(v in contacts(a) for a, v in zip(path, path[1:]))
    # Independent reverse breadth-first balls. X first appears at distance 13.
    ball = {end}
    for _ in range(13):
        assert x not in ball
        ball |= {
            n for v in ball for n in contacts(v) if working(n) and n not in forbidden
        }
    assert x in ball


def audit(row, rig, roster, previous, old_roster, setting, gap, q):
    s, u, t, b, w, z, p, r, y, end = rig["group"]
    j, h, k, path = (rig[name] for name in ("join", "helper", "turn", "path"))
    funded_source = setting != "five"
    via_join = setting == "full"
    residents = {s, u, b, w, z, p, r, y, k, *path[1:]}
    residents -= {"K": {k}, "D": {end}, "intact": set()}[gap]
    assert sorted(residents) == row["residents"]
    grants = [s if funded_source else u] + [u] * 4
    assert grants == row["grants"]
    stock = Counter(residents)
    stock.update(grants)
    signed = Counter({v: n * q.get(v, 0) for v, n in Counter(grants).items()})
    turns, credits = Counter(), Counter()
    first = {
        s: contacts(s)[(contacts(s).index(u) + 1) % 3],
        u: contacts(u)[(contacts(u).index(s) + int(setting == "turn")) % 3],
        t: b,
        b: t,
        w: j,
        z: p,
        p: r,
        r: y,
        y: b,
        j: s,
        h: s,
        k: j,
        end: w,
        **dict(zip(path, path[1:])),
    }
    reached = False
    trace = []
    downstream = {str(v): [] for v in rig["group"][2:]}
    for n, cuts in enumerate(row["cuts"]):
        if not reached:
            assert cuts == previous["cuts"][n]["entries"]
            assert all(roster[name] == old_roster[name] for name in cuts)
            for name in downstream:
                downstream[name].extend(bytes.fromhex(cuts.get(name, "")))
        sent, got = Counter(), Counter()
        stamps = {}
        for name, raw in cuts.items():
            v = int(name)
            doors, payers = roster[name]
            for letter in bytes.fromhex(raw):
                assert letter < 6
                if letter < 3:
                    start = doors.index(first[v]) if v in first else 0
                    assert letter == (start + turns[v]) % 3
                    turns[v] += 1
                    dst = doors[letter]
                    sent[v, dst] += 1
                    stamps[v, dst] = (credits[v], credits[v] + turns[v])
                else:
                    got[payers[letter - 3], v] += 1
                    credits[v] += 1
        assert sent and sent == got
        (lane,) = {a % 2 for a, dest in sent}
        assert Counter(a for a, dest in sent.elements()) == {
            v: min(3, balance - 1)
            for v, balance in stock.items()
            if v % 2 == lane and balance > 1
        }
        for (v, dest), count in sent.items():
            stock[v] -= count
            stock[dest] += count
            signed[v] -= count * q.get(dest, 0)
            signed[dest] += count * q.get(dest, 0)
        assert min(stock.values()) >= 0 and sum(stock.values()) == len(residents) + 5
        if reached:
            ((v, dest),) = sent
            assert sent[v, dest] == 1
            trace.append((v, dest, *stamps[v, dest]))
        elif credits[w] == 1:
            reached = True
            assert {v for v in stock if stock[v] > 1} == {w} and stock[w] == 2
            expected = {w: q[w]}
            if not via_join:
                expected[s] = -q[w] % 3
            if setting == "turn":
                expected[u] = q[w]
            assert {v: a % 3 for v, a in signed.items() if a % 3} == expected
        assert sum(signed.values()) % 3 == (q[s] if funded_source else 0)
    assert reached
    expected_path = [w, j, s, h, s, j, k, j, w] if via_join else [w, j, s, u, *path, w]
    dark = (via_join and gap == "K") or (not via_join and gap == "D")
    if dark:
        stopped_at = k if via_join else end
        expected_path = expected_path[: expected_path.index(stopped_at) + 1]
        assert row["cleared"] and max(stock.values()) == 1 and stock[stopped_at] == 1
    else:
        assert not row["cleared"] and stock[w] == 2
        assert all(n <= 1 for v, n in stock.items() if v != w)
        assert signed[w] % 3 == 2 * q[w] % 3
        assert trace[-1][2:] == ((4, 7) if via_join else (1, 2))
    assert [entry[:2] for entry in trace] == list(zip(expected_path, expected_path[1:]))
    local = visible(row["cuts"], w, roster)
    assert local[:2] == [("in", b), ("out", j)]
    if dark:
        assert len(local) == 2
    else:
        assert len(local) == 3 and local[2][0] == "in"
        assert (local[2][1] == local[1][1]) == via_join
        assert local[2][1] == (j if via_join else end)
    if not via_join:
        assert trace[2][:3] == (s, u, 2 if setting == "turn" else 3)
    return downstream, dark, local, [entry[:2] for entry in trace]


def main():
    data = load(HERE / "books.json.gz")
    held = load(HERE / "held.json.gz")
    base = {
        arm: load(HERE.parent / filename)
        for arm, filename in (("full", "books.json.gz"), ("five", "neutral.json.gz"))
    }
    q, _ = calibrate(load(CHARGE / "books.json.gz"))
    assert len(data["rigs"]) == 6 and len(data["cases"]) == 72
    assert held["rigs"] == data["rigs"] and len(held["cases"]) == 12
    signs, outcomes = Counter(), Counter()
    for i, rig in enumerate(data["rigs"]):
        validate_route(rig)
        signs[q[rig["group"][0]]] += 1
        for priority, roster in enumerate(data["rosters"]):
            for name, (sides, payers) in roster.items():
                assert tuple(sides) == contacts(int(name))
                assert payers == sorted(
                    (v for v in sides if working(v)), reverse=bool(priority)
                )
            for gap in ("intact", "K", "D"):
                seen = []
                for setting, archive in base.items():
                    prefix = f"{i}/{priority}/{setting}"
                    assert rig["group"] == archive["guides"][i]
                    early, dark, local, path = audit(
                        data["cases"][f"{prefix}/{gap}"],
                        rig,
                        roster,
                        archive["cases"][prefix],
                        archive["rosters"][priority],
                        setting,
                        gap,
                        q,
                    )
                    seen.append(early)
                    outcomes[dark] += 1
                    if gap == "intact" and setting == "five":
                        rotated = f"{i}/{priority}/turn"
                        other = audit(
                            held["cases"][rotated + "/intact"],
                            rig,
                            held["rosters"][priority],
                            base["full"]["cases"][rotated],
                            base["full"]["rosters"][priority],
                            "turn",
                            gap,
                            q,
                        )
                        assert other == (early, False, local, path)
                assert seen[0] == seen[1]
    assert signs == {1: 3, 2: 3} and outcomes == {False: 48, True: 24}
    print(
        "Six shortest paths, 72 funding and vacancy comparisons, all original prefixes verified."
    )
    print(
        "W's second payer identifies both intact inputs and the two working return controls."
    )
    print(
        "12 rotated signed preparations give the neutral control's full return route and W journal."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
