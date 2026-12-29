"""Verify paired native challenges, then join equal views by receiver and local credit."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
B = R["BASE"]
SITES = R["SITES"]


def read_probe(record, hands, station, credit, length, roster):
    words, log = record
    raw = R["unpack"](words)
    # The one excess has arrived. This observer funds one further unit.
    holdings = dict.fromkeys(SITES, 1)
    holdings[station] = 2
    _, final, exits, _, paid = R["join"](raw, roster, hands, holdings, {station: 1})
    assert set(final.values()) == {1} and sum(exits.values()) == 2
    assert log and log[0]["grantsSincePrevious"] == [1]
    for j, (x, event) in enumerate(zip(raw[station], log, strict=True)):
        side = x % 8
        peer = roster[station][0][side] if side < 3 else roster[station][1][side - 3]
        assert event["peer"] == (None if peer == 40 else [str(peer // 2), peer % 2])
        assert event["previous"] == length + j and event["packetLabels"] == x // 8
        assert event["kind"] == ("credit" if side >= 3 else "debit")
        credit += side >= 3
        assert event["clock"]["credit"] == credit
    return raw, log, paid


def audit():
    passive, paths = R["audit"]()
    setup = R["load"](B["PRIOR"] / "receipts.json.gz")["19"]
    roster, start, _ = B["measured_chart"](setup)
    trials = R["load"](HERE / "active.json.gz")
    rings = [list(R["panels"](roster, r)) for r in range(5)]
    groups = [defaultdict(list) for _ in rings]
    examples = {}
    total = 0
    for u, ((local, marks), cases) in enumerate(zip(paths, trials, strict=True)):
        for (v, t, prefix), (station, credit, first, second) in zip(
            marks, cases, strict=True
        ):
            assert (v, t) == (station, credit)
            hands = {
                i: (start[i] + sum(x % 8 < 3 for x in local[i][1][: prefix[i]])) % 3
                for i in SITES
            }
            length = len(bytes.fromhex(setup["cold"][str(v)])) + prefix[v]
            assert first == second
            raw, log, n = read_probe(first, hands, v, t, length, roster)
            total += n
            response = json.dumps(log, sort_keys=True)
            for region, views in zip(rings, groups, strict=True):
                key = (
                    v,
                    t,
                    response,
                    tuple((local[i], prefix[i], raw.get(i, b"")) for i in region[v]),
                )
                views[key].append(u)
            examples[u, v, t] = log
    pairs = []
    for blocks in groups:
        links = {}
        for (w, t, _, _), sources in blocks.items():
            for i, a in enumerate(sources):
                for b in sources[i + 1 :]:
                    links.setdefault((a, b), (w, t))
        pairs.append(links)
    assert all(set(a) <= set(b) for a, b in zip(pairs, passive))
    assert [len(p) for p in pairs] == [317, 189, 43, 11, 1]
    assert R["components"](pairs[0]) == [list(SITES)]
    assert R["route"](pairs[0]) == [(0, 2, 15, 91), (2, 1, 17, 93)]
    for a, b, v, t in R["route"](pairs[0]):
        assert examples[a, v, t] == examples[b, v, t] and len(examples[a, v, t]) == 10
    assert passive[0][20, 36] == (10, 97) and (20, 36) not in pairs[0]
    left, right = (examples[u, 10, 97] for u in (20, 36))
    assert left[:2] == right[:2]
    assert [x[2]["peer"] for x in (left, right)] == [["0", 1], ["9", 1]]
    assert all(
        x[2]["kind"] == "credit" and x[2]["clock"]["credit"] == 98
        for x in (left, right)
    )
    # Five surviving equalities span all outlet contrasts.
    tests = {
        (5, 16): (4, 99),
        (8, 25): (12, 92),
        (11, 14): (25, 77),
        (14, 29): (33, 55),
        (16, 27): (12, 92),
    }
    assert all(pairs[3][ij] == mark for ij, mark in tests.items())
    inv = B["inverse"]({u: v[0] for u, v in roster.items()}, SITES)
    V = [[inv[u][i] for i in R["OUT"]] for u in SITES]
    alg = run_path(str(HERE.parent / "transport.py"))
    matrix = [V[0]] + [alg["difference"](V[u], V[v]) for u, v in tests]
    det, X = alg["invert"](matrix)
    assert det == R["F"](-11, 55987200) and all(r[0] == 1 for r in X)
    assert pairs[4] == {(22, 35): (5, 99)}
    return total, [len(p) for p in pairs]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
