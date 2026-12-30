"""Decode a continuing pair of clocks from paid local words and measured funding cuts."""

from collections import Counter
from fractions import Fraction
import json
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
SITES, OUTLETS = F["SITES"], F["OUTLETS"]
REC = F["REC"]
NATIVE = F["R"]["NATIVE_RECORDS"]


def read_grants(panel, archive):
    funding = {(u, version) for u, version, n in archive["funding"] if n == 1}
    assert len(funding) == len(archive["funding"]) == archive["collector"]
    tapes = [bytes.fromhex(t) for t in archive["books"]]
    cuts = [0] * len(SITES)
    zeros = dict.fromkeys(SITES, 0)
    state = NATIVE["State"](zeros, dict.fromkeys(SITES, 1), zeros, zeros)
    history = {}
    grants = []
    for div in archive["cuts"]:
        words = {
            str(u): t[a:b].hex()
            for u, t, a, b in zip(SITES, tapes, cuts, div, strict=True)
        }
        assert all(
            0 <= a <= b <= len(t) for a, b, t in zip(cuts, div, tapes, strict=True)
        )
        # A one-unit cascade from a singly occupied preparation begins by
        # issuing at its payer; every subsequent working site begins by receiving.
        (payer,) = [
            u for u in SITES if words[str(u)] and bytes.fromhex(words[str(u)])[0] < 3
        ]
        funding.remove((payer, cuts[SITES.index(payer)]))
        initial = tuple(state.hand[h] for h in SITES)
        shot = dict(
            payer=payer,
            units=1,
            loss=1,
            words=words,
            credit=list(state.credit.values()),
            debit=list(state.debit.values()),
        )
        state, route = NATIVE["discharge"](panel, state, shot)
        assert state.stock == dict.fromkeys(SITES, 1)
        assert all(
            state.credit[u] + state.debit[u] == n
            for u, n in zip(SITES, div, strict=True)
        )
        for u, d in route:
            history[u] = d
        assert route[-1] in OUTLETS
        grants.append((initial, payer, route[-1], dict(history)))
        cuts = div
    assert (
        not funding
        and cuts == list(map(len, tapes))
        and len(grants) == archive["collector"]
    )
    return grants


def count_program(entries, spec):
    weights = dict(zip(SITES, spec["weights"], strict=True))
    assert [g[1] for g in entries] == spec["payers"]
    assert entries[0][:2] == entries[-1][:2] == (F["START"], 0)
    transitions = Counter()
    seen = {}
    rows = {d: Counter() for d in (0, 1)}
    inside = {d: Counter() for d in (0, 1)}
    for (s, u, mark, history), (t, v, outlet, _) in zip(entries, entries[1:]):
        transitions[s, u, v] += 1
        assert seen.setdefault((s, u), t) == t
        if mark[0] == 33:
            d = mark[1]
            rows[d][v, outlet] += 1
            inside[d][history[0], history[7]] += 1
    states = {s for s, _, _ in transitions}
    assert len(states) == 54 and len(transitions) == 54 * 16
    assert all(
        transitions[s, u, v] == weights[u] * weights[v]
        for s in states
        for u in SITES
        for v in SITES
    )
    for d in (0, 1):
        sky = [[rows[d][v, o] for o in OUTLETS] for v in SITES]
        joint = [[inside[d][i, j] for j in range(3)] for i in range(3)]
        assert {"outlets": sky, "lastDoors": joint} == spec["marks"][str(d)]
        hits = rows[d].total()
        entropy = -sum(n / hits * log(n / hits) for n in inside[d].values())
        print(
            "33 door",
            d,
            "marks",
            hits,
            "of",
            len(entries) - 1,
            "pair exposures; following donor 7:",
            sky[1],
            "last-door entropy",
            f"{entropy:.9f} nats",
        )
        assert Fraction(hits, len(entries) - 1) == Fraction(1, 6)


def main():
    archive = F["R"]["load"](HERE / "books.json.gz")
    plan = json.loads((HERE / "forecast.json").read_text())
    panel = F["R"]["load"](REC.parents[2] / "books.json.gz")["2026/1"]
    grants = read_grants(panel, archive)
    warm = len(F["WARM"])
    assert tuple(g[1] for g in grants[:warm]) == F["WARM"]
    assert set(grants[warm - 1][3]) == set(SITES)
    pos = warm
    for name in ("equal", "centre"):
        n = len(plan[name]["payers"])
        print(name)
        count_program(grants[pos : pos + n], plan[name])
        pos += n
        if name == "equal":
            assert [g[1] for g in grants[pos - 1 : pos + 5]] == [0] * 6
            pos += 5
    assert pos == len(grants) == 2227
    print(
        "2,214 adjacent pairs and both physical wraps decoded from 2,227 continuous grants."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
