"""Decode pulse dates and spendable work from two locally dated books."""

from collections import Counter
from fractions import Fraction
from math import comb
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
load, paired = OLD["load"], OLD["paired"]
D, S, W, C, P = 160, 417, 1601, 1606, 320
STANDARD = {
    "single": [],
    "six": list(range(6, 37, 6)),
    "thirteen": list(range(13, 79, 13)),
    "irregular": [1, 17, 18, 19, 35, 36],
}
GATES = (0, 18, 36, 39, 78)


def contacts(u, word, rosters):
    peers = rosters[str(u)]
    for byte in bytes.fromhex(word):
        assert 0 <= byte < 6
        yield (u, peers[byte]) if byte < 3 else (sorted(peers)[byte - 3], u)


def dates(events, pilot, signal):
    ticks = 0
    measured = []
    for e in events:
        if e == pilot:
            ticks += 1
        if e == signal:
            measured.append(ticks)
    assert ticks == 78
    return measured


def task_price(book, roster):
    pairs = paired(book, roster)
    seq = list(contacts(W, book[str(W)], roster))
    assert all(e == (W, (1984, 160, 1606)[j % 3]) for j, e in enumerate(seq))
    assert len(seq) == pairs.total()
    return len(seq)


def verify():
    data = load(HERE / "books.json.gz")
    prior = load(HERE.parent / "books.json.gz")["cases"]
    r = data["rosters"]
    cases = data["cases"]
    observations = {}
    for key, entry in cases.items():
        origin, program = key.split("/")
        assert entry["capture"] == prior[f"{origin}/0"]["capture"]
        assert entry["start"] == {u: entry["capture"].get(u, "") for u in r}
        final = entry["final"]
        assert all(final[u].startswith(p) for u, p in entry["start"].items())
        suffix = {u: final[u][len(p) :] for u, p in entry["start"].items()}
        baseline = origin != "blank"
        measured_in = dates(contacts(S, suffix[str(S)], r), (P, S), (S, D))
        output = dates(contacts(W, suffix[str(W)], r), (C, W), (D, W))
        assert measured_in == STANDARD[program]
        issued = ([0] if baseline else []) + measured_in
        assert output == issued[::3]
        all_pairs = paired(suffix, r)
        exp = Counter()
        for u, n in ((P, 78), (C, 78), (S, len(measured_in))):
            for v in r[str(u)]:
                exp[u, v] += n
        for j in range(len(issued)):
            exp[D, (W, S, 167)[j % 3]] += 1
        assert all_pairs == +exp
        readings = {}
        for t in GATES:
            panel = entry["work"][str(t)]
            pre = task_price(panel["before"], r)
            post = task_price(panel["after"], r)
            if t == 0:
                assert task_price(panel["plusTwo"], r) == post + 2
            assert pre == t + sum(u < t for u in output)
            assert post == t + sum(u <= t for u in output)
            assert panel["dates"] == [post, 0]
            readings[t] = post - pre
        observations[key] = (output, readings)
    for origin in ("flight", "replacement", "deposit"):
        assert observations[f"{origin}/single"] == (
            [0],
            {t: int(t == 0) for t in GATES},
        )
        assert observations[f"{origin}/six"][0] == [0, 18, 36]
    assert observations["blank/single"][0] == []
    assert observations["blank/six"][0] == [6, 24]
    assert (
        observations["flight/thirteen"][0]
        == observations["replacement/thirteen"][0]
        == [0, 39, 78]
    )
    fast = cases["flight/six"]
    for key in ("flight/irregular", "replacement/six", "deposit/six"):
        assert cases[key]["final"][str(W)] == fast["final"][str(W)]
        assert cases[key]["work"] == fast["work"]
    assert cases["flight/irregular"]["final"][str(S)] != fast["final"][str(S)]
    for period in (6, 13):
        assert comb(3 * period - 1, 2) ** 2 == {6: 18496, 13: 494209}[period]
    rates = Fraction(1, 6), Fraction(1, 13)
    scale = 2 / sum(rates)
    assert [abs(1 - scale * f) for f in rates] == [Fraction(7, 19)] * 2
    print(
        "1601 received and could spend one extra task at pilot dates 0,18,36 or 0,39,78; each off-band price difference is zero."
    )
    print(
        "The single flight and direct local work enable the same first task. 18,496 seven-pulse schedules share the faster output dates; 494,209 share the slower dates."
    )
    print(
        "Common proportional rate-to-work scale on the two measured repetition rates has minimum worst error 7/19 grant."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
