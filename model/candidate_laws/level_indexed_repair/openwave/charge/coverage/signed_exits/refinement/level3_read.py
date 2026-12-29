"""Verify native contacts and the exact four-collector parity counterexample."""

import gzip
import json
from fractions import Fraction
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OBS = run_path(str(HERE / "read.py"))
local, sectors, labels, discard = (
    OBS[k] for k in ("local", "SECTORS", "PAYLOADS", "DISCARD")
)
SINK = 2560
DRAINS = {139, 396, 653, 910}


def match(books, roster, *, first=False):
    for u, (near, _) in roster.items():
        for k, v in enumerate(near):
            sent = books[u].translate(labels, discard[k])
            if v != SINK:
                index = 3 + roster[v][1].index(u)
                received = books[v].translate(labels, discard[index])
                if first:
                    assert sent and received and sent[0] == received[0]
                else:
                    assert sent == received


def compact(word, roster):
    # Actual local prefix through the first payment on each applicable channel.
    direction = word.translate(sectors)
    channels = list(range(3)) + [3 + j for j, u in enumerate(roster[1]) if u != -1]
    end = max(direction.index(bytes([j])) for j in channels) + 1
    return word[:end]


def totals(counts, roster, stock, grants):
    exits = {}
    for u, (near, prior) in roster.items():
        c = counts[u]
        assert len(c) == 6 and all(type(n) is int and n >= 0 for n in c)
        assert stock + grants.get(u, 0) + sum(c[3:]) - sum(c[:3]) == 1
        for k, v in enumerate(near):
            if v != SINK:
                assert c[k] == counts[v][3 + roster[v][1].index(u)]
            else:
                exits[u, k] = c[k]
        assert all(c[3 + j] == 0 for j, v in enumerate(prior) if v == -1)
    return exits


def audit():
    bank = json.loads(gzip.decompress((HERE / "level3.json.gz").read_bytes()))
    assert bank["opening"] == [3, 36, 5007, 4]
    assert bank["sourceHomes"] == [416, 482, 248, 1167, 521]
    assert bank["physicalHomeRange"] == [0, 1279]
    roster = {int(u): row for u, row in bank["roster"].items()}
    assert set(roster) == {u for u in range(SINK) if u // 2 not in DRAINS}
    prefix = {int(u): bytes.fromhex(w) for u, w in bank["prefix"].items()}
    counts = {int(u): c for u, c in bank["counts"].items()}
    assert set(counts) == set(prefix) == set(roster)
    match(prefix, roster, first=True)
    start = {}
    for u, word in prefix.items():
        partial, after = local(word, None)
        assert min(partial[:3]) > 0 and all(
            p <= c for p, c in zip(partial, counts[u], strict=True)
        )
        first = (after - sum(partial[:3])) % 3
        n = sum(counts[u][:3])
        assert all(counts[u][(first + j) % 3] == (n + 2 - j) // 3 for j in range(3))
        assert compact(word, roster[u]) == word
        start[u] = (first + n) % 3
    cold_exits = totals(counts, roster, 4, {})
    assert sum(cold_exits.values()) == 3 * len(roster)
    h = {int(i): n for i, n in bank["evenNumerators"].items()}
    D = bank["denominator"]
    assert D > 0 and set(h) == {u // 2 for u in roster} and gcd(*h.values()) == 1
    potentials = {u: h[u // 2] * (1 if u % 2 == 0 else -1) for u in roster}
    prices = {}
    for u, (near, _) in roster.items():
        assert all(v == SINK or (v % 2 != u % 2 and u in roster[v][0]) for v in near)
        terms = [
            potentials[u]
            - (potentials[v] if v != SINK else (1 if u % 2 == 0 else -1) * D)
            for v in near
        ]
        assert sum(terms) == 0
        prices[u] = (0, terms[0], -terms[2])
    reachable = {u for u, (near, _) in roster.items() if SINK in near}
    while len(reachable) < len(roster):
        new = reachable | {
            u for u, (near, _) in roster.items() if any(v in reachable for v in near)
        }
        assert len(new) > len(reachable)
        reachable = new
    assert h[0] % 4 == 2 and h[1] % 2 == 1 and sum(n % 2 for n in h.values()) == 512
    assert all(2 * abs(n) != abs(h[0]) for n in h.values())
    ratio = Fraction(h[1], h[0])
    p, q = ratio.as_integer_ratio()
    assert (
        p > 0
        and p % 2 == 1
        and q % 2 == 0
        and 2 * ((q // 2) * h[1] - ((p - 1) // 2) * h[0]) == h[0]
    )
    probes = {}
    for su, row in bank["single"].items():
        u = int(su)
        words = {v: bytes.fromhex(row["words"].get(str(v), "")) for v in roster}
        match(words, roster)
        tallies = {}
        finish = {}
        for v, word in words.items():
            tallies[v], finish[v] = local(word, start[v])
        exits = totals(tallies, roster, 1, {u: 1})
        assert {k: n for k, n in exits.items() if n} == {(771, 0): 1}
        assert sum(counts[771][3:]) == 841 and words[771] == bytes.fromhex("fbf8")
        observed = sum(n * (1 if v % 2 == 0 else -1) for (v, _), n in exits.items())
        change = sum(prices[v][finish[v]] - prices[v][start[v]] for v in roster)
        assert observed * D + change == potentials[u]
        assert row["clock"] == [
            sum(counts[u]),
            sum(counts[u][3:]),
            sum(counts[u][3:]) + sum(tallies[u][3:]),
        ]
        probes[u] = (observed, sum(sum(c[:3]) for c in tallies.values()))
    assert probes == {0: (-1, 160), 2: (-1, 160)}
    return sum(sum(c[:3]) for c in counts.values()), q, p, probes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    paid, q, p, probes = audit()
    print(
        f"{paid} cold payments; 7656 paid door slots. "
        f"512 odd, 764 even primitive home weights; "
        f"source 0 = 2 mod 4. Registers 0 and 2 (signed exits, payments): {probes}."
    )
    print(
        f"Exact half from a signed combination; p and q have {len(str(p))} and {len(str(q))} digits."
    )
