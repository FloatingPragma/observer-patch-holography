"""Audit the minimum set of readers for a fixed isolated relay time."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "report.py"))
F, V = R["F"], R["V"]
SHA = "c309abbff948d8eb530f1301dfa1f4b3d088a9b039c683d2c80ff340905ee102"
G = {2, 10, 11, 12, 13, 14, 15, 19, 28, 29, 30, 34}
CODE = "AAABABBB"


def load():
    raw = lzma.decompress((HERE / "relay.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    return json.loads(raw)


def paths(data, opening):
    """Split the actual first two single-unit trails, including terminal issues."""
    flights = []
    for trial, order in zip((data["trials"][0], data["trials"][7]), ((1, 37), (37, 1)), strict=True):
        parts = V["parts"](V["A"]["tape"](trial), trial["cuts"], opening)
        flights.append([V["route"](data, next(parts), u) for u in order])
    (one, tail), (two, joined) = flights
    p, q, g, d = one[:4], one[4:8], one[8:-1], one[-1:]
    assert p == [1, 4, 17, 26] and q == [37, 30, 19, 10] and d == [37]
    assert len(g) == 24 and g[0] == 1 and set(g)-{1, 37} == G
    assert len(tail) == 86 and tail[0] == 37
    assert two == q+p+d and joined == g+tail
    assert all(tail.count(u) >= 2 for u in G | F["FIRST"])
    return flights


def dates(data, samples, flights, equal, door=False, second=False):
    """One per transfer. The control varies one forwarding delay at station 37."""
    bases, span = F["calibrate"](data, samples)
    programme = [(0, 72), (0, 24)] if equal else [(8, 80), (0, 32)]
    if second:
        assert door and equal
        programme = [(0, 88), (8, 32)]
    elif door:
        assert equal
        programme = [(8, 80), (0, 24)]
    tables = []
    for arms, ticks, base, words in zip(flights, programme, bases, samples, strict=True):
        dates = [[] for _ in words]
        for trail, start in zip(arms, ticks, strict=True):
            time = start
            for j, u in enumerate(trail):
                if j:
                    # Only forwarding within one single-grant flight.
                    special = u == 37 and trail[j+1:j+2] == [26]
                    if second and u == 1 and trail[j+1:j+2] == [2]:
                        time += 17
                    else:
                        time += 9 if door and special else 1
                dates[u].append(time)
                if j+1 < len(trail):
                    time += 1
                    dates[trail[j+1]].append(time)
            if equal and trail is arms[0]:
                assert ticks[1]-time == 8
        # Keep the original fill schedule, well after both releases.
        for row, full in zip(dates, base, strict=True):
            row.extend(256+x for x in full[len(row):])
        F["audit"](data, words, dates)
        tables.append(dates)
    return tables, span+256


def witness(flights, equal, tables, samples):
    """Two intervals on the very same local word. Identify each by its ordinal."""
    group = G | (F["FIRST"] if equal else set())
    varying = {i for i, (x, y) in enumerate(zip(*tables, strict=True)) if x != y}
    assert varying == group | F["DONORS"]
    for u in sorted(group):
        assert samples[0][u] == samples[1][u]
        # All these readers are internal to a trail. Count the receipts
        # up to the end of G, or the end of P at the three added readers.
        n = flights[0][0].count(u)
        assert n > 0 and n == flights[1][0].count(u)+flights[1][1][:24].count(u)
        triplets = []
        for words, ticks in zip(samples, tables, strict=True):
            times = [t for b, t in zip(words[u], ticks[u], strict=True) if b % 8 >= 3]
            x, y, z = times[n-1:n+2]
            triplets.append((y-x, z-y))
        (a, b), (c, d) = triplets
        assert b == d and a-c == 8
        if u == 19:
            assert triplets == [(120, 4), (112, 4)]
    return group


def registrations(raw, opening, sample):
    credits = V["D"]["credits"]
    incoming = {(u, v): line for r in raw["registers"]
                for u, v, line in zip(r["pair"], r["pair"][::-1], r["columns"], strict=True)}
    assert len(raw["registers"]) == 13 and len(incoming) == 26
    bits = {}
    for u in G | F["FIRST"]:
        if u in G:
            v = 17 if u % 2 == 0 else 4
        else:
            v = 10 if u == 17 else 19
        start = credits(opening[u])
        other = credits(opening[v])
        own, remote = credits(sample[u]), credits(sample[v])
        col = incoming[u, v]
        fresh = [col[i] > other+k*remote for k, i in enumerate(range(start, len(col), own))]
        bits[u] = [int(x if u in F["FIRST"] else not x) for x in fresh]
    assert len(bits[4]) == 8 and all(b == bits[4] for b in bits.values())
    return bits, incoming


def verify(data, raw):
    opening, samples = R["train"](data)
    assert raw["opening"] == data["tape"]
    flights = paths(data, opening)
    bits, incoming = registrations(raw, opening, samples[0])
    full = V["A"]["tape"](raw)
    assert all(w.startswith(o) for w, o in zip(full, opening, strict=True))
    words = [w[len(o):] for w, o in zip(full, opening, strict=True)]
    for equal in (False, True):
        tables, period = dates(data, samples, flights, equal)
        helpers = witness(flights, equal, tables, samples)
        assigned = [F["apply"](u, word, tables, period, bits.get(u), helpers)
                    for u, word in enumerate(words)]
        F["audit"](data, words, assigned)
    # Post hoc controls. Keep the two eight-unit gaps. Change just one
    # forwarding delay, then a second one. The necessary trio swaps.
    for second, trio in ((False, F["SECOND"]), (True, F["FIRST"])):
        tables, period = dates(data, samples, flights, True, door=True, second=second)
        changed = {i for i, (x, y) in enumerate(zip(*tables, strict=True)) if x != y}
        assert changed == F["DONORS"] | trio
        assigned = [F["apply"](u, word, tables, period, bits.get(u), trio)
                    for u, word in enumerate(words)]
        F["audit"](data, words, assigned)
    # Independent audit using matched contacts, without assigned dates.
    _, rebuilt = V["R"]["columns"](data, full)
    for (u, v), line in incoming.items():
        assert line == [row[v] for row in rebuilt[u][1:]]
    assert "".join("AB"[x] for x in bits[4]) == raw["code"] == CODE
    pieces = list(V["parts"](full, raw["cuts"], opening))
    assert len(pieces) == 3*len(CODE)
    prior = opening
    for k, bit in enumerate(bits[4]):
        prior = V["block"](data, prior, pieces[3*k:3*k+3], "AB"[bit])
        assert prior == samples[bit]
    return sum(len(line)-V["D"]["credits"](opening[u]) for (u, _), line in incoming.items())


def check():
    total = sum(verify(data, raw) for data, raw in zip(V["load"](), load(), strict=True))
    assert total == 37872
    print("post-opening foreign credits", total)
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
