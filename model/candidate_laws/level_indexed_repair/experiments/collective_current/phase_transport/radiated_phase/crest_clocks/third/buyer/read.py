"""Independently pair the clocked science and the buyer's three paid jobs."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
FAR, CLOCK, BUYER = 62737, 63112, 62832


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def paired(delta, chart, targets):
    sent, received = Counter(), Counter()
    for u, raw in delta.items():
        for k in bytes.fromhex(raw):
            if k < 3:
                v = chart[u][0][k]
                sent[u, v] += 1
            else:
                assert k < 6
                v = chart[u][1][k - 3]
                received[v, u] += 1
    for edge in set(sent) | set(received):
        if set(edge) & set(targets):
            assert sent[edge] == received[edge]
    return sent


def price(rows, payer, opening, chart):
    assert len(rows) == 3 and type(rows[0][0]) is bool
    paid = Counter(
        {u: sum(w < 3 for w in bytes.fromhex(raw)) for u, raw in opening.items()}
    )
    incoming = Counter(
        {u: sum(w >= 3 for w in bytes.fromhex(raw)) for u, raw in opening.items()}
    )
    price = 0
    target_cost = None
    doors = []
    for refused, t in rows:
        price += refused
        u, v, side, rx, seq, credit = map(int, t)
        assert u == payer and chart[u][0][side] == v and chart[v][1][rx - 3] == u
        paid[u] += 1
        incoming[v] += 1
        assert seq == paid[u] and credit == incoming[v]
        doors.append(side)
        if v == FAR:
            target_cost = price
    assert doors == [(doors[0] + i) % 3 for i in range(3)]
    return price, target_cost


def check():
    data = load(HERE / "books.json.gz")
    regular = load(HERE.parent / "books.json.gz")
    extended = load(HERE.parent / "wider.json.gz")
    results = {}
    for key, row in sorted(data.items()):
        r, g, o, arm = key.split("/")
        radius, gap = int(r), int(g)
        expected = (
            regular.get(f"{g}/{o}/1/{arm}")
            if radius == 44
            else extended.get(f"{r}/{o}/{arm}")
            if gap == 4
            else None
        )
        start = {int(u): v for u, v in row["before"].items()}
        chart = {int(u): c for u, c in row["chart"].items()}
        if expected:
            assert expected["early"] == row["early"]
            for u, prefix in start.items():
                if str(u) in expected["books"]:
                    assert expected["books"][str(u)].startswith(prefix)
        paired(start, chart, (FAR, BUYER))
        home, _ = price(row["home"], FAR, start, chart)
        outcomes = {}
        for label, b in row["branches"].items():
            delta = {int(u): v for u, v in b["contacts"].items()}
            jobs = paired(delta, chart, (FAR, BUYER))
            full = {u: word + delta[u] for u, word in start.items()}
            if label == "free" and expected:
                assert expected["books"][str(FAR)].startswith(full[FAR])
                assert expected["books"][str(BUYER)].startswith(full[BUYER])
            assert not any(w >= 3 for w in bytes.fromhex(delta[FAR]))
            assert not any(w < 3 for w in bytes.fromhex(delta[BUYER]))
            cost, ret = price(b["bids"], BUYER, full, chart)
            outcomes[label] = (jobs, cost, ret, b["held"], delta)
        free, cap, local = (outcomes[z] for z in ("free", "cap", "local"))
        assert local[0] == cap[0] and local[3:] == cap[3:]
        assert cap[0] - free[0] == Counter()
        assert free[0] - cap[0] == (Counter({(FAR, BUYER): 1}) if cap[3] else Counter())
        assert cap[3] in (0, 1) and cap[3] == local[3] and free[3] == 0
        assert cap[1] - local[1] == 1
        if cap[3]:
            assert (
                free[1:3] == (0, 0) and cap[1:3] == (1, 1) and local[1:3] == free[1:3]
            )
        else:
            assert free[:3] == cap[:3]
        # Date the whole issuing turn following each identified clock receipt.
        # Count every actual issue, including issues in groups without that clock payer.
        words = bytes.fromhex(start[FAR] + free[4][FAR])
        marker = 3 + chart[FAR][1].index(CLOCK)
        refs = [i for i, w in enumerate(words) if w == marker]
        assert len(refs) == 8 + gap

        def intake(date):
            j = refs[date - 1]
            i = j
            while i and words[i - 1] >= 3:
                i -= 1
            while words[j] >= 3:
                j += 1
            value = len(set(words[i:j])) - 2
            assert len(set(words[i:j])) == j - i
            while j < len(words) and words[j] < 3:
                j += 1
            return value, j

        value, end = intake(8 + gap)
        assert end == len(words)
        if arm in ("three", "first_two"):
            assert intake(6)[0] == intake(8)[0] == 1
        length = sum(w < 3 for w in words[intake(8)[1] : end])
        result = value, home, free[1], cap[1], cap[3], length
        assert results.setdefault((radius, gap, arm), result) == result
    expected = {
        (44, 2): ((1, 0, 0, 1, 1, 6), (0, 1, 1, 1, 0, 5)),
        (44, 4): ((-1, 2, 2, 2, 0, 12), (0, 1, 2, 2, 0, 12)),
        (52, 2): ((1, 0, 0, 1, 1, 6), (0, 1, 1, 1, 0, 5)),
        (52, 4): ((1, 0, 0, 1, 1, 12), (0, 1, 1, 1, 0, 11)),
    }
    assert len(data) == 32 and len(results) == 16
    for (r, g), (live, control) in expected.items():
        assert (results[r, g, "three"], results[r, g, "first_two"]) == (live, control)
        assert results[r, g, "blank"][0] == 0
    # An error at most e requires K >= 4(1-e) and K <= 2(1+e).
    # At their intersection both acquired one-grant readings have equal error.
    for gap in (2, 4):
        train = results[52, gap, "three"]
        assert train[3] - train[2] == 1
        assert abs(Fraction(8, 3 * gap) - 1) == Fraction(1, 3)
    print("Both windows: at radius 52, gaps 2 and 4 give 6 and 12 home jobs,")
    print("5 and 11 without the third path. At either crest the buyer saves one grant.")
    print(
        "Holding the third payout removes the free return; a direct deposit restores it."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
