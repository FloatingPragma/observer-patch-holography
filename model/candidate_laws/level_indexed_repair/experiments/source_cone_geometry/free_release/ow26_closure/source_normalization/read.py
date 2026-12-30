"""Price three joint jobs and test a gain predicted by the enrolled rim alone."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent
SHELL = HERE.parent / "retained_source/shell_balance"


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def ledger(words, roster):
    sent, heard = Counter(), Counter()
    journal = {}
    for name, encoded in words.items():
        h = int(name)
        ports = []
        for raw in bytes.fromhex(encoded):
            tag, op = divmod(raw, 8)
            assert op < 6
            incoming = op >= 3
            v = roster[name]["incoming" if incoming else "doors"][op % 3]
            if incoming:
                heard[v, h, tag] += 1
            else:
                sent[h, v, tag] += 1
                ports.append(v)
        journal[h] = ports
    assert sent == heard
    return journal


def solve(vertices, doors, rim, marked, sources):
    # Exact mean-value equation. Column 1 prices a marked rim cashier.
    # Column 2 counts steps to the rim, with zero terminal value.
    rows = [
        [F(3 * (v == u) - doors[v].count(u)) for u in vertices]
        + [F(doors[v].count(marked)), F(3), F(3 * (v in sources))]
        for v in vertices
    ]
    for i in range(len(vertices)):
        pivot = rows[i][i]
        assert pivot
        rows[i] = [x / pivot for x in rows[i]]
        for j, row in enumerate(rows):
            if j != i and row[i]:
                rows[j] = [x - row[i] * y for x, y in zip(row, rows[i], strict=True)]
    responses = {v: row[-3] for v, row in zip(vertices, rows, strict=True)}
    responses.update({h: F(h == marked) for h in rim})
    steps = {v: row[-2] for v, row in zip(vertices, rows, strict=True)}
    steps.update({h: F(0) for h in rim})
    for v in vertices:
        assert 3 * responses[v] == sum(responses[h] for h in doors[v])
        assert 3 * (steps[v] - 1) == sum(steps[h] for h in doors[v])
    visits = {v: row[-1] for v, row in zip(vertices, rows, strict=True)}
    assert all(x >= 0 for x in visits.values())
    for v in vertices:
        # Left inverse for the actual directed door list, independent of symmetry.
        inbound = sum(visits[u] * doors[u].count(v) for u in vertices) / 3
        assert visits[v] - inbound == (v in sources)
    exits = {h: sum(visits[u] * doors[u].count(h) for u in vertices) / 3 for h in rim}
    assert sum(exits.values()) == len(sources) and min(exits.values()) >= 0
    assert exits[marked] == sum(responses[h] for h in sources)
    assert sum(visits.values()) == sum(steps[h] for h in sources)
    return responses, steps


def main():
    panel = load(HERE / "books.json.gz")
    source = load(SHELL / "books.json.gz")
    forecast = load(SHELL / "forecast.json.gz")
    inside = sorted(sum(source["layers"][:-1], []))
    rim = source["layers"][-1]
    homes, cashiers, roster = (panel[k] for k in ("homes", "cashiers", "roster"))
    assert len(inside) == 47 and len(rim) == 21 and set(cashiers) <= set(rim)

    # Reconstruct the three actual payees on the independent blank calibration.
    doors = {}
    for v in inside:
        old = forecast["calibration"][str(v)]["4"]
        tape = bytes.fromhex(old[str(v)])
        assert len(tape) == 3
        paid = [forecast["rosters"][str(v)]["doors"][b % 8] for b in tape]
        assert len(set(paid)) == 3 and all(h in inside or h in rim for h in paid)
        for h, b in zip(paid, tape, strict=True):
            (received,) = bytes.fromhex(old[str(h)])
            assert received >> 3 == b >> 3
            assert forecast["rosters"][str(h)]["incoming"][received % 8 - 3] == v
        doors[v] = paid

    @lru_cache(maxsize=None)
    def paid_book(entries):
        return ledger(dict(entries), roster)

    def tape(words):
        return paid_book(tuple(sorted(words.items())))

    def successful(row):
        home, frames = row
        logs = [tape(frame) for frame in frames]
        assert len(logs) in (1, 2)
        assert all(not p.get(home) for p in logs[:-1]) and logs[-1][home]
        return len(logs), logs[-1][home][0]

    gain, steps = solve(inside, doors, rim, cashiers[0], homes)
    print(
        "Extra gain at the three sources for unit premium at 124:",
        *(str(gain[h]) for h in homes),
    )
    print("Worst three-source interior error factor:", sum(steps[h] for h in homes))

    def exports(words):
        outside = F(0)
        support = F(0)
        for u, issues in tape(words).items():
            for v in issues:
                if u in doors:
                    support += gain[u] - gain[v]
                    if v in rim:
                        outside += gain[v]
                elif v in doors:
                    assert u in rim
                    outside -= gain[u]
                    support += gain[u] - gain[v]
            if u in doors and issues:
                start = doors[u].index(issues[0])
                assert all(v == doors[u][(start + i) % 3] for i, v in enumerate(issues))
                # Complete cycles sum to zero, so only a returned door reading is needed.
                suffix = issues[: len(issues) % 3]
                assert sum(gain[u] - gain[v] for v in issues) == sum(
                    gain[u] - gain[v] for v in suffix
                )
        return outside, support

    blank = panel["cases"]["blank"]
    ref_flux, ref_support = exports(blank["pulse"])
    failures = []
    for key, case in panel["cases"].items():
        bits = [2 - successful(bid)[0] for bid in case["source"]]
        n = sum(bits)
        loads = [2 - successful(bid)[0] for bid in case["after"]]
        assert loads[:3] == [1, 1, 1] and sum(loads[3:]) == n
        assert not case["top_up"]
        # From the matched opening bids and bilateral conservation, verify every
        # post-pulse holding difference and the blank top-up, across the whole aperture.
        inventory = Counter({h: k for h, k in zip(homes, bits, strict=True)})
        for words, sign in ((case["pulse"], 1), (blank["pulse"], -1)):
            for u, payees in tape(words).items():
                for v in payees:
                    inventory[u] -= sign
                    inventory[v] += sign
        assert all(
            val == dict(zip(cashiers, loads[3:], strict=True)).get(h, 0)
            for h, val in inventory.items()
        )
        assert sum(inventory.values()) == n

        adaptive = case["adaptive"]
        first = successful(adaptive[0])[0]
        choice = (1, 0, 2) if first == 1 else (1, 2, 0)
        assert [row[0] for row in adaptive] == [cashiers[i] for i in choice]
        assert sum(successful(row)[0] for row in adaptive) == 6 - n
        fixed = case["fixed"]
        assert [row[0] for row in fixed] == [cashiers[i] for i in (1, 0, 2)]
        if sum(successful(row)[0] for row in fixed) != 6 - n:
            failures.append(key)
        changed = sum(
            successful([int(h), a])[1] != successful([int(h), b])[1]
            for h, (a, b) in case["offers"].items()
        )
        flux, support = exports(case["pulse"])
        exact = sum(gain[h] * bit for h, bit in zip(homes, bits, strict=True))
        assert flux - ref_flux + support - ref_support == exact
        if key in ("0", "012", "paid"):
            print(
                key,
                "changed offers",
                changed,
                "premium",
                exact,
                "rim flux",
                flux - ref_flux,
                "door correction",
                support - ref_support,
            )
        if key in ("012", "paid"):
            assert changed == 31
    assert "1" in failures
    print("15 successful joint comparisons; fixed order missed", failures)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
