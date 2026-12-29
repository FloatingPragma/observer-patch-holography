"""Infer entry gains from bilateral tickets and compare them with paid catcher tasks."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PRIOR = runpy.run_path(str(HERE.parents[1] / "read.py"))
load = PRIOR["load"]


def eliminate(rows):
    """Return a rational echelon basis, keyed by the leading column."""
    basis = {}
    for row in rows:
        residual = list(map(F, row))
        for j in sorted(basis):
            if residual[j]:
                c = residual[j]
                residual = [x - c * y for x, y in zip(residual, basis[j], strict=True)]
        j = next((i for i, x in enumerate(residual) if x), None)
        if j is not None:
            basis[j] = [x / residual[j] for x in residual]
    return basis


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def main():
    books, tasks = (load(HERE / name) for name in ("books.json.gz", "tasks.json.gz"))
    ring, rim = books["ring"], books["rim"]
    hand = books["initial"].copy()
    assert (
        books["sources"]
        == [i for i in range(6) for _ in range(8)] + [2, 5, 1, 3, 0, 4] * 4
    )
    assert len(tasks["panels"]) == len(books["frames"]) + 1 == 73
    collectors = set(tasks["collectors"])
    traffic, credits = Counter(), Counter()
    rows, omitted, symmetric, counts, panels = [], [], [], [], []
    boundary = [F(sum(signs), 3) for signs in PRIOR["TASKS"]]

    def catcher_prices(idx):
        panel = PRIOR["PRICES"](tasks["panels"][idx], tasks["roster"], traffic, credits)
        assert panel.keys() == set(rim)
        return tuple(panel[u][0] for u in rim)

    panels.append(catcher_prices(0))
    for k, (frame, source) in enumerate(
        zip(books["frames"], books["sources"], strict=True), 1
    ):
        issued, received = Counter(), Counter()
        old = hand.copy()
        for key, words in frame.items():
            u = int(key)
            doors, payers = books["roster"][key]
            for byte in bytes.fromhex(words):
                if byte < 3:
                    issued[u, doors[byte]] += 1
                    if u in ring:
                        i = ring.index(u)
                        assert hand[i] == byte
                        hand[i] = (byte + 1) % 3
                else:
                    received[payers[byte - 3], u] += 1
                    credits[u] += 1
        assert received == Counter(
            {edge: n for edge, n in issued.items() if edge[1] not in collectors}
        )
        traffic.update(issued)
        panels.append(catcher_prices(k))
        returns = [received[v, u] for u, v in zip(ring, rim, strict=True)]
        exits = [received[u, v] for u, v in zip(ring, rim, strict=True)]
        grants = [int(i == source) for i in range(6)]
        for i, u in enumerate(ring):
            assert sum(n for (v, t), n in issued.items() if v == u) == (
                grants[i] + sum(n for (s, v), n in received.items() if v == u)
            )
        offsets = [
            int(h == a) - int(j == a)
            for h, j in zip(old, hand, strict=True)
            for a in (1, 2)
        ]
        income = [g + r for g, r in zip(grants, returns, strict=True)]
        outward = dot(boundary, exits)
        rows.append(income + offsets + [outward])
        omitted.append(grants + offsets + [outward])
        symmetric.append(grants + offsets + [outward - dot(boundary, returns)])
        counts.append((sum(exits), sum(returns)))

    fit = eliminate(rows[:48])
    assert set(fit) == set(range(18))
    params = [F(0)] * 18
    for i in reversed(range(18)):
        params[i] = fit[i][-1] - dot(fit[i][i + 1 : -1], params[i + 1 :])
    assert params[:6] == [F(1, 3)] * 3 + [F(-1, 3)] * 3
    assert all(dot(row[:-1], params) == row[-1] for row in rows[48:])
    assert all(
        set(eliminate(control[:48])) == set(range(19))
        for control in (omitted, symmetric)
    )
    assert len(eliminate(rows[:32])) < len(eliminate(rows[:33])) == 18
    assert panels[0] == (0,) * 6
    assert set(panels[-1]) == {1}
    tariffs = []
    for panel in tasks["panels"]:
        charges = []
        for u in rim:
            costs = {k: funding for funding, k, *_ in panel[str(u)][:3]}
            charges.append([costs[k] for k in range(3)])
        tariffs.append(PRIOR["differential"](charges))
    savings = [
        before - after for before, after in zip(tariffs[:-1], tariffs[1:], strict=True)
    ]
    matches = [k for k, s in enumerate(books["sources"]) if savings[k] == params[s]]
    held_outward_matches = sum(savings[k] == rows[k][-1] for k in range(48, 72))
    assert len(matches) == 1 and matches[0] < 48
    assert held_outward_matches == 0 and tariffs[0] - tariffs[-1] == F(2, 3)
    assert savings[1] == 1 and params[books["sources"][1]] == F(1, 3)
    # A terminal assay tests how much a catcher holds now. Repeated through
    # payments can give a different result with unchanged holdings at every catcher.
    identical = []
    for i in range(1, len(panels)):
        if panels[i] == panels[i - 1] and rows[i - 1][-1]:
            identical.append(i)
    assert identical[0] == 3 and rows[2][-1] == 1
    assert panels.index((1,) * 6) == 9
    print(
        "Signed task savings match entry on 1/72 grants and outward tariff on 0/24 held grants."
    )
    print("First full rank at grant 33. Entry gains:", *params[:6])
    for start, end in ((0, 48), (48, 72)):
        print(
            start + 1,
            "through",
            end,
            "out and back in:",
            tuple(map(sum, zip(*counts[start:end], strict=True))),
        )
    print("First equal catcher holdings with a signed outward crossing:", identical[:1])
    print(
        "Held predictions:",
        len(rows[48:]),
        "of 24. Both return controls inconsistent on calibration data.",
    )
    return rows, panels, identical


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
