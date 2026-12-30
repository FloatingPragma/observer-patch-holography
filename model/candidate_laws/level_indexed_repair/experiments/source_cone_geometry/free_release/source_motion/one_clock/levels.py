"""Price the same post-formation survey on the full physical register graph."""

from collections import Counter, deque
from fractions import Fraction as F
import json
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SUPPORT = run_path(str(HERE / "support.py"))
READER = run_path(str(HERE / "read.py"))
load = SUPPORT["load"]
door, drains = SUPPORT["door"], SUPPORT["drains"]
work = READER["BASE"]["WORK"]


def settle(level, opening, grants, motor, lifo):
    # The first 30 issues from the motor mark three payees and cost its full
    # stock. Each such deposit is retired before that payee can spend it.
    stocks = Counter(opening["stock"])
    stocks.update(grants)
    hands = Counter(opening["hand"])
    active = deque(u for u in stocks if stocks[u] > 1)
    issues = Counter()
    ticks = 0
    while active:
        u = active.pop() if lifo else active.popleft()
        assert not drains(level, u)
        while stocks[u] > 1:
            slot = hands[u]
            v, _ = door(level, u, slot)
            stocks[u] -= 1
            hands[u] = (slot + 1) % 3
            issues[u, slot] += 1
            if u == motor and ticks < 30:
                ticks += 1
            elif not drains(level, v):
                stocks[v] += 1
                if stocks[v] == 2:
                    active.append(v)
    assert ticks == 30 and not any(n > 1 for n in stocks.values())
    return issues


def main():
    priced = load(HERE / "books.json.gz")["18"]
    held = load(HERE / "held.json.gz")["18"]
    chart = {**priced["roster"], **held["roster"]}
    source = json.loads((HERE / "opening.json").read_text())
    assert all(value == 1 for value in source["stock"].values())
    base = priced["trials"]["C3"]
    results = {}
    for level in (4, 5, 6, 7, 8, 202):
        image = SUPPORT["map_ports"](chart, level)
        assert image is not None
        origin = {
            label: {image[int(u)]: n for u, n in entries.items()}
            for label, entries in source.items()
        }
        assert all(not drains(level, u) for u in origin["stock"])
        for h, s in base["continuation"].items():
            c, x, y, o, f = s["members"]
            members = [image[v] for v in s["members"]]
            motor = image[s["motor"]]
            base_funds = Counter(
                {
                    image[priced["donor"]]: 3,
                    image[c]: 1,
                    image[x]: 1,
                    motor: s["motor_grant"],
                }
            )
            assert len(base_funds) == 4
            blank = settle(level, origin, base_funds, motor, False)
            for dose in (48, 96, 192):
                tr = (held if dose == 192 else priced)["trials"]["C3"]
                shot = tr["continuation"][h]
                gross = work(tr["formation"]) + work(shot["cut"])
                survey = shot["survey"]

                def match(book, original):
                    expected = gross + work(original)
                    return (
                        Counter(
                            {(image[u], slot): n for (u, slot), n in expected.items()}
                        )
                        == book
                    )

                same = match(blank, survey["zero"]["book"])
                marginal = {}
                for native, buyer in zip(s["members"], members, strict=True):
                    funds = base_funds.copy()
                    funds[buyer] += dose
                    total = settle(level, origin, funds, motor, False)
                    if level == 7:
                        assert total == settle(level, origin, funds, motor, True)
                    same = (
                        match(total, survey["columns"][str(dose)][str(native)]["book"])
                        and same
                    )
                    marginal[buyer] = {
                        b: sum(total[b, k] - blank[b, k] for k in range(3))
                        for b in members
                    }
                if level != 7:
                    assert same, (level, x, dose)
                elif same:
                    print(
                        "All paid counts at this launcher/dose also transfer",
                        level,
                        x % 1000000,
                        dose,
                    )

                def numerator(a, b):
                    u, v = image[a], image[b]
                    return (
                        marginal[u][u]
                        + marginal[v][v]
                        - marginal[u][v]
                        - marginal[v][u]
                    )

                six = tuple(numerator(i, j) for i, j in combinations([y, x, o, f], 2))
                squares = [F(v, 3 * dose) for v in six]
                h2 = READER["height2"](squares)
                assert h2 is not None and h2 > 0
                span = 3 if x == 12 else 2
                bound = 2 * READER["floor_root"](10**6, h2) // span**2
                results[level, int(h) % 1000000, dose] = six, bound
                if level in (7, 202):
                    print(level, x % 1000000, dose, six, "normal D >", bound / 10**6)
    for (level, k, dose), row in results.items():
        if level != 7:
            assert row == results[202, k, dose]
    for key in (12, 788043):
        for dose in (48, 192):
            assert results[7, key, dose] == results[202, key, dose]
    assert results[7, 788043, 96] == results[202, 788043, 96]
    assert results[7, 12, 96][0] == (191, 191, 190, 286, 284, 285)
    assert results[202, 12, 96][0] == (191, 191, 190, 284, 285, 285)
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
