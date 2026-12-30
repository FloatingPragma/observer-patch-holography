"""Compare measured 1253-grant prices with the independent finite sign theorem."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE.parent / "read.py"))
LIMIT = run_path(str(HERE.parent / "limit/read.py"))
load = W["load"]
K = 1253


def inspect():
    data = load(HERE / "bids.json.gz")
    cert = load(HERE.parent / "limit/witness.json.gz")
    doors, effect = LIMIT["certify"](cert["levels"]["202"], cert["scale"])
    assert all(row[0] == doors[int(u)] for u, row in data["roster"].items())
    original = load(HERE.parents[2] / "books.json.gz")["202/1477"]
    assert original["sink"] == cert["levels"]["202"]["sink"] == data["sink"]
    assert all(original["names"].get(u, v) == v for u, v in data["names"].items())
    source = original["books"]["central/96"]
    earlier = load(HERE.parent / "bids.json.gz")["202/1477"]
    assert all(earlier["names"][k] == v for k, v in data["names"].items())
    assert set(data["bids"]) == {"blank", "treated"}
    checks = {}
    for arm, buyers in data["bids"].items():
        assert set(buyers) == {"0", "1", "4", "6", "9"}
        debits = {}
        for name, row in buyers.items():
            u = int(name)
            prior = 0 if arm == "blank" else len(bytes.fromhex(source.get(name, "")))
            assert row["funding"] == [u, prior, K]
            sink_gain = sum(
                sum(
                    n
                    for v, n in zip(data["roster"][j][0], counts[:3])
                    if v == data["sink"]
                )
                for j, counts in row["words"].items()
            )
            assert row["sink_gain"] == sink_gain
            debits[u] = W["debit_totals"](data, row["words"], u, K)

        def distance(u):
            return Fraction(
                debits[0][0] + debits[u][u] - debits[0][u] - debits[u][0], 3 * K
            )

        for launcher, old, new, target in ((1, 4, 6, -1), (2, 9, 1, 1)):
            alo, ahi, n = effect(0, old, new)
            before, after = map(distance, (old, new))
            assert n <= K and before > 0 and after > 0
            assert (
                max(after - before, ahi) < 0
                if target < 0
                else min(after - before, alo) > 0
            )
            print(
                arm,
                launcher,
                "squared price before / after / change",
                before,
                after,
                after - before,
                "sufficient budget",
                n,
            )
            checks[arm, launcher] = before, after, n
    forecast = load(HERE.parents[1] / "forecasts.json.gz")["202/1477"]
    held = load(HERE.parents[1] / "held.json.gz")["202/1477"]
    train = load(HERE.parents[1] / "training.json.gz")["202/1477"]
    roster = {int(u): v for u, v in train["roster"].items()}
    for launcher, old, new in ((1, 4, 6), (2, 9, 1)):
        label = f"0/96/{launcher}"
        for words, index in ((train["trials"][label][0], old), (held[label], new)):
            assert W["S"]["route"](launcher, words, roster, data["sink"])[0][1] == index
        assert forecast[label]["source_only_and_reverse"][1] == new
    return checks


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    inspect()
