"""Independently score refusals and the paid tasks at each of the eighteen payees."""
from collections import Counter
from pathlib import Path
from fractions import Fraction
import runpy

HERE = Path(__file__).resolve().parent
PRIOR = runpy.run_path(str(HERE.parents[1] / "read.py"))
load = PRIOR["load"]


def main():
    data = load(HERE / "books.json.gz")
    parent = load(HERE.parent / "books.json.gz")
    ring, rim, roster = parent["ring"], parent["rim"], parent["roster"]
    assert ring == data["ring"] and rim == data["rim"]
    cold = PRIOR["PRICES"](parent["cases"]["return/blank"]["cold"], roster, Counter(), Counter())
    assert data["opening"] == {str(u): cold[u][1] for u in ring}
    assert [cold[u][0] for u in ring + rim] == [1] * 6 + [0] * 6
    assert len({v for u in rim for v in roster[str(u)][0]}) == 18
    old = load(HERE.parents[1] / "tasks.json.gz")
    conditions = {
        "dark": ([], 0), "six": (rim, 0),
        "positive": ([rim[0]], 1), "negative": ([rim[3]], -1),
        "omit0": (rim[1:], -1), "omit3": (rim[:3] + rim[4:], 1),
    }
    assert len(data["rows"]) == len(conditions) * 3
    spent = {}
    for arm, (grants, sign) in conditions.items():
        prices = [[] for _ in rim]
        for side in range(3):
            row = data["rows"][f"{arm}/{side}"]
            assert row["grants"] == grants
            union = {}
            for j, (u, attempts) in enumerate(zip(rim, row["singles"], strict=True)):
                assert 2 <= len(attempts) <= 3
                assert all(a == {"status": 8, "books": {}} for a in attempts[:-1])
                v = roster[str(u)][0][side]
                slot = 3 + roster[str(v)][1].index(u)
                books = {str(u): f"{side:02x}", str(v): f"{slot:02x}"}
                assert attempts[-1] == {"status": 0, "books": books}
                assert not union.keys() & books.keys()
                union.update(books)
                prices[j].append(len(attempts) - 1)
                if arm in ("dark", "positive", "negative"):
                    key = {"dark": "out/blank", "positive": "out/6", "negative": "out/9"}[arm]
                    assert attempts == old[f"{key}/{side}"]["work"][j]
            assert len(union) == 12 and union == row["collective"]
        spent[arm] = prices
        savings = [tuple(x-y for x,y in zip(d, p, strict=True))
                   for d, p in zip(spent["dark"], prices, strict=True)]
        assert prices == [[2 - int(u in grants)] * 3 for u in rim]
        assert sum(Fraction(sum(x), 3) for x in savings) == len(grants)
        assert PRIOR["differential"](savings) == sign
        print(arm, "unsigned saving", len(grants), "signed saving", sign)
    assert spent["dark"] == [[2] * 3] * 6 and spent["six"] == [[1] * 3] * 6
    print("108 individual task prices and 18 jointly paid six-task panels verified.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
