"""Which old books distinguish the quarter-interval predictions?"""

from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FIT = run_path(str(HERE / "fit.py"))
LAB = FIT["LAB"]
LEFT, CENTRE, RIGHT = (str(row[0]) for row in LAB["READERS"])


def test():
    raw = LAB["decompress"](LAB["FILE"].read_bytes())
    assert LAB["sha256"](raw).hexdigest() == LAB["DIGEST"]
    source = LAB["loads"](raw)
    for direction in (0, 1):
        d = source[f"202/{direction}"]
        for middle in "fo":
            settings = [a + middle + b for a, b in product("fo", repeat=2)]
            books = [d[key][1] for key in settings]
            assert len(books[0]) == 52 and all(
                b.keys() == books[0].keys() for b in books
            )
            left = []
            central = []
            right = []
            quarter = []
            for page in books:
                signals = [LAB["contacts"](page, *r) for r in LAB["READERS"]]
                left.append(signals[0][0])
                central.append(signals[1][0])
                right.append(signals[2][0])
                _, _, coeff = FIT["solve"]([s[:2] for s in signals])
                quarter.append(
                    sum(
                        weight * FIT["scaled_cosine"](FIT["HARMONICS"][mode])
                        for mode, weight in coeff.items()
                    )
                )
            assert len(set(central)) == 1 and Counter(quarter) == {-1: 2, 1: 2}
            assert [
                a * b * c for a, b, c in zip(left, central, right, strict=True)
            ] == quarter
            table = {
                w: tuple(bytes.fromhex(page[w]) for page in books) for w in books[0]
            }
            same = (0, 0, 0, 0)
            first = (0, 0, 2, 2)
            second = (0, 1, 0, 1)
            kinds = {w: tuple(seq.index(a) for a in seq) for w, seq in table.items()}
            assert Counter(kinds.values()) == {
                same: 24 - 2 * direction,
                first: 8,
                second: 20 + 2 * direction,
            }
            assert (kinds[LEFT], kinds[CENTRE], kinds[RIGHT]) == (first, same, second)
            assert len(table[CENTRE][0]) == 734 + 112 * direction + (middle == "o")
            assert kinds["65157"] == second
            assert (
                next(
                    i for i, (a, b) in enumerate(zip(*table["65157"][:2]), 1) if a != b
                )
                == 116
            )

            def decodes(ws):
                return all(
                    any(table[w][i] != table[w][j] for w in ws)
                    for i in range(4)
                    for j in range(i)
                    if quarter[i] != quarter[j]
                )

            assert not any(decodes([w]) for w in table)
            assert not any(decodes([CENTRE, w]) for w in table)
            count = sum(decodes(pair) for pair in combinations(table, 2))
            assert count == 8 * (20 + 2 * direction)
            print(
                direction,
                middle,
                "books, pairs, central bytes",
                len(table),
                count,
                len(table[CENTRE][0]),
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    test()
