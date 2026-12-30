"""Test active range sensitivity to a single source unit at fixed guide and funding."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
load = READ["load"]


def inspect(width, box, science):
    chart = box["roster"]
    for before, after in (("blank", "direct"), ("withdrawn", "C3")):
        for h, shots in box[before].items():
            if h == "8":
                continue
            for n in (0, 1):
                a, b = (box[k][h][n]["ruler"] for k in (before, after))
                (c, p, y, z) = a["members"]
                assert a["members"] == b["members"]
                expected = {int(j): 1 for j in box[before] if j != h}
                assert {int(j): m for j, m in a["pad"].items()} == expected
                assert a["pad"] == b["pad"] and c not in expected

                def science_shot(name):
                    group = name if name != "withdrawn" else "C3"
                    return science["trials"][group]["continuation"]["cases"][name][h][
                        "trials"
                    ][n]["flight"]

                lo, hi = science_shot(before), science_shot(after)
                assert lo["words"] == hi["words"] and str(c) not in lo["words"]
                assert [len(t) - 1 for t in lo["bids"]] == [2, 2]
                assert [len(t) - 1 for t in hi["bids"]] == [2, 1]

                def distances(panel):
                    local = panel["local"]

                    def watch(book):
                        READ["RAY"]["certify_column"](book, chart)
                        return {k: book.get(k, "") for k in local}

                    survey = {
                        "local": local,
                        "blank": watch(panel["zero"]),
                        "columns": {
                            "96": {j: watch(s) for j, s in panel["columns"].items()}
                        },
                    }
                    return READ["RAY"]["CAL"](
                        survey, list(dict.fromkeys(panel["members"])), chart
                    )[96]

                da, db = distances(a), distances(b)
                delta = {
                    edge: 288 * (db[edge] - da[edge])
                    for edge in combinations((p, y, z), 2)
                }
                assert all(q.denominator == 1 for q in delta.values())
                books = zip(
                    (a["zero"], *(a["columns"][str(j)] for j in a["members"])),
                    (b["zero"], *(b["columns"][str(j)] for j in b["members"])),
                    strict=True,
                )
                # A survey at either exterior endpoint can compare the resident.
                # In every paid column C also receives a real survey ticket.
                for endpoint in (y, z):
                    for opening_stock, panel in enumerate((a, b)):
                        journal = bytes.fromhex(panel["columns"][str(endpoint)][str(c)])
                        receipts = sum(byte % 8 >= 3 for byte in journal)
                        issues = len(journal) - receipts
                        assert receipts and opening_stock + receipts - issues == 1
                expected_last = (
                    (2 if h == "15" else -2) if before == "withdrawn" and n == 1 else 0
                )
                assert 288 * (db[y, z] - da[y, z]) == expected_last
                hits = []
                for first, second in books:
                    touched = str(c) in first or str(c) in second
                    assert first == second or touched
                    hits.append(touched)
                print(
                    width,
                    before,
                    "→",
                    after,
                    int(h) % 10**6,
                    n,
                    "Y–exit",
                    int(288 * da[y, z]),
                    int(288 * db[y, z]),
                    "P-Y/P-Z/Y-Z increments",
                    *(int(v) for v in delta.values()),
                    "C touched by zero/C/P/Y/Z",
                    *[int(x) for x in hits],
                )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    d = load(HERE / "stock.json.gz")
    sci = load(HERE / "books.json.gz")
    for key, panel in d.items():
        inspect(key, panel, sci[key])
