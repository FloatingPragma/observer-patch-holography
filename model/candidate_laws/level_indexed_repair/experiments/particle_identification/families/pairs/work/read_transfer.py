"""Compare receiver and payee tickets on all held well-probe settings."""

from collections import Counter
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent


def paid(books, roster):
    issues, receipts = Counter(), Counter()
    for key, word in books.items():
        u = int(key)
        for op in bytes.fromhex(word):
            assert 0 <= op < 6  # every readout is unmarked
            if op < 3:
                issues[u, roster[key]["doors"][op]] += 1
            else:
                receipts[roster[key]["incoming"][op - 3], u] += 1
    assert issues == receipts
    return issues


def score():
    experiment = json.loads(
        gzip.decompress((HERE / "transfer-books.json.gz").read_bytes())
    )
    previous = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))[
        "trials"
    ]
    paths = experiment["paths"]
    wells = experiment["wells"]
    receiver, payee = experiment["receiver"], experiment["payee"]
    assert len(wells) == len(set(wells)) == len(paths) == 3
    last_payer = paths[0][-2]
    for well, path in zip(wells, paths, strict=True):
        assert path[0] == well and path[-2:] == [last_payer, receiver]
        assert len(set(path)) == len(path) and payee not in path
    totals = Counter()
    settings = experiment["trials"]
    assert len(settings) == 56
    for key, row in settings.items():
        priority, short, pilots, preparation = key.split("/")
        pair = preparation in {"0", "2", "4"}
        standard = preparation.startswith("standard")
        index = int(preparation[-1]) // 2 if pair or standard else None
        original = "/".join(
            [priority, short, pilots, preparation if pair else "pilots"]
        )
        assert row["flight"] == previous[original]["flight"]
        grants = previous[original]["grants"]
        assert row["funding"] == (grants + [wells[index]] if standard else grants)
        assert set(row["arms"]) == set(map(str, range(8)))
        roster = experiment["rosters"][int(priority)]
        for mask, test in row["arms"].items():
            hit = index is not None and int(mask) & (1 << index)
            path = paths[index] if hit else []
            assert paid(test["query"], roster) == Counter(zip(path, path[1:]))
            assert paid(test["task"], roster) == Counter(
                [(receiver, payee)] if hit else []
            )
            assert test["query"].get(str(receiver), "") == ("05" if hit else "")
            assert test["task"].get(str(receiver), "") == ("01" if hit else "")
            assert test["task"].get(str(payee), "") == ("04" if hit else "")
            if pair:
                direct = "/".join([priority, short, pilots, "standard" + preparation])
                assert test == settings[direct]["arms"][mask]
            totals["queries"] += 1
            totals["work payments"] += bool(hit)
            totals["guide payments"] += max(0, len(path) - 1)
    assert totals == {"queries": 448, "work payments": 192, "guide payments": 1024}
    print(dict(totals))


if __name__ == "__main__":
    score()
