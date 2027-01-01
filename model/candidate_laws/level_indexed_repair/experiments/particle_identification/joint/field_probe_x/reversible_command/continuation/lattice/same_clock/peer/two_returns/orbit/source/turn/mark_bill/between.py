"""What must H and P compare between consecutive fresh Y reports?"""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "check.py"))
TRIPLE = bytes(range(3))


def correction(p, b):
    if p == 662994:
        return (1, 2, 3 - b, 4 - b)
    assert p == 1728332
    return (2, 2 + b, 3, 4)


def prefixes(run, h, payer):
    """H's whole payment word and registered numbers through its qth P receipt."""
    history = bytes.fromhex(run["words"][str(h)])
    q = n = 0
    snapshots = {}
    for i, op in enumerate(history):
        n += op >= 3
        if op == payer:
            q += 1
            if q in BASE["CUTS"]:
                snapshots[q] = (history[: i + 1], tuple(run["marks"][1][:n]))
            if q == 48:
                break
    return snapshots


def check():
    raw = BASE["decompress"]((BASE["SOURCE"] / "books.json.gz").read_bytes())
    assert BASE["sha256"](raw).hexdigest() == BASE["DIGEST"]
    total = Counter()
    for lab in BASE["json"].loads(raw):
        p, h, d, _, _, f, _ = lab["sites"]
        chart = {int(k): v for k, v in lab["chart"].items()}
        pd = 3 + chart[h][1].index(p)
        fd = 3 + chart[d][1].index(f)
        fp = 3 + chart[p][1].index(f)
        base = BASE["deposits"](lab["runs"]["00free"], d, fd)
        rivals = defaultdict(dict)
        for key, run in lab["runs"].items():
            marks, dates = BASE["reports"](run, pd, h)
            history = prefixes(run, h, pd)
            groups = bytes.fromhex(run["words"][str(p)]).split(TRIPLE)
            assert not groups[0] and all(
                3 + chart[p][1].index(h) in row for row in groups[1:49]
            )
            prices = BASE["prices"](run)
            for q in BASE["CUTS"]:
                t = max(r for r in dates if r <= q)
                b = int(fp in groups[t - 2])
                assert marks[t] == marks[q]

                def forecast(bit):
                    return (
                        40 + 3 * q - base[q][0] - marks[t] - correction(p, bit)[q - t]
                    )

                assert forecast(b) == prices[q]
                total["right"] += 1
                total["wrong on reversal"] += forecast(1 - b) != prices[q]
                rivals[q, history[q]][key] = prices[q], b
        ambiguous = [
            row
            for row in rivals.values()
            if len({price for price, b in row.values()}) > 1
        ]
        assert all(
            len(set(row.values())) == 2 and len({b for price, b in row.values()}) == 2
            for row in ambiguous
        )
        pair = ("01four", "02four") if p == 662994 else ("00four", "01four")
        (shared,) = (
            r for (q, _), r in rivals.items() if q == 44 and all(k in r for k in pair)
        )
        assert len({shared[k][0] for k in pair}) == 2
        print(p, len(rivals), len(ambiguous), {k: shared[k] for k in pair})
    assert total == {"right": 1280, "wrong on reversal": 480}
    return dict(total)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
