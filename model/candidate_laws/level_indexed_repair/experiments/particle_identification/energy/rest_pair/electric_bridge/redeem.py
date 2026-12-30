"""Independently buy jobs at each of the five receiving homes after the seven-unit exchange."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
D, X, Y, Z, N = (READ[k] for k in ("D", "X", "Y", "Z", "N"))
OUT = (D, X, Y, Z, N, N, N)


def acquire():
    labtools = run_path(str(HERE / "acquire.py"))
    rows = {}
    for p in (0, 1):
        for reverse in (0, 1):
            for width in (3, 5):
                base, ids = labtools["REST"]["opening"](width, p, "normal", True)
                capture = labtools["exchange"](
                    base, ids, "flight", "B", 6, reverse, return_lab=True
                )
                charts = {}
                panel = {}
                for parked in (False, True):
                    lab = labtools["copy"](capture.b, ids)
                    b = lab.b
                    if parked:
                        for u in OUT:
                            lab.park(u)
                    bids = []
                    for u in reversed(OUT) if reverse else OUT:
                        mark = int(b.credit[ids[u]] + b.debit[ids[u]])
                        receipt = labtools["buy"](lab, u)
                        v = receipt["ticket"][1]
                        end = int(b.credit[ids[v]] + b.debit[ids[v]])
                        bids.append([mark, end, receipt])
                        for site in (u, v):
                            charts[str(site)] = [
                                [lab.names.get(int(j)) for j in a[ids[site]]]
                                for a in (b.near, b.priority)
                            ]
                    panel["parked" if parked else "present"] = bids
                row = dict(charts=charts, arms=panel)
                key = f"{p}/{reverse}"
                if width == 3:
                    rows[key] = row
                else:
                    assert rows[key] == row
    return rows


def check(rows):
    assert set(rows) == {"0/0", "0/1", "1/0", "1/1"}
    for key, row in rows.items():
        charts = {int(u): v for u, v in row["charts"].items()}
        order = OUT if key.endswith("/0") else tuple(reversed(OUT))
        for parked in (False, True):
            arms = row["arms"]["parked" if parked else "present"]
            assert len(arms) == 7
            for u, (before, end, bill) in zip(order, arms, strict=True):
                home, _, price, _ = READ["bid"](bill, charts)
                assert home == u and before >= 1 and end >= 1
                assert price == int(parked) + int(u in (X, Y, Z))
        present = row["arms"]["present"]
        parked = row["arms"]["parked"]
        assert len(present) == len(parked)
        for a, b in zip(present, parked, strict=True):
            assert a[:2] == b[:2] and a[2]["book"] == b[2]["book"]
    print(
        "Seven earned grants each save one job subsidy on the same copy; X,Y,Z together save three."
    )


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit(
            "Enable assertions; choose --native to repeat or --record to archive."
        )
    path = HERE / "redemption.json.gz"
    if sys.argv[1:]:
        rows = acquire()
        check(rows)
        raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] == ["--record"] and not path.exists():
            with path.open("xb") as file:
                file.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    else:
        check(READ["load"](path))


if __name__ == "__main__":
    main()
