"""Check a returned signed work increment against local receipts and priced controls."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PRIOR = runpy.run_path(str(HERE.parent / "read.py"))
load = PRIOR["load"]


def effective_meter(sites):
    data = load(HERE.parent / "books.json.gz")
    tasks = load(HERE.parent / "tasks.json.gz")
    base = PRIOR["paid_boundary"](tasks, "out/blank", sites, data["roster"])
    assert base == [[2, 2, 2]] * 6
    weights = []
    for j in range(6):
        prices = PRIOR["paid_boundary"](tasks, f"out/{6+j}", sites, data["roster"])
        saving = [tuple(a - b for a, b in zip(dark, cost, strict=True))
                  for dark, cost in zip(base, prices, strict=True)]
        assert saving == [(1, 1, 1) if i == j else (0, 0, 0) for i in range(6)]
        weights.append(PRIOR["differential"](saving))
    archive = load(PRIOR["CHARGE"] / "buried_target/books.json.gz")
    interior = PRIOR["exit_calibration"](archive, weights, sites)
    third = Fraction(1, 3)
    assert interior == [third] * 3 + [-third] * 3
    assert weights == [1, third, 1, -1, -third, -1]
    return interior + weights


def contacts(row, roster):
    """Return ordered bilateral contacts and receiver-local receipt counts."""
    credits = Counter()
    history = []
    for cut in row["cuts"]:
        [payer] = [int(u) for u, w in cut["entries"].items() if bytes.fromhex(w)[0] < 3]
        [payee] = [int(u) for u in cut["entries"] if int(u) != payer]
        assert len(cut["entries"][str(payer)]) == len(cut["entries"][str(payee)]) == 2
        door = int(cut["entries"][str(payer)], 16)
        slot = int(cut["entries"][str(payee)], 16) - 3
        assert 0 <= door < 3 and roster[str(payer)][0][door] == payee
        assert 0 <= slot < 3 and roster[str(payee)][1][slot] == payer
        credits[payee] += 1
        history.append((payer, payee, credits[payee]))
    return history


def main():
    data = load(HERE / "books.json.gz")
    ring, rim = data["ring"], data["rim"]
    sites = ring + rim
    roster, rows = data["roster"], data["cases"]
    meter = effective_meter(sites)
    for i in (0, 3):
        a, b, tip = ring[i:i+3]
        s = meter[i]
        returned = rows[f"return/{i}"]
        diverted = rows[f"turn{i+2}/{i}"]
        blank = rows["return/blank"]
        turned_blank = rows[f"turn{i+2}/blank"]
        cold = []
        for row in (blank, turned_blank):
            snapshots, _ = PRIOR["track"](row, roster, sites, meter)
            assert row["grants"] == row["cuts"] == [] and snapshots == [({}, {})]
            cold.append(PRIOR["PRICES"](row["cold"], roster, Counter(), Counter()))
        assert [u for u in sites if cold[0][u] != cold[1][u]] == [tip]
        assert [roster[str(tip)][0][c[tip][1]] for c in cold] == [b, rim[i+2]]
        assert [x["entries"] for x in returned["cuts"][:2]] == [
            x["entries"] for x in diverted["cuts"][:2]
        ]
        for row, path, zero in ((returned, [a, b, tip, b, rim[i+1]], blank),
                                (diverted, [a, b, tip, rim[i+2]], turned_blank)):
            assert row["grants"] == [a] and row["cold"] == zero["cold"]
            hits = contacts(row, roster)
            assert [(u, v) for u, v, k in hits] == list(zip(path, path[1:]))
            snapshots, _ = PRIOR["track"](row, roster, sites, meter)
            deposits = [(v, k) for u, v, k in hits if v == b]
            if row is returned:
                assert deposits == [(b, 1), (b, 2)]
                assert snapshots == [({u: s}, {u: 1}) for u in path]
                reading = s
            else:
                assert deposits == [(b, 1)]
                assert snapshots[:-1] == [({u: s}, {u: 1}) for u in path[:-1]]
                assert snapshots[-1] == ({tip: -2*s, path[-1]: 3*s}, {path[-1]: 1})
                reading = 3*s
            savings = PRIOR["terminal_savings"](row["cold"], row["cuts"][-1]["panel"], rim)
            assert savings == [(1, 1, 1) if u == path[-1] else (0, 0, 0) for u in rim]
            assert sum(map(sum, savings)) / 3 == 1
            assert PRIOR["differential"](savings) == reading
            print(f"{s} at release; {hits}; terminal signed saving {reading}.")
    print("Every price panel, bilateral payment, dark opening and tip diversion agrees.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
