"""Check all paid ruler bonds and distinguish moving a probe from changing its ruler."""

from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "selection.py"))
load = S["load"]


def debit_totals(panel, occurrences, buyer, k):
    outgoing = Counter()
    incoming = Counter()
    spent = Counter()
    retained = Counter({buyer: k})
    for name, counts in occurrences.items():
        u = int(name)
        near, priority = panel["roster"][name]
        assert len(counts) == 6 and all(type(n) is int and n >= 0 for n in counts)
        for d in range(3):
            v = near[d]
            n = counts[d]
            if n:
                outgoing[u, v] += n
            v = priority[d]
            n = counts[3 + d]
            if n:
                assert v >= 0
                incoming[v, u] += n
        spent[u] = sum(counts[:3])
        retained[u] += sum(counts[3:]) - spent[u]
    drained = sum(n for (u, v), n in outgoing.items() if v == panel["sink"])
    assert incoming == Counter(
        {(u, v): n for (u, v), n in outgoing.items() if v != panel["sink"]}
    )
    assert sum(retained.values()) + drained == k and set(retained.values()) <= {0, 1}
    return spent


def sign(n):
    return int(n > 0) - int(n < 0)


def signed_counts(values):
    bins = Counter(map(sign, values))
    return [bins[i] for i in (-1, 0, 1)]


def report():
    selected = S["selections"]()
    bids = load(HERE / "bids.json.gz")
    held = load(HERE.parent / "held.json.gz")
    training = load(HERE.parent / "training.json.gz")
    forecasts = load(HERE.parent / "forecasts.json.gz")
    offices = load(HERE.parent.parent / "books.json.gz")
    results = {}
    total = 0
    for key, rows in selected.items():
        book = bids[key]
        roster = {int(u): r for u, r in training[key]["roster"].items()}
        assert book["sink"] == offices[key]["sink"]
        assert all(
            roster[int(u)] == bond
            for u, bond in book["roster"].items()
            if int(u) in roster
        )
        assert all(
            name == offices[key]["names"][u]
            for u, name in book["names"].items()
            if u in offices[key]["names"]
        )
        assert len(set(book["names"].values())) == len(book["names"])
        prices = {}
        for arm, buyers in S["needed"](rows).items():
            receipts = book["ruler"][arm]
            assert set(receipts) == {f"{u}/{k}" for u in buyers for k in (24, 96)}
            for label, words in receipts.items():
                u, k = map(int, label.split("/"))
                prices[arm, k, u] = debit_totals(book, words, u, k)
                total += 1

        def price(arm, k, s, v):
            f = prices[arm, k, s]
            p = prices[arm, k, v]
            val = f[s] + p[v] - f[v] - p[s]
            assert (v == s and val == 0) or (v != s and val > 0)
            return Q(val, 3 * k)

        for label, (s, q, p, b1, n1, b2, n2, drain0, drain1) in rows.items():
            path = S["route"](p, held[key][label], roster, book["sink"])[0]
            assert path == forecasts[key][label]["source_only_and_reverse"]
            assert path[1] == n1 and S["last"](path, book["sink"]) == n2
            new = f"{s}/{q}"
            for k in (24, 96):
                b = tuple(price("blank", k, s, v) for v in (p, b1, n1, b2, n2))
                h = tuple(price(new, k, s, v) for v in (p, b1, n1, b2, n2))
                row = dict(
                    launch=(p,),
                    nodes=(s, b1, n1, b2, n2),
                    sinks=(drain0, drain1),
                    blank=b,
                    treated=h,
                )
                results[key, label, k] = row
    return results, total


def differences(entry):
    b = entry["blank"]
    h = entry["treated"]
    for old, new in ((1, 2), (3, 4)):
        mixed = (h[new] - h[0]) - (b[old] - b[0])
        assert mixed == (b[new] - b[old]) + (h[new] - b[new]) - (h[0] - b[0])
        assert mixed == (h[new] - h[old]) + (h[old] - b[old]) - (h[0] - b[0])
    return dict(
        first_blank=b[2] - b[1],
        first_treated=h[2] - h[1],
        land_blank=b[4] - b[3],
        land_treated=h[4] - h[3],
        start_ruler=h[0] - b[0],
        blank_first_ruler=h[1] - b[1],
        held_first_ruler=h[2] - b[2],
        blank_last_ruler=h[3] - b[3],
        held_last_ruler=h[4] - b[4],
        raw_first=(h[2] - h[0]) - (b[1] - b[0]),
        original_step=b[1] - b[0],
        new_step=h[2] - h[0],
    )


def main():
    rows, total = report()
    diff = {key: differences(row) for key, row in rows.items()}
    print(total, "matched purchases")
    for k in (24, 96):
        current = {key: entry for key, entry in diff.items() if key[2] == k}
        print("budget", k)
        for col in next(iter(current.values())):
            print(col, signed_counts(r[col] for r in current.values()))
        keys = list(current)
        other = 24 if k == 96 else 96
        print(
            "signs changing with purchase size",
            {
                col: sum(
                    sign(current[x][col]) != sign(diff[x[0], x[1], other][col])
                    for x in keys
                )
                for col in (
                    "first_blank",
                    "first_treated",
                    "land_blank",
                    "land_treated",
                    "start_ruler",
                )
            },
        )
        print(
            "Signs changing on pricing instruments:",
            sum(
                sign(r["first_blank"]) != sign(r["first_treated"])
                for r in current.values()
            ),
            sum(
                sign(r["land_blank"]) != sign(r["land_treated"])
                for r in current.values()
            ),
        )
    change = Counter()
    for (panel, case, k), row in rows.items():
        if k != 96:
            continue
        for phase in ("first", "land"):
            signs = {
                sign(diff[panel, case, dose][phase + "_" + arm])
                for dose in (24, 96)
                for arm in ("blank", "treated")
            }
            if len(signs) == 1:
                direction = signs.pop()
                change[phase, direction] += 1
                if panel.startswith("202/"):
                    change["202" + phase, direction] += 1
    assert (change["first", -1], change["first", 1]) == (55, 39)
    assert (change["202first", -1], change["202first", 1]) == (19, 13)
    assert (change["land", -1], change["land", 1]) == (19, 40)
    real = [key for key, row in rows.items() if key[2] == 96 and not any(row["sinks"])]
    assert len(real) == 187
    for col in ("land_blank", "land_treated"):
        print(
            "Both probes caught at a working station",
            col,
            signed_counts(diff[key][col] for key in real),
        )
    print("Strict directions across all four survey choices", dict(change))
    return rows, diff


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if not sys.argv[1:]:
        main()
    elif len(sys.argv) == 4 and sys.argv[1] == "--case":
        data, _ = report()
        panel, case = sys.argv[2:]
        for k in (24, 96):
            row = data[panel, case, k]
            print(k, row)
            print(differences(row))
    else:
        raise SystemExit("Use no arguments or --case LEVEL/SEED SOURCE/DOSE/LAUNCHER.")
