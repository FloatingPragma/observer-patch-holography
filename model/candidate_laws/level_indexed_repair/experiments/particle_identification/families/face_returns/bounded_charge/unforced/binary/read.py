"""Price both grounded binary stock-and-door charges on the actual recorded cuts."""

from functools import reduce
import gzip
import json
from operator import xor
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PROFILE = run_path(str(HERE.parents[1] / "profile.py"))
PI = PROFILE["PI"]


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def binary_modes(rows):
    """Ascending GF(2) elimination on the two-lane chart with its actual common sink."""
    pivots = {}
    for u, ns in rows.items():
        row = 1 << u
        for v in ns:
            if v in rows:
                row ^= 1 << v
        while row:
            j = (row & -row).bit_length() - 1
            if j not in pivots:
                pivots[j] = row
                break
            row ^= pivots[j]
    free = sorted(rows.keys() - pivots.keys())
    assert len(pivots) == 6424 and free == [6450, 6451]
    forms = {u: 1 << k for k, u in enumerate(free)}
    for u, row in sorted(pivots.items(), reverse=True):
        row ^= 1 << u
        value = 0
        while row:
            j = (row & -row).bit_length() - 1
            value ^= forms[j]
            row ^= 1 << j
        forms[u] = value
    assert len(forms) == 6426 and sum(bool(a) for a in forms.values()) == 4732
    assert all(
        forms[u] == reduce(xor, (forms.get(v, 0) for v in ns)) for u, ns in rows.items()
    )
    return forms


def inventory(u, n, door, rows, modes):
    """Both parity readings, each in a separate bit; the unrelated hand constant cancels."""
    b = 0
    for v in rows[u][:door]:
        b ^= modes[u] ^ modes.get(v, 0)
    return (modes[u] if n % 2 else 0) ^ b


def verify_cut_series(record, tail, ids, rows, modes, ternary):
    path = record["path"]
    start = record["start"]
    assert path == [ids[t[0]] for t in tail[start : start + len(path)]]
    assert all(not ternary[u] for u in path)

    def prices(panel):
        result = {}
        for key, (grant, (payer, payee, sent, got, debit, credit)) in panel.items():
            u = int(key)
            assert ids[payer] == u and debit > 0 and grant in (0, 1)
            k = sent & 7
            assert k < 3
            v = rows[u][k]
            if payee is None:
                assert v not in rows and got is None and credit is None
            else:
                assert v == ids[payee] and got & 7 == 3 + sorted(rows[v]).index(u)
                assert sent >> 3 == got >> 3 and credit > 0
            result[u] = 2 - grant, k
        return result

    baseline = prices(record["quiet"])
    assert set(baseline) == set(path) and all(n == 1 for n, _ in baseline.values())
    observed = dict(baseline)
    predicted = {u: 0 for u in baseline}
    predicted[path[0]] = modes[path[0]]
    cuts = []
    for i, v in enumerate(path):
        if i:
            u = path[i - 1]
            # Every handoff changes the two local inventories by the payee's
            # weight; with binary coefficients the two opposite changes agree.
            predicted[u] ^= modes[v]
            predicted[v] ^= modes[v]
        raw = record["cuts"][str(i)]
        fresh = prices(raw)
        assert set(fresh) == (set(path) if i in (0, len(path) - 1) else {u, v})
        assert raw[str(v)][1] == tail[start + i]
        observed.update(fresh)
        assert all(n == 1 + int(w == v) for w, (n, _) in observed.items())
        actual = {
            w: inventory(w, *observed[w], rows, modes)
            ^ inventory(w, *baseline[w], rows, modes)
            for w in observed
        }
        assert actual == predicted
        assert reduce(xor, actual.values()) == modes[path[0]]
        cuts.append({w: a for w, a in actual.items() if a})
    return cuts


def main():
    assert __debug__
    names, rows, _, ternary = PROFILE["study"]()
    modes = binary_modes(rows)
    ids = {
        str(2 * h + lane): 2 * i + lane for i, h in enumerate(names) for lane in (0, 1)
    }
    directory = PI / "propagation/ordinary_front/single_issue/unprepared"
    ensemble = load(directory / "seeds202.json.gz")
    ensemble["1477"] = load(PI / "joint/pair_line/return_scan/natural/books.json.gz")[
        "202"
    ]
    prices = load(HERE.parent / "books.json.gz")
    for seed, start, length in (("1480", 776, 6), ("1487", 0, 9), ("1486", 548, 10)):
        rec = prices[seed]
        assert (rec["start"], len(rec["path"]) - 1) == (start, length)
        cuts = verify_cut_series(
            rec, ensemble[seed]["lastWalk"], ids, rows, modes, ternary
        )
        weights = [modes[u] for u in rec["path"]]
        print(
            seed,
            "start",
            start,
            "stock coordinates",
            weights,
            "first receipt",
            cuts[1],
            "final panel",
            cuts[-1],
        )
        for measurement in (1, 2, 3):
            assert any((f & measurement).bit_count() % 2 for f in weights)
        if seed == "1487":
            assert cuts[0] == {} and cuts[1] == {5929: 1, 6174: 1}
            assert list(map(lambda u: modes[u] & 1, rec["path"])) == [
                0,
                1,
                0,
                0,
                0,
                1,
                1,
                1,
                0,
                0,
            ]
        if seed == "1480":
            assert list(map(lambda u: modes[u] & 1, rec["path"])) == [
                1,
                1,
                0,
                1,
                0,
                1,
                1,
            ]
    for seed, entries in ensemble.items():
        path = [ids[t[0]] for t in entries["lastWalk"]]
        assert any(modes[u] & 1 for u in path), seed
    print(
        "Every enrolled final walk visits a stock visible to the single fixed 6450 parity."
    )
    print(
        "Both binary bases verified on every working site and priced on all three ternary-dark examples."
    )


if __name__ == "__main__":
    main()
