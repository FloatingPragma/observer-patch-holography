"""Read common proper-time thresholds on the phase-tagged sponsor records."""

from collections import Counter
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).resolve().parents[2] / "phase_marks/five.py"))
T, C, U = F["T"], F["C"], F["U"]


def panels():
    forecast = run_path(str(F["EX"] / "fit.py"))["forecast"]
    for name, rows in (
        ("even", T["records"]()),
        ("further", C["records"]()),
        ("uneven", U["records"](T)),
    ):
        table = {tuple(row[:6]): row for row in rows}
        assert len(table) == len(rows)
        values = {key: F["measure"](row) for key, row in table.items()}
        order = U["H"]["orders"] if name == "uneven" else T["plan"]
        for key, row in table.items():
            raw, reports, log, _, incoming, outgoing = forecast(*key, order(*key[1:]))
            assert raw == row[7] and sorted(log) == sorted(row[6])
            assert reports == {0: row[8][0], 7: row[9][0]}
            assert outgoing[0] == [4 * (i // 3) for i in range(600)]
            assert incoming[0][:-1] == [4 * t - 1 for t in ticks(row)]
        yield name, table, values


def pairs(studies):
    for name, table, values in studies:
        for key, profile in values.items():
            pr, s, route, cmd, n, bits = key
            if not profile[0]:
                continue
            blank = "011" if name == "further" else "0" + bits[1:]
            a = table[key]
            for changed, bkey in enumerate(
                ((pr, s, route, cmd, n, blank), (pr, s, route, 1 - cmd, n, bits))
            ):
                b = table[bkey]
                F["compare"](a, b, profile, values[bkey], bool(changed))
                assert a[7][0] == b[7][0]
                turns = ticks(a)
                K = 42 + 2 * s
                assert turns[K - 1] == 82 + 4 * s
                yield (name, pr, s, route, cmd, n, bits, changed), turns, K


def ticks(row):
    w = bytes.fromhex(row[7][0])
    assert w.replace(b"\x03", b"") == bytes(range(3)) * 200
    issues = 0
    out = []
    for code in w:
        if code == 3:
            assert issues % 3 == 0
            out.append(issues // 3)
        else:
            issues += 1
    assert len(out) == 102 and out[0] == 3 and out[-2:] == [198, 200]
    assert all(0 < b - a <= 2 for a, b in zip(out, out[1:]))
    # No subsequent issue brackets the last return.
    return tuple(out[:-1])


def main():
    studies = list(panels())
    assert sum(len(table) for _, table, _ in studies) == 704
    blanks = {
        (name, *key): ticks(row)
        for name, table, values in studies
        for key, row in table.items()
        if values[key][0] == 0
    }
    assert len(blanks) == 528 and len(set(blanks.values())) == 14
    a = blanks["even", False, 0, 0, 0, 2, "000"]
    b = blanks["uneven", False, 11, 0, 0, 0, "000"]
    assert (a[0], a[39], a[100]) == (3, 78, 198)
    assert (b[0], b[39], b[100]) == (3, 81, 198)
    doubled = [min(t) + max(t) for t in zip(*blanks.values(), strict=True)]
    assert (
        max(
            abs(2 * v - m)
            for row in blanks.values()
            for v, m in zip(row, doubled, strict=True)
        )
        == 3
    )
    assert all(y > x for x, y in zip(doubled, doubled[1:]))
    print(len(blanks), "blank settings. Sharp infimum of half-width 3/2 turns.")
    matched = Counter()
    for key, t, k in pairs(studies):
        s = key[2]
        assert t[k - 1] == 82 + 4 * s
        assert (t[k - 3], t[k - 2], t[k - 1]) == (t[k - 1] - 4, t[k - 1] - 2, t[k - 1])
        matched[t[k - 1]] += 1
    assert matched == {82: 96, 90: 16, 94: 64, 110: 96, 118: 16, 126: 64}
    print("Pairs by turn of central receipt", dict(matched))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
