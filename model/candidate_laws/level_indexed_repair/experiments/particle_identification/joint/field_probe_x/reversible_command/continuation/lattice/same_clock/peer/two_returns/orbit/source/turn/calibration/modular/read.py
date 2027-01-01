"""Recover P's ordinary span from H's dial. Use only free E30 to calibrate."""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "transfer.py"))
R, O, B = (BASE[k] for k in ("R", "O", "B"))
DIGEST = "4ab9d164e59da9f1c7cca9462c29259d43e0534f17f08881c1048eeca4d56c80"
PROBES = (58, 59, 62, 64)


def dial(lab, key):
    """H's full credit at each P receipt, including the credit just received."""
    p, h, *_ = lab["sites"]
    code = 3 + lab["chart"][str(h)][1].index(p)
    word = bytes.fromhex(lab["runs"][key]["words"][str(h)])
    stamps = [0]
    for c, op in enumerate((op for op in word if op >= 3), 1):
        if op == code:
            stamps.append(c)
    return stamps


def project(free, h, q):
    """On an ordinary P receipt after the burst, q-h is the free ordinal."""
    assert 48 + h < q <= 104
    return free[q - h] + h - free[41]


def calibrate(controls):
    # Use Mostaque's single-valuedness criterion for each candidate reading.
    predictions = []
    for lab in controls:
        free = dial(lab, "E30")
        assert free[41] == 82
        for h in range(10):
            predictions.append((h, {q: project(free, h, q) for q in range(58, 82)}))

    def unique(qs, sectors):
        table = {}
        for h, gaps in predictions:
            key = tuple(gaps[q] % 3 if sectors else gaps[q] for q in qs)
            if table.setdefault(key, h) != h:
                return None
        return table

    dates = range(58, 82)
    assert [q for q in dates if unique((q,), False)] == [60, 61]
    assert not any(unique(qs, True) for qs in combinations(dates, 3))
    full, sectors = unique((60,), False), unique(PROBES, True)
    assert sectors and full
    # Retrospective extension to the boundary control. Only 61 survives.
    for lab in controls:
        free = dial(lab, "E30")
        predictions.append((10, {q: project(free, 10, q) for q in range(59, 82)}))
    assert [q for q in range(59, 82) if unique((q,), False)] == [61]
    return {key[0]: h for key, h in full.items()}, sectors, unique((61,), False)


def openings():
    panels = [
        ("free", R["DIST"] / "single.json.gz", O["S"]["DIGEST"]),
        ("short", R["DIST"] / "offset/books.json.gz", O["DIGEST"]),
        ("added", HERE.parent / "books.json.gz", R["DIGEST"]),
        ("sweep", HERE / "books.json.gz", DIGEST),
    ]
    panels.extend(
        (name, B["HERE"] / (name + ".json.gz"), digest)
        for name, digest in B["DIGESTS"].items()
    )
    return {k: O["archive"](path, digest) for k, path, digest in panels}


def audit():
    panels = openings()
    full, sectors, extended = calibrate(panels["free"])
    stats = Counter()
    forecasts = defaultdict(set)
    ties = {}
    control = {}
    for name, labs in panels.items():
        for lab, reference in zip(labs, panels["free"], strict=True):
            sites = lab["sites"]
            p, h, d, s, x, f, y = sites
            chart = {int(k): v for k, v in lab["chart"].items()}
            assert sites == reference["sites"]
            assert all(chart[u] == reference["chart"][str(u)] for u in sites)
            assert set(chart[p][0]) == {h, s, f}
            for u in (s, x, f, y):
                assert set(chart[u][0]) <= {-1, p, d, s, x, f, y}
            free = dial(reference, "E30")
            if name == "sweep":
                assert set(lab["runs"]) == {f"A30-{3*k}" for k in range(11)}
            for key, run in lab["runs"].items():
                c = dial(lab, key)
                gap = c[60] - c[41]
                prediction = 40 - full[gap]
                extended_prediction = 40 - extended[c[61] - c[41],]
                # For the short commands this is a second, one-bit reader.
                short_prediction = 23 + int((c[65] - c[41]) % 3 == 1)
                phases = tuple((c[q] - c[41]) % 3 for q in PROBES)
                from_sectors = sectors.get(phases)
                # Only now match P's contacts and read the hidden payments.
                totals, marks, _ = R["contacts"](sites, chart, run["words"], 104)
                i, j = (marks.index(q) for q in (41, 81))
                extra = marks[48] - 49
                assert i == 40 and j - i == 40 - extra == extended_prediction
                if name in ("short", "added"):
                    assert short_prediction == marks.index(65) - i
                    assert c[65] - c[41] == short_prediction + 28
                    stats["short"] += 1
                assert c[41] == free[41]
                for q in range(49 + extra, 105):
                    assert c[q] - c[41] == project(free, extra, q)
                if name == "sweep":
                    count, _ = B["V"]["replay"](lab, chart, key, sweep=True)
                    stats["new payments"] += count
                    assert int(key.split("-")[1]) == 3 * extra
                    control[p, extra] = (gap, (c[61] - c[41]) % 3, j - i)
                if extra == 10:
                    assert name == "sweep" and gap == 30 and prediction != j - i
                    stats["outside"] += 1
                    continue
                assert prediction == j - i == 40 - from_sectors
                stats["new" if name == "sweep" else "archive"] += 1
                forecasts[gap].add((j - i, sum(totals[i + 1 : j + 1])))
                if name in ("added", "short") and key in ("E301", "E303"):
                    ties[p, name, key] = (c[41], c[65], marks.index(65) - i)
    for p in (662994, 1728332):
        assert ties[p, "added", "E301"] == (82, 134, 24)
        assert ties[p, "short", "E303"] == (82, 133, 23)
        assert control[p, 9] == (30, 2 if p == 662994 else 0, 31)
        assert control[p, 10] == (30, 1, 30)
    assert all(len({n for n, _ in v}) == 1 for v in forecasts.values())
    assert {(40, 85), (40, 86)} <= forecasts[41]
    return stats, full


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
