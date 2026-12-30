"""Audit nested contact maps, complete local words, source contrasts and clock eligibility."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
WIDTHS = (44, 48, 52)
GRID = BASE["GRID"]
PAYEES = [BASE["IDS"][p] for p in BASE["STATIONS"]]
CLOCKS = [BASE["IDS"][BASE["PARENT"]["CONTACTS"](p)[2]] for p in BASE["STATIONS"]]
PATHS = BASE["PATHS"]
PROGRAMS = {
    "blank": [],
    "both": PATHS[0] + PATHS[1],
    "twoLeft": PATHS[0][-1:],
    "right": PATHS[1],
}


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def compare(a, b, clock=None):
    n = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
    return dict(
        common=n,
        equal=a == b,
        clocks=None if clock is None else a[:n].count(clock),
        next=[None if n == len(x) else x[n] for x in (a, b)],
        lengths=[len(a), len(b)],
        overlap_differences=sum(x != y for x, y in zip(a, b)),
    )


def verify_geometry(low, high, record):
    A = BASE["REGION"](BASE["HOME"], low)
    B = BASE["REGION"](BASE["HOME"], high)
    changed = []
    renumbered = []
    for h in A:
        for side in (0, 1):
            u = 2 * h + side
            if GRID["drains"](202, u):
                continue
            incoming = []
            expanded = []
            for k in range(3):
                v, _ = GRID["door"](202, u, k)
                if GRID["drains"](202, v):
                    continue
                if v // 2 in B:
                    expanded.append(v)
                if v // 2 in A:
                    incoming.append(v)
                elif v // 2 in B:
                    changed.append((u, k, v))
            p, q = sorted(incoming), sorted(expanded)
            shift = [v for i, v in enumerate(p) if q.index(v) != i]
            if shift:
                renumbered.append((u, shift))
    assert record["homes"] == len(A)
    assert sorted(map(tuple, record["restored"])) == sorted(changed)
    assert sorted(map(tuple, record["renumbered"])) == sorted(renumbered)
    return dict(
        shared_homes=len(A), new_contacts=len(changed), inlets_changed=len(renumbered)
    )


def cuts(row, q, w):
    dist = BASE["REGION"](BASE["HOME"], w)
    amounts = Counter()
    for edge, n in row["cross"][str(q)].items():
        u, v = map(int, edge.split("/"))
        assert (dist[u // 2] <= q) != (dist.get(v // 2, w + 1) <= q)
        assert any(GRID["door"](202, u, p)[0] == v for p in range(3)) and n >= 0
        direction = "out" if dist[u // 2] <= q else "in"
        typ = (
            "collector"
            if GRID["drains"](202, v)
            else "edge"
            if v // 2 not in dist
            else "worker"
        )
        amounts[f"{direction}/{typ}"] += n
    return dict(amounts)


def main():
    archive = load(HERE / "books.json.gz")
    full = load(HERE.parent / "books.json.gz")["ordinary"]["1490"]["arms"]
    out = {"overlap": {}, "widths": {}, "between": {}}
    for pair, geometry in archive["comparisons"].items():
        lo, hi = map(int, pair.split("/"))
        out["overlap"][pair] = verify_geometry(lo, hi, geometry)
    for width in WIDTHS:
        group = archive["runs"][str(width)]
        assert set(group) == set(PROGRAMS)
        entry = {}
        decoded = {}
        for arm, path in PROGRAMS.items():
            row = group[arm]
            if width == 44:
                assert {k: row[k] for k in ("payments", "books")} == full[arm]
            assert row["payments"] == full[arm]["payments"]
            decoded[arm] = BASE["decode"](row, path)
            stats = {
                k: BASE["classify"](decoded[arm], off)
                for k, off in [
                    ("0", [0]),
                    ("256", [256]),
                    ("2048", [2048]),
                    ("8192", [8192]),
                    ("scan", range(2048)),
                    ("even", range(0, 2048, 2)),
                ]
            }
            ag = {q: cuts(row, q, width) for q in WIDTHS if q <= width}
            assert row["scaffold"] == 12
            assert row["sunk"] == row["scaffold"] + sum(
                row["collectors"].values()
            ) + ag[width].get("out/edge", 0)
            for edge, n in row["collectors"].items():
                u, v = map(int, edge.split("/"))
                assert GRID["drains"](202, v) and n >= 0
            entry[arm] = dict(
                clocks=list(map(len, decoded[arm])),
                stats=stats,
                crossings=ag,
                sunk=row["sunk"],
                genuine_collected=sum(row["collectors"].values()),
            )
        for a, b, name in (
            ("both", "blank", "joint_minus_blank"),
            ("both", "twoLeft", "joint_vs_one"),
            ("right", "blank", "right_vs_blank"),
        ):
            comparisons = []
            for j, (u, c) in enumerate(zip(PAYEES, CLOCKS, strict=True)):
                words = [bytes.fromhex(group[k]["books"][str(u)]) for k in (a, b)]
                op = BASE["PARENT"]["inlet"](u, c)
                comparisons.append(
                    dict(
                        word=compare(*words, op),
                        signed_clock_series=compare(decoded[a][j], decoded[b][j]),
                    )
                )
            entry[name] = comparisons
            for k in ("cross", "collectors", "scaffold", "sunk"):
                assert group[a][k] == group[b][k]
        targets = {
            44: (880, [4, 7, 6], [4847, 5355, 4703], [(-1, 0), (-1, -1)]),
            48: (962, [0, 0, 0], [None, None, None], [(1, 1), (0, 0)]),
            52: (1035, [36, 0, 0], [4946, None, None], [(1, 1), (1, 0)]),
        }
        complete, changed, first, dates = targets[width]
        short = 2048 - complete
        assert all(
            entry[a]["stats"]["scan"][-1] == {"miss": complete, "short": short}
            for a in PROGRAMS
        )
        assert all(
            y["word"]["equal"]
            for test in ("joint_vs_one", "right_vs_blank")
            for y in entry[test]
        )
        contrasts = [d["word"] for d in entry["joint_minus_blank"]]
        assert [c["overlap_differences"] for c in contrasts] == changed
        assert [None if c["equal"] else c["common"] + 1 for c in contrasts] == first
        assert [
            (decoded["both"][0][k - 1], decoded["blank"][0][k - 1]) for k in (812, 828)
        ] == dates
        out["widths"][str(width)] = entry
    for j, lo in enumerate(WIDTHS):
        for hi in WIDTHS[j + 1 :]:
            out["between"][f"{lo}/{hi}"] = {}
            for arm in PROGRAMS:
                rows = [archive["runs"][str(w)][arm] for w in (lo, hi)]
                out["between"][f"{lo}/{hi}"][arm] = [
                    compare(
                        *(bytes.fromhex(row["books"][str(u)]) for row in rows),
                        BASE["PARENT"]["inlet"](u, c),
                    )
                    for u, c in zip(PAYEES, CLOCKS, strict=True)
                ]
    for w, r in out["widths"].items():
        print(
            w,
            "J−blank first mismatch (word, earlier clock receipts, changed aligned entries)",
            [
                (
                    v["word"]["common"] + 1 if not v["word"]["equal"] else None,
                    v["word"]["clocks"],
                    v["word"]["overlap_differences"],
                )
                for v in r["joint_minus_blank"]
            ],
        )
        print(
            "J=one / right=blank",
            [x["word"]["equal"] for x in r["joint_vs_one"]],
            [x["word"]["equal"] for x in r["right_vs_blank"]],
            r["both"]["stats"]["scan"][-1],
        )
    record = HERE / "comparison.json"
    raw = json.dumps(out, sort_keys=True, indent=2) + "\n"
    if sys.argv[1:] == ["--record"] and not record.exists():
        record.write_text(raw)
    assert record.read_text() == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
