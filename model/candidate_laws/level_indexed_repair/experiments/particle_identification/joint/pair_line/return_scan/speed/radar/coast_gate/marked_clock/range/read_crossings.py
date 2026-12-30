"""Recompute adjacent-work prices at each signed science receipt."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
COAST = R["COAST"]


def main():
    data = R["load"](HERE / "crossings.json.gz")
    cuts = R["load"](HERE / "books.json.gz")
    origin = R["load"](HERE.parent / "books.json.gz")
    assert len(data) == 8
    for key, vs in data.items():
        width, sense, arm = key.split("/")
        base = cuts[f"{width}/{sense}"][arm]
        old = origin[f"{sense}/{arm}/clock"]
        assert len(vs) == len(COAST) - 1
        q_edges = []
        for (u, v), row in zip(zip(COAST, COAST[1:]), vs):
            date = row["date"]
            chart = {h: [*c[:2], row["hands"][h]] for h, c in base["charts"].items()}
            original = old["pages"]
            for h, raw in row["blank"]["words"].items():
                assert original.get(h, "").endswith(raw)

            def prefix(h):
                a = original[str(h)]
                b = row["blank"]["words"][str(h)]
                return a[: len(a) - len(b)]

            assert prefix(v) == row["receipt"] and prefix(COAST[-1]) == row["wbook"]
            tag = 1 if arm == "direct" else 3
            code = 8 * tag + 3 + chart[str(v)][1].index(u)
            assert code in bytes.fromhex(row["receipt"])[-3:]
            q = {"charts": chart}
            quiet, _ = R["counters"](q, row["blank"], False, date)
            a, _ = R["counters"](q, row["buyers"][str(u)], False, date)
            b, _ = R["counters"](q, row["buyers"][str(v)], False, date)
            value = a[u] + b[v] - a[v] - b[u]
            q_edges.append(value)
            for x, active in ((u, a), (v, b)):
                earlier, _ = R["counters"](base, base["panel"]["192"][str(x)], False)
                eq, _ = R["counters"](base, base["panel"]["blank"], True)
                assert all(active[t] - quiet[t] == earlier[t] - eq[t] for t in COAST)
        expected = {
            "8": [382, 383, 382, 383, 383, 383, 383, 378, 382],
            "9": [382, 384, 383, 383, 383, 381, 380, 379, 381],
        }
        assert q_edges == expected[width]
        print(key, q_edges)
    print(
        "All 72 in-flight contact prices equal the corresponding original launch-panel prices."
    )


if __name__ == "__main__":
    assert __debug__
    main()
