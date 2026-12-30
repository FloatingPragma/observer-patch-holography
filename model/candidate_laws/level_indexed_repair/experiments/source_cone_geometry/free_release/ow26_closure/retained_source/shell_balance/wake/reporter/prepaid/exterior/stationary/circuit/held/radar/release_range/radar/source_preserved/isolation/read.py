"""Verify source isolation and its positive-preload control from bilateral payment books."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
METER = run_path(str(HERE.parents[1] / "read.py"))


def main():
    data = METER["load"](HERE / "books.json.gz")
    homes, roster, rows = data["homes"], data["roster"], data["rows"]
    b, c, x, r, z = [homes[key] for key in ("B", "C", "X", "R", "Z")]
    assert (b, x, z) == (25, 2, 7)
    next_r = roster[str(r)]["doors"][(roster[str(r)]["doors"].index(c) + 1) % 3]
    assert next_r is not None and next_r != c

    # Each triple is (signed sender, signed receiver, payload).
    sign = {
        "outside/0": [(x, z, 4)],
        "outside/1": [(x, z, 4)],
        "contact/0": [(x, c, 4)],
        "contact/1": [(x, c, 4), (c, x, 5), (x, b, 5)],
        "restored/1": [(c, x, 1), (x, z, 5)],
        "restored/2": [(c, x, 1), (c, r, 1), (r, c, 3), (x, z, 5)],
    }
    bids = {
        "outside/0": ((2, 2), (2, 2)),
        "outside/1": ((2, 1), (2, 1)),
        "contact/0": ((2, 2), (2, 1)),
        "contact/1": ((2, 1), (1, 1)),
        "restored/1": ((2, 1), (2, 1)),
        "restored/2": ((2, 0), (2, 0)),
    }
    assert set(rows) == set(sign)
    for name, row in rows.items():
        local, prior, marks = METER["ordered"](row["payments"], roster)
        expected = sign[name]
        assert marks == {(u, v, 1): m for u, v, m in expected}
        for h, journal in local.items():
            assert journal == [(u, v, 1) for u, v, _ in expected if h in (u, v)]
        if name.startswith("restored/"):
            assert (c, x, 1) in prior[x, z, 1] and len(local[z]) == 1
            upper = name == "restored/2"
            assert ((c, r, 1) in prior.get((r, c, 1), set())) == upper
            assert sum(t[1] == r for t in local.get(r, [])) == int(upper)
            _, _, read = METER["ordered"](row["r_probe"], roster)
            observed_target = next_r if upper else c
            assert read == {(r, observed_target, 1): 2 + int(upper)}
        observed = tuple(
            tuple(
                METER["parent"]["price"](h, offers, roster)
                for h, offers in zip((b, c), row[when], strict=True)
            )
            for when in ("before", "after")
        )
        assert observed == bids[name]
        print(f"{name}: {len(marks)} payments; B,C bids {observed[0]} → {observed[1]}")
    assert rows["outside/0"]["payments"] == rows["outside/1"]["payments"]
    print("At 7's first receipt both positive-preload arms restore both opening bids.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
