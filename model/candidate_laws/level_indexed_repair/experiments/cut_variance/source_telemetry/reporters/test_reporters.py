"""Check the finite delivery comparison without a service run."""

from math import isclose, log
from pathlib import Path
from runpy import run_path

decoder = run_path(str(Path(__file__).with_name("decode.py")))


def test_delivery():
    results = decoder["results"]()
    panels = results["panels"]
    x0, x1 = (panels[96]["held"]["same"]["misses"][x] for x in (0, 1))
    assert (x0["joint"], x0["product"]) == ("13/18", "52/81")
    assert x1["joint"] == x1["product"] == "4/9"
    assert panels[160]["short"] == [1504, 1506, 1508, 1510]
    assert sum(d["queryLength"] < 160 for d in results["dates"].values()) == 14
    assert (
        max(
            v[1]
            for k, d in results["dates"].items()
            if int(k[:4]) >= 1502
            for v in d["first"]["pair"]
        )
        == 125
    )
    for reader, expected in [
        ("fields", ["3/4", "1/2", "1/2", "4/9", "0"]),
        ("dated", ["3/4", "1/18", "1/18", "0", "0"]),
        ("word", ["5/18", "0", "0", "0", "0"]),
    ]:
        assert [
            row[reader]["errorXY"] for row in panels[130]["held"].values()
        ] == expected
    for seed, modes in panels[130]["individual"].items():
        if seed < 1502:
            continue
        for mode, scale in [
            ("one", 0),
            ("copy", 0),
            ("pair", 1),
            ("same", 0.5 if seed in (1503, 1504) else 0),
        ]:
            for reader, factor in [("fields", scale), ("word", 1)]:
                for t, (read, hidden) in modes[mode][reader][
                    "readAndUnresolvedSlopes"
                ].items():
                    total = log((1 - t) / t)
                    assert isclose(read, factor * total, abs_tol=1e-11)
                    assert isclose(hidden, (1 - factor) * total, abs_tol=1e-11)
