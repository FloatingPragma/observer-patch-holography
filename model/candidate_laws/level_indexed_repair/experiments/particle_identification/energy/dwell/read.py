"""Read the long-reference setting from the earlier recoil and the two newly issued books."""

import importlib.util
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
spec = importlib.util.spec_from_file_location(
    "chamber_decode", LAW / "openwave/chamber/read.py"
)
chamber = importlib.util.module_from_spec(spec)
spec.loader.exec_module(chamber)


def opening():
    data = json.loads((LAW / "openwave/chamber/books.json").read_bytes())
    return next(
        r for r in data["arms"] if r["label"] == "original" and r["level"] == 202
    )


def run():
    old = opening()
    reference = json.loads((HERE / "branches.json").read_bytes())
    words = chamber.decode(old["books"]["Ada"])
    assert words == chamber.decode(old["books"]["Bea"]) == reference["actualWords"]
    i = 2 * old["settings"].index("bound/0")
    center = (8 * words[i + 1] - words[i]) / (3 * chamber.T * chamber.GAIN)
    E = [center - chamber.ERR, center + chamber.ERR]
    assert E == reference["groundReferenceRange"]
    fresh = json.loads((HERE / "dwell-books.json").read_bytes())
    results = {}
    for label, exposure in fresh["exposures"].items():
        pages = exposure["acquisition"]["books"]
        (a,) = chamber.decode(pages["Ada"])
        (b,) = chamber.decode(pages["Bea"])
        assert a == b == exposure["signedWord"]
        assert [pages[n]["finalCredit"] for n in ("Ada", "Bea")] == [5077, 11154]
        if label != "blank":
            c = math.cos(2.0)
            scale = {"one": 1, "two": c, "three": c * c}[label]
            band = sorted(scale * math.sin(4 * e) for e in E)
            assert band == fresh["forecasts"][label]
            assert band[0] <= a / chamber.GAIN <= band[1]
        else:
            assert a == 0
        results[label] = a
    m = (abs(results["one"]) - 0.5) / (chamber.GAIN * abs(math.sin(4 * E[0])))
    assert 1 - m < 0.01732
    print("Dwell: four disjoint readings and a 1.732% symmetric-offset weight bound.")


if __name__ == "__main__":
    run()
