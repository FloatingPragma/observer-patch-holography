"""Forecast the untested seventh kick from the earlier work and low current only."""

from fractions import Fraction as F
import importlib.util
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parents[3] / "energy_closure"
sys.path.insert(0, str(REFERENCE))
spec = importlib.util.spec_from_file_location(
    "two_cut_calibration", REFERENCE / "check.py"
)
apparatus = importlib.util.module_from_spec(spec)
spec.loader.exec_module(apparatus)


def registered():
    earlier = apparatus.forecast()
    lo, hi = earlier["cosine"]

    def poly(x):
        return 64 * x**6 - 80 * x**4 + 24 * x * x - 1

    # dU6/dx = 16x(24x⁴−20x²+3). The last factor increases for x²>5/12.
    assert lo > 0 and lo * lo > F(5, 12) and 24 * lo**4 - 20 * lo * lo + 3 > 0
    p = [poly(lo), poly(hi)]
    book = json.loads((REFERENCE / "books.json").read_bytes())["original"]["books"][
        "Bea"
    ]
    words = apparatus.decode(book)
    result = {}
    for i, cut in enumerate(apparatus.CUTS):
        a, b, c, d = words[10 + 8 * i : 14 + 8 * i]
        center = F(8 * (b - d) - (a - c), 6 * apparatus.G * apparatus.TAU)
        j8 = [center - apparatus.CURRENT_ERROR, center + apparatus.CURRENT_ERROR]
        result[str(cut)] = [float(x) for x in apparatus.product(p, j8)]
    return dict(ratio=[float(x) for x in p], currents=result)


if __name__ == "__main__":
    result = registered()
    path = HERE / "forecast.json"
    if sys.argv[1:] == ["--write"]:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(path.read_bytes()) == result
    print(result)
