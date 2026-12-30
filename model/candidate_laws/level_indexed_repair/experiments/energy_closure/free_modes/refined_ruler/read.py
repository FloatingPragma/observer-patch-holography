"""Read three relative frequencies at each resolution and compare shape without units."""
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
old = run_path(str(HERE.parent / "read.py"))
phase = run_path(str(HERE.parent / "phase_drift/read.py"))
sub, div, overlaps = (old[k] for k in ("sub", "divide", "overlaps"))


def ratio(y):
    return div(sub(y[2], y[1]), sub(y[1], y[0]))


def refine(r):
    assert r[0] > -2
    return old["sqrt_bounds"](2+r[0])[0], old["sqrt_bounds"](2+r[1])[1]


def fine(books):
    codes = phase["clocks"]({"books": books})
    gain, dwell = old["GAIN"], old["T"]
    rows = list(zip(*[iter(codes)] * 4, strict=True))
    assert [row[0] for row in rows] == [256, 768, 1280]
    frequencies = []
    for _, purity, slow, fast in rows:
        assert purity == gain
        # Detector half-count, numerical allowance, and unknown orthogonal power.
        err = F(1, 2 * gain) + F(1, 10**9) + 2 * old["PURITY_ERROR"]
        estimates = []
        for k, t in ((slow, dwell), (fast, dwell/2)):
            val = F(k, gain)
            # Both mounted spectra lie in [0,2048], giving t*frequency <= 1/4.
            assert 0 < val-err < val+err < F(1, 3)
            estimates.append((phase["asin"](val-err)[0]/t, phase["asin"](val+err)[1]/t))
        assert overlaps(*estimates)
        frequencies.append((max(q[0] for q in estimates), min(q[1] for q in estimates)))
    return ratio(frequencies)


def main():
    prior = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    fresh = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    for name in ("free", "standard"):
        results = []
        for level in ("4", "202"):
            coarse = []
            for who in ("Ada", "Bea"):
                samples = old["decode"](prior[level][name]["books"][who])[4:7]
                assert [x for x, _ in samples] == [1, 9, 25]
                coarse.append(ratio([y for _, y in samples]))
            assert coarse[0] == coarse[1]
            r = coarse[0]
            measured = fine(fresh[level][name]["books"])
            assert overlaps(r, measured) == (name == "standard")
            assert overlaps(refine(r), measured) == (name == "free")
            results.append((r, refine(r), measured))
        assert results[0] == results[1]
        print(name, *([round(float(x), 9) for x in pair] for pair in results[0]))


if __name__ == "__main__":
    main()
