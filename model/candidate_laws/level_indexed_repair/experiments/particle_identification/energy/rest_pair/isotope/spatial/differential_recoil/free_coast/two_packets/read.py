"""Check paid words, coast velocities, branch correction and a held shape prediction."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "read.py"))
band, minus, overlap = (C[name] for name in ("band", "minus", "overlap"))
show, cosine = (C["PREV"][name] for name in ("show", "cosine"))
PI, G = C["PI"], C["G"]


def product(a, b):
    corners = [x * y for x in a for y in b]
    return min(corners), max(corners)


def ratio(a, b):
    assert min(b) > 0
    return product(a, (1 / b[1], 1 / b[0]))


def words(arm):
    result = {}
    for key, rows in arm.items():
        for who in ("Ada", "Bea"):
            book = rows["books"][who]
            code = C["decode"](book)
            dates = C["clock"](book)
            assert len(dates["sample"]) == len(dates["read"]) == len(code)
            assert max(dates["sample"]) < min(dates["read"])
            assert result.setdefault(key, code) == code
    return result


def measure(codes, mode):
    plus, minus_port, real, imag = codes["launch"]
    assert (plus, minus_port) == ((G, 0) if mode == 1 else (0, G))
    assert imag == 0
    coherence = band(F(real, G), F(1, G))
    expected = [cosine(mode * x / 64) for x in PI]
    assert coherence[0] <= expected[1][0] <= expected[0][1] <= coherence[1]
    full = None
    for k in (0, 256, 512):
        quantum = C["calibration"](codes[f"standard/{k}"], k)
        row = codes[f"interior/{k}"]
        assert len(row) == 13
        C["boundary"](row[-1])
        x = [band(F(z, 2**18), C["CODE"]) for z in row[:5]]
        p = [band(F(z, 2**18), C["CODE"]) for z in row[5:11]]
        v0, v1 = minus(x[2], x[0]), minus(x[4], x[2])
        for i in (0, 2):
            assert overlap(minus(x[i + 1], x[i]), minus(x[i + 2], x[i + 1]))
        for start in (0, 3):
            assert row[5 + start : 8 + start] == [row[5 + start]] * 3
        wrap = band(F(row[11], 2**35), C["WRAP_ERR"])
        correction = product((max(0, wrap[0]), wrap[1]), C["times"](32, PI))
        dp = minus(p[3], p[2])
        assert overlap(minus(quantum, correction), dp)
        if k == 0:
            assert overlap(v0, v1)
        if k == 256:
            assert C["contains"](v1, 0)
        if k == 512:
            assert overlap(v1, (-v0[1], -v0[0]))
            dv = minus(v1, v0)
            full = (v0, v1, dp, dv, ratio(dp, dv))
    assert full is not None
    wall = codes["wall/0"]
    assert F(wall[7] - wall[5], 2**18) - 2 * C["CODE"] > 5
    return coherence, full


def main():
    new, old = [
        json.loads(gzip.decompress((directory / "books.json.gz").read_bytes()))
        for directory in (HERE, HERE.parent)
    ]
    assert set(new) == {"4", "202"}
    readings = words(new["202"])
    assert readings == words(new["4"])
    for level in ("4", "202"):
        for key, row in old[level].items():
            assert new[level]["1/" + key] == row
    results = [
        measure({k[2:]: v for k, v in readings.items() if k.startswith(f"{m}/")}, m)
        for m in (1, 2)
    ]
    (c1, even), (c2, odd) = results
    assert c2[1] < c1[0] and even[4][1] < odd[4][0]
    # At reversal the imaginary part of the coherence cancels. The measured
    # support bound limits the error of each unit coast and any boundary
    # change of its one-bin overlap below 1e-9 in velocity (see README).
    tolerance = F(1, 10**9)
    adjusted = [minus(flight[3], band(F(0), tolerance)) for flight in (even, odd)]
    angle = [C["sine"](x / 16) for x in PI]
    two_sines = 2 * angle[0][0], 2 * angle[1][1]
    speeds = [ratio(dv, product(c, two_sines)) for dv, c in zip(adjusted, (c1, c2))]
    assert all(C["contains"](s, 16) for s in speeds)
    held = minus(product(adjusted[0], ratio(c2, c1)), band(F(0), tolerance))
    assert overlap(held, odd[3]) and held[1] < even[3][0]
    # Forecast the inertia ordering without reading either kick's two mean
    # momenta or the second packet's positions. The wrap counter uses the
    # pre-kick distribution; the common port shift was checked on a standard.
    impulses = []
    for mode in (1, 2):
        row = readings[f"{mode}/interior/512"]
        wrap = band(F(row[11], 2**35), C["WRAP_ERR"])
        impulses.append(minus(C["times"](2, PI), product(C["times"](32, PI), wrap)))
    vfactor = ratio(even[3], held)
    forecast = product(ratio(impulses[1], impulses[0]), vfactor)
    observed = ratio(odd[4], even[4])
    assert 1 < forecast[0] and overlap(forecast, observed)
    for m, (c, flight), s in zip((1, 2), results, speeds, strict=True):
        print(f"Mode {m} coherence {show(c)}; current coefficient {show(s)}")
        print("  Before, after, impulse, velocity change, inertia:", *map(show, flight))
    print("Second velocity change forecast from first:", show(held))
    print(
        "Second/first finite inertia, predicted and measured:",
        show(forecast),
        show(observed),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
