"""Bound a missing recoil using payment words on three arms at observer 18."""

from fractions import Fraction as F
from math import asin, degrees
from gzip import decompress
import json
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SKY = (
    HERE
    / "../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/sky"
)
SITES = ("18", "7", "35", "9")


def issues(word):
    return sum(x < 3 for x in bytes.fromhex(word))


def radial(row, n):
    def extra(i, j):
        return issues(row["sales"][str(n)][i]["books"][j]) - issues(
            row["blank"].get(j, "")
        )

    def d(i, j):
        return F(extra(i, i) + extra(j, j) - extra(i, j) - extra(j, i), 3 * n)

    r = [d("18", i) for i in SITES[1:]]
    g = [
        [(r[i] + r[j] - d(u, v)) / 2 for j, v in enumerate(SITES[1:])]
        for i, u in enumerate(SITES[1:])
    ]
    return r, g


INTERVAL = run_path(str(HERE / "oblique.py"))
Box = INTERVAL["Box"]
SCALE = INTERVAL["SCALE"]


def load(path, digest):
    text = decompress(path.read_bytes())
    assert sha256(text).hexdigest() == digest
    return json.loads(text)


def height(r, g):
    one = Box(1)
    a, b, c = [
        Box(g[i][j]) / Box(r[i] * r[j]).sqrt() for i, j in ((1, 2), (0, 2), (0, 1))
    ]
    det = one + Box(2) * a * b * c - a * a - b * b - c * c
    weights = [
        (one - x) * (one + x - y - z) for x, y, z in ((a, b, c), (b, c, a), (c, a, b))
    ]
    assert all(x.lo > 0 and x.hi < SCALE for x in (a, b, c))
    assert det.lo > 0 and all(w.lo > 0 for w in weights)
    return (det / sum(weights, Box(0))).sqrt()


def main():
    sky = load(
        SKY / "sky.json.gz",
        "7b9e1b464253f2085d42aacd2389706da7c87eedc094affb6ed51f9e8dfe4f4b",
    )
    prior = load(
        SKY.parent / "books.json.gz",
        "5849bb15cb114ff95ea14528dcc294801dada5e984fac7fa28810a76dfeacde1",
    )
    assert sky["roster"]["18"] == [[7, 35, 9], [7, 9, 35]]
    results = {}
    assert set(sky["cases"]) == {"3,3,0,0,0", "4,0,1,0,1", "4,1,1,0,0"}
    for name, row in sky["cases"].items():
        pair = prior["pairs"][name]["7/20"]
        movement = name == "4,1,1,0,0"
        assert pair["opening18"] + 1 == (56 if movement else 54)
        assert row["prefix"]["18"] == ("05" if movement else "03")
        for i in SITES:
            assert row["prefix"].get(i, "") + row["blank"].get(i, "") == pair["shots"][
                0
            ]["books"].get(i, "")
        for n in (40, 720, 2880):
            for i in SITES:
                buyer, _, dose = row["sales"][str(n)][i]["grant"]
                assert buyer == int(i) and dose == n
            r, g = radial(row, n)
            results[name, n] = r, g
            h = height(r, g)
            assert h.lo > 7 * SCALE // 10 and h.hi - h.lo < 10**4
            if n == 2880:
                q = 70007282 if movement else 70010000
                assert q * SCALE <= h.lo * 10**8 and h.hi * 10**8 < (q + 1) * SCALE
            print(
                name,
                n,
                "minimum fraction %.9f, angular threshold %.5f degrees"
                % (h.lo / SCALE, degrees(asin(h.lo / SCALE))),
            )
    for n in (40, 720, 2880):
        assert results["3,3,0,0,0", n] == results["4,0,1,0,1", n]
        assert (results["3,3,0,0,0", n] == results["4,1,1,0,0", n]) == (n == 40)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
