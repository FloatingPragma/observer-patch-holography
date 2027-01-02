"""A release and tangent launch on matched blocks. See TANGENT.md."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "two_cuts.py"))
C = T["C"]
READ = T["W"]["R"]["read"]
DIGEST = "79a87e9c145a08d960fc229f394ec059aaaa53ed9236b0d03297a8d3e1a901af"
GRANTS = (0, 13, 312, 313, 380, 381, 520, 521, 659, 660, 727, 728, 1027, 1040)
A, B = F(5, 13), F(145, 338)


def observations():
    early = READ(HERE / "two_cuts.json.gz", T["DIGEST"])
    panels = READ(HERE / "tangent.json.gz", DIGEST)
    assert len(panels) == len(early) == 2
    common = {}
    for (key, *trials), (other, *old) in zip(panels, early, strict=True):
        rev = key[0]
        assert key == other == [rev, 0, 0, 0, 113, 118]
        counts = {}
        for expected, (grant, start, *laps) in zip(GRANTS, trials, strict=True):
            assert len(laps) == 104 and start == [121, 122]
            x, source = C["infer"](laps, rev)
            assert x == expected and grant == [3, x, 10, 1040 - x]
            assert source == F(104 * x, 60216 + 87 * x)
            u, cuts, _ = old[x]
            assert u == x
            T["replay"](x, rev, [grant, start, *laps[:5]], cuts)
            C["verify"](laps, x, start, rev)
            counts[x] = tuple(sum(len(raw[i]) for _, raw in laps) for i in (0, 1))
            assert counts[x] == (9984 + 12 * x, 22464 - 12 * x)
        assert counts[520] == (16224, 16224) and counts[521] == (16236, 16212)
        ratio = {x: F(a, b) for x, (a, b) in counts.items()}
        assert ratio[728] / ratio[13] == ratio[1027] / ratio[312] == 3
        assert ratio[727] / ratio[13] == ratio[1027] / ratio[313] < 3
        if common:
            assert counts == common
        common = counts
        print(
            "Reversed priority",
            rev,
            "14 blocks, 1456 purchases, all counts and returns.",
        )
    assert {panel[0][0] for panel in panels} == {False, True}


def peak(s):
    return s * (3 - s * s) / 2


def gradient(s):
    return 3 * (1 - s * s) / (3 - s * s)


def optics():
    # Polynomial identity for q=3, checked at more points than the degree.
    for s in map(F, range(6)):
        h = peak(s)
        assert 3 * (1 - s * s) * (3 - h) - 3 * (1 - h) * (3 - s * s) == 3 * s * (
            1 - s
        ) * (3 + s)
    # A zero-lambda control on just the candidate pair and neighbour.
    p = 10**5

    def launch(x):
        q = F(832 + x, 1872 - x) / F(845, 1859)
        return q + (q - 1) / F(p - 1)

    assert launch(13) == 1 and launch(727) < 3 < launch(728)
    assert launch(0) < 1
    v = (B + A) / (B - A)
    upper = v * (1 - A) / (1 + A)
    assert v == F(55, 3) and upper == F(220, 27)
    # Low solution of peak(s)=1/upper.
    lo, hi = F(82, 1000), F(8201, 100000)
    assert 0 < lo < hi < 1 and peak(lo) < 1 / upper < peak(hi)
    factor = (v - 1) / (upper - 1)
    assert factor == F(468, 193)

    def interval(x):
        z = F(x - 520, 520)
        k = factor * (1 + B * z) / (1 - A * z)
        return k * gradient(hi), k * gradient(lo)

    assert interval(659)[1] < 3 < interval(660)[0]
    z = F(659 - 520, 520)
    assert factor * (1 + B * z) / (1 - A * z) > 3
    for x in range(1041):
        z = F(x - 520, 520)
        d = (1 - A * z) / (factor * (1 + B * z))
        assert 0 < d <= 1 and d == 1 - (1 - 1 / factor) * (1 + z) / (1 + B * z)
        assert (1 + (upper - 1) / d) / (1 + (upper - 1) * factor) == (1 + A * z) / (
            1 - A * z
        )
    assert interval(660)[0] > F(30038, 10000)
    assert interval(728)[0] > F(3342, 1000)
    print("Sharp count threshold at 660 for the fraction at 3, 380 at the other end.")


def check():
    optics()
    observations()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
