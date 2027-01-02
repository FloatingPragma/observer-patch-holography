"""Exact gate margins and free-versus-supported timing tests on the 1486 graph."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


ELL, P = Q(1, 4), Q(3, 8)
B, HORIZON = Q(1, 10**6), 475
SHIFT = Q(113, 1000)
LOSS = Q(1, 1000)


def bounds():
    # Uniform envelope for h, D, and the loss as a fraction of length.
    assert B * HORIZON**2 / (2 * (1 - B * HORIZON)) < SHIFT
    assert 2 * B * HORIZON < LOSS
    assert ELL + SHIFT < P
    for s in range(18):
        onset = 4 * (82 + 4 * s) - 1 - Q(1, 4)
        assert 800 + ELL + SHIFT < onset + HORIZON
        assert 799 + P + 2 * P < onset + HORIZON
        assert 20 + 1 < onset
        assert onset + 1 < 4 * (152 - 1) - Q(1, 64)


def margins(fit):
    ids = fit["U"]
    assert tuple(ids) == (19, 8, 21, 38, 23, 10, 3, 40)
    peers = dict(zip(ids, fit["P"]["PEERS"], strict=True))
    assert set(peers[8]) == {19, 21, 3}
    kept = {(21, 38), (38, 21), (23, 38)}
    count = 0
    # Include the upper endpoint of q for the worst case of several bounds.
    for q in (Q(1, 64), Q(1, 128), Q(1, 2**24)):
        for eta in (0, q):
            values = (eta, -ELL, 0, -q, -q - P, -q - eta, 2 * eta, -q - 2 * eta)
            z = dict(zip(ids, values, strict=True))
            if eta:
                assert len(set(values)) == 8
            assert z[23] < -ELL - SHIFT < -ELL < min(z[i] for i in peers[8])
            assert z[21] - z[38] == q and z[38] - z[23] == P
            for i in ids:
                for j in peers[i]:
                    assert i in peers[j]
                    d = abs(z[i] - z[j])
                    assert 0 < d <= P
                    if (i, j) in kept:
                        continue
                    a = 2 * q if (i, j) == (38, 23) else 0
                    if a:
                        assert d == P
                    # r - n ranges from a supported lower bound to a
                    # free upper bound. Test the earliest permitted gate.
                    lo = (1 - LOSS) * d - a
                    hi = d + (SHIFT if 8 in (i, j) else 0)
                    gate = 1 - LOSS * {8: ELL, 23: P}.get(j, 0)
                    assert 0 < lo <= hi < gate <= 1
                    count += 1
    assert count == 6 * (16 - len(kept))
    return count


def intervals():
    # Use r=exp(bH)>1 rational. In units of 1/b, the send span is
    # log(r), the supported span log(y), and the free span f*(r-1).
    # Bound log(r) by (r-1) - (r-1)^2/(2r) by integration.
    n = 0
    for d in (ELL, ELL + Q(1, 128)):
        for f in (1, 1 + Q(1, 10000)):
            for r in (1 + Q(1, 10000), 1 + Q(1, 10**7)):
                y = (r * f + 2 * B * d) / (f + 2 * B * d)
                hi = (r - 1) - (r - 1) ** 2 / (2 * r)
                assert 1 < y < r
                assert f * (r - 1) - hi >= (r - 1) ** 2 / (2 * r) > 0
                n += 1
    span = 4 * (198 - 152)
    assert B * span**2 / 2 == Q(16928, 10**6)
    for a, c, e in ((1, 1, 1), (Q(2, 3), Q(3, 7), Q(8, 3)), (12, Q(1, 10), Q(1, 15))):
        # Clocks 19, 8, 21 multiply the common duration by a, c, e.
        # Early sends 1 and 2 recover ratios along the chain.
        to19 = Q(4 * a, 4 * c)
        to8 = Q(12 * c, 12 * e)
        assert to19 * to8 == Q(a, e)
        assert (B / e) * (a * span) / (to19 * to8) == B * span
    return n


def check(folder=None):
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if folder is None:
        folder = Path(__file__).resolve().parent
    forecast = (
        folder.parents[2]
        / "experiments/tidal_shape/reply_area/three/echo/ring/pitch"
        / "transfer/list/click/arms/twins/exchange/fit.py"
    )
    fit = run_path(str(forecast))
    bounds()
    print(margins(fit), "directed gate controls")
    print(intervals(), "late interval comparisons")


if __name__ == "__main__":
    check()
