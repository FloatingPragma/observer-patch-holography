"""Read both paid books, the earlier direction control and the finite loader bounds."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parents[4]
sys.path.insert(0, str(EXPERIMENTS / "energy_closure"))
from check import ENERGY_ERROR, G, T, TAU, clock, decode  # noqa: E402

CUTS = (31, 32, 33)
EXPECTED = {
    "bin30": (0, 0, 0),
    "bin31": (1, 0, 0),
    "bin32": (1, 1, 0),
    "bin33": (1, 1, 1),
    "left-spill": (F(9, 10), 0, 0),
    "right-spill": (1, 1, F(1, 10)),
}


def read_chamber():
    with gzip.open(HERE / "books.json.gz") as stream:
        arms = json.load(stream)
    assert set(arms) == set(EXPECTED)
    for case, expected in EXPECTED.items():
        arm = arms[case]
        assert (arm["level"], arm["paid"]) == (202, 197734)
        readings = []
        for who, home, final in (("Ada", 0, 21709), ("Bea", 5, 44202)):
            book = arm["books"][who]
            words = decode(book)
            assert len(words) == 10 and book["home"] == home
            assert clock(book)["read"][-1] == final
            readings.append(words)
        assert readings[0] == readings[1]
        words = readings[0]
        for code, p in zip(words[:3], expected, strict=True):
            assert abs(F(code, G) - p) <= F(1, 2 * G)
        # At time TAU/2, the commutator for a half-line population has
        # eigenvalues +/-128 on its crossing bond and is zero elsewhere.
        # Allow half a code and the chamber's numerical allowance.
        for code, p in zip(words[3:6], expected, strict=True):
            assert abs(F(code, G) - p) <= 128 * TAU / 2 + F(1, 2 * G) + F(1, 10**6)
        assert 128 * TAU / 2 == F(1, 256)
        estimates = [F(8 * words[k + 1] - words[k], 3 * G * T) for k in (6, 8)]
        work = estimates[0] - estimates[1]
        if case.endswith("spill"):
            assert (
                F(73635, 1000)
                < work - 2 * ENERGY_ERROR
                < work + 2 * ENERGY_ERROR
                < F(73645, 1000)
            )
            assert words[1] == (0 if case == "left-spill" else G)
            outside = 1 - F(words[0] - words[2], G)
            assert abs(outside - F(1, 10)) <= F(1, G)
        else:
            assert work == 0


def read_earlier_receiver():
    path = EXPERIMENTS / "particle_identification/energy/flight/direction/books.json.gz"
    with gzip.open(path) as stream:
        arms = json.load(stream)["arms"]
    actual = []
    for side in ("left", "right"):
        report = arms[f"{side}/1/coupled"]["remoteHeld"]
        bits = []
        for key in report["slotBits"]:
            row = report["issuedPages"][key]
            payers = [
                row["priority"][w % 8 - 3]
                for w in bytes.fromhex(row["words"])
                if w % 8 >= 3
            ]
            bits.append({(2766, 2764, 3108): 1, (2764, 2766, 3108): 0}[tuple(payers)])
        assert len(bits) == 96
        words = [
            sum(bit << k for k, bit in enumerate(bits[n : n + 24]))
            for n in range(0, 96, 24)
        ]
        assert words == report["decoded"] == arms[f"{side}/1/coupled"]["words"]["56/1"]
        actual.append(words)
    assert actual == [
        [7922432, 7922566, 5222301, 5222582],
        [7922967, 7922834, 5223424, 5223143],
    ]
    assert (
        arms["left/1/clamp"]["words"]
        == arms["right/1/clamp"]["words"]
        == arms["local/1/clamp"]["words"]
    )


def bound_checks():
    threshold_sq = F(1, 12)  # [1/(2 sqrt(3))]^2
    lower, upper = F(9175, 100000), F(9176, 100000)
    assert lower * (1 - lower) < threshold_sq < upper * (1 - upper)
    # For an eligible route, p and n are the masses on its two target
    # bins, with n on the wrong side. Leakage may live on either side.
    for p0 in range(11):
        for n0 in range(11 - p0):
            p, n = F(p0, 10), F(n0, 10)
            for w in range(n0, 11 - p0):
                e = F(w, 10)
                assert p * n <= e * (1 - e)
    # Jensen follows from one Cauchy-Schwarz on the two square-root
    # weight vectors. The strict example bounds three independent terms.
    e, leak = F(4, 100), F(5, 1000)
    assert e * (1 - e) < F(196, 1000) ** 2
    assert leak * (1 - leak) < F(71, 1000) ** 2
    assert (F(196 + 71, 1000) + leak) ** 2 < threshold_sq
    # The calibration control has zero wrong side, target coherence zero,
    # and one exterior-adjacent bond with imaginary coherence exactly 0.3.
    assert F(1, 10) * F(9, 10) == F(3, 10) ** 2 > threshold_sq


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read_chamber()
    read_earlier_receiver()
    bound_checks()
    print(
        "Six loading standards verified in both journals, plus 192 earlier directional readout bits."
    )
    print(
        "Wrong-side threshold 9.175%–9.176%. Two zero-wrong-side spill controls return work 73.635–73.645."
    )
