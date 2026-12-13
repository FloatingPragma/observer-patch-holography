from itertools import product
import json
from pathlib import Path

from .study import CAP, CHARGE_THIRDS, LABELS, MOVE, STAY, histories, read, report


def test_replay():
    chart = report()
    assert chart == json.loads(Path(__file__).with_name("result.json").read_text())
    for name, r in chart["predictions"].items():
        assert len(r["sharp_paths"]) == 7
        assert r["reverse"] == 1
        assert r["reverse_after_link_copy"] == (1 if name == "upper" else 0.5)
        assert r["sharp"] == (
            [13 / 32, 1 / 4, 1 / 8, 1 / 16, 5 / 32]
            if name == "upper"
            else [9 / 32, 1 / 4, 1 / 8, 1 / 16, 9 / 32]
        )


def test_all_arms_and_signs():
    for label, m in product(LABELS, (0, 1, -1, 3, -3)):
        q = CHARGE_THIRDS[label]
        seen = histories(label, m)
        assert len(seen) == 7
        for (site, fs), z, route in seen:
            expected = tuple(
                m + q
                if route == "s...m" and j == 4
                else m - q
                if route[j] == "m"
                else m
                for j in range(5)
            )
            assert fs == expected
            assert all(0 <= CAP - f * f <= CAP for f in fs)
            assert site == (4 if route == "s...m" else route.count("m") % 5)
            assert z == STAY ** route.count("s") * MOVE ** route.count("m")


def test_exact_autocorrelation():
    # Independent closed form, including complex phase and direction reversal.
    for label, d, phase, n in product(
        LABELS, (1, -1, 3, -3), (1, -1, 1j, -1j), (5, 6, 7, 8)
    ):
        q = CHARGE_THIRDS[label]
        arms = {0: 1, d: phase}
        j = (
            sum(complex(z).conjugate() * arms.get(m + q, 0) for m, z in arms.items())
            / 2
        )
        predicted = 1 / 4 + 2 ** (-n) + 2 * ((STAY**2).conjugate() * MOVE**n * j).real
        assert read(label, arms, n=n)[0] == predicted
        assert read(label, arms, True, n=n) == read(label, {0: 1}, n=n)
        if n == 5 and d == q and phase == 1j:
            assert predicted == 11 / 32
            assert read(label, {0: 1, -d: phase})[0] == 7 / 32


def test_same_address_distribution_as_neutral():
    neutral = read(4, {0: 1})
    for label in (1, 5):
        q = CHARGE_THIRDS[label]
        three = {-q: 1 - 1j, 0: 2, q: 1 + 1j}
        assert read(label, three) == neutral
        assert read(label, three, True) == read(label, {0: 1})
        assert read(label, {-m: z for m, z in three.items()}) == read(label, {0: 1})
