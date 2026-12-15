"""All-age return tests on relative spacings, with translation and labels unresolved."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
STAY = Q(503, 1000)  # squared magnitude
UNIT = 10**6
ERROR = Q(1, 10000)


def up(x):
    return -(-x * UNIT // 1)


def down(x):
    return x * UNIT // 1


def gate():
    # All sharp electric inputs facing a vacancy in either inventory.
    jumps = set()
    for base, wr in [(0, (-3, -3, 0)), (-3, (0, 0, -3))]:
        # Choose the charges seen on the two sides of an occupied rank.
        for j in range(7):
            for order in set(permutations(wr)):
                for i in range(4):
                    e = base + j + sum(order[:i])
                    for q in ([1] if j < 6 else []) + list(order[i:]):
                        jumps.add(abs((e + q) ** 2 - e**2))
    assert max(jumps) == 27
    # 333/106 < pi < 355/113. The alternating series bounds sinc.
    z = Q(355, 452) ** 2 + Q(27, 216) ** 2
    lo = Q(333, 424) * (1 - z / 6 + z**2 / 120 - z**3 / 5040)
    assert z < 1 and 1 - lo**2 < STAY
    return sorted(jumps)


def translated(gaps):
    # All eight relative spacings. Wall contacts are absences of shifts.
    assert Q(1414, 1000) ** 2 < 2 and Q(71, 100) ** 2 > STAY
    series = 1 / (16 * Q(1414, 1000) - 1)
    return [STAY**gaps * Q(71, 100) ** k + k * series for k in (0, 1, 2)]


def flanks():
    # Four chosen ranks. In one direction, for m forced initial stays,
    # all extra shifts beyond the first cost the two final stays at shift 1.
    assert STAY * (Q(1, 4) - STAY / 4 - Q(1, 16)) > Q(1, 48)
    # Keep sqrt(STAY) symbolic for the final convex chord inequality.
    return STAY**2 + (1 + STAY) / 4


def calibrate(data, side, c):
    # Reconstruct the signed fringe on the full pair, with .0001 hit error.
    a, d, x, y = [2 * Q(v, data["unit"]) - 1 for v in data["hits"][side]]
    v = c + 8 * ERROR
    avg = (a + d) / 2
    assert min(a, d) > v
    assert (a - v) * (d - v) > (x - avg) ** 2 + (y - avg) ** 2


def read():
    sources = [OUT.with_name(f"{stem}.json") for stem in ("free_return", "phase_bands")]
    first, band = [json.loads(p.read_bytes()) for p in sources]
    assert first["manifest"] == band["manifest"]
    b = max(translated(2))
    coarse = flanks()
    result = dict(
        manifest=first["manifest"],
        inputs={p.name: sha256(p.read_bytes()).hexdigest() for p in sources},
        flux_square_jumps=gate(),
        modulus=15,
        unit=UNIT,
        amplitude_by_empty_ends_upper={
            str(gaps): [up(x) for x in translated(gaps)] for gaps in (2, 3, 8)
        },
        coarse_numerical_radius_upper=up(coarse),
        fresh_collision_upper=up((1 + b**2) / 2),
        repeat_after_copy_upper=up(b**2),
    )
    for side, c in [("N", Q(".65")), ("P", Q(".63"))]:
        calibrate(first, side, c)
        assert c > coarse
        assert min(band[side]["guards"]) >= 22
        result[side] = dict(
            free_contrast_lower=down(c),
            readable_without_change_upper=up((1 - c) / (1 - b)),
            contrast_loss_at_half_lower=down(c - (1 + b) / 2),
            separated_control_loss_lower=down(c - translated(8)[2]),
        )
    return result


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
