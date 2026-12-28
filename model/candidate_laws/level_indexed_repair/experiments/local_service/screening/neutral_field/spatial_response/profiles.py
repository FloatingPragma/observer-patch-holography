"""Integer drive profiles frozen from the published Level 0 contact calibration."""

from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
DOSES = (1, 2, 3, 4, 5, 6, 60)
WITNESSES = (7, 1)
COLD_SEEDS = (6264, 6265)


def profiles():
    pure = json.loads((HERE / "profiles.json").read_text())
    low, high = pure["1"], pure["5"]
    shapes = dict(pure)
    for name, sgn in (("sum", 1), ("difference", -1)):
        doubled = [a + sgn * b for a, b in zip(low, high, strict=True)]
        assert all(x % 2 == 0 for x in doubled)
        shapes[name] = [x // 2 for x in doubled]
    return shapes


def grants(profile, dose, sign):
    return {u: dose * sign * x for u, x in enumerate(profile) if sign * x > 0}
