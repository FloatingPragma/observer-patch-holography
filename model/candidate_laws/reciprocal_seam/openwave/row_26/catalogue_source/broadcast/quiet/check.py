"""Two-path limit and a comparison that misses the first number line."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from math import exp, sqrt
from pathlib import Path

from scipy.special import j0

from ..ledger import balance


def audit(row, case):
    assert row["face"] == case["face"]
    omega = row["omega"]
    lap = float(Fraction(row["one_lap"]))
    w = float(Fraction(row["common_pulse"]))
    mu = lap / omega
    vis = exp(-2 * mu)
    contrast = vis * j0(4 * sqrt(lap * row["occupied"]["input"]) / omega)
    limit = (vis - contrast) / (1 - vis)
    spent = row["blank"]["common"]
    assert 0 < contrast < vis < 1
    assert abs(limit * spent - case["assisted"]["excess_work"]) < 1e-13
    assert abs(spent - w * (1 - vis) / 2) < 1e-13
    # Reversing the relative sign makes the change negative. A path
    # copy or a single pulse gives equal probabilities on both inputs.
    for a, b in [(0.5, -0.5), (0.5, 0.5), (1, 0), (0.25, -0.5)]:
        blank = a * a + b * b + 2 * a * b * vis
        full = a * a + b * b + 2 * a * b * contrast
        assert full - blank <= limit * blank + 1e-14
        assert (abs(full - blank - limit * blank) < 1e-14) == (a == -b)

    # On both orders the odd vacuum return probability sums to
    # (1+vis^2)/2. The full return has the additional common overlap.
    odd_loss = (1 - vis**2) / 2
    loss = 1 - ((1 + vis) ** 2 + exp(-w / 3) * (1 - vis) ** 2) / 4
    assert 0 < odd_loss < loss < 1
    # Home on the centred control. The c5 number lines from ±sqrt(mu)
    # carry the same Gaussian normalization. No common pulse at home.
    z = sqrt(mu)
    home = [exp(-mu) * abs((z**k + (-z) ** k) / 2) ** 2 / k for k in (1, 2)]
    assert home[0] == 0 < home[1]
    return dict(
        face=row["face"],
        blank_common=spent,
        additional_common=case["assisted"]["excess_work"],
        maximal_ratio=limit,
        blank_odd_nonzero=odd_loss,
        blank_full_nonzero_lower_bound=loss,
        centred_home_joint_n1_n2=home,
    )


def run(mounted):
    data = balance.run(mounted)
    assert balance.read.m.matches(balance.HERE / "readings.json", data)
    cases = json.loads((balance.read.HERE / "readings.json").read_bytes())["cases"]
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        ledger_sha256=sha256((balance.HERE / "readings.json").read_bytes()).hexdigest(),
        comparisons=[audit(r, c) for r, c in zip(data["cases"], cases, strict=True)],
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--archive", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    record = run(args.archive)
    path = Path(__file__).with_name("readings.json")
    if args.write:
        path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    assert balance.read.m.matches(path, record)
    print("Verified two-path bounds and the missing first line.")
