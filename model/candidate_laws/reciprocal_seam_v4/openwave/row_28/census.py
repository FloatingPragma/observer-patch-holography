"""Conditional horizon calibration and resolution of a two-signal clock test."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

RECORD = Path(__file__).with_suffix(".json")
ROOT = RECORD.parent.parent / "slice202" / "receipts" / "level202-r13952"
SHA = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
PIXEL = F("1.6309682414")
ELL = D("1.616255e-35")
C = D(299792458)
CELLS = 20 * 4**202


def shared(root=ROOT):
    def read(name, pin):
        b = (root / name).read_bytes()
        if sha256(b).hexdigest() != pin:
            raise ValueError(name)
        return json.loads(b)

    manifest = read("manifest.json", SHA)
    assert manifest["schema"] == "reciprocal-seam-v4.shared-primary.v1"

    def checked(name):
        return read(name, manifest["files"]["level202-r13952/" + name]["sha256"])

    home = checked("level202-central.json")
    reg = checked("registration.json")
    geometry = checked("material/geometry.json")
    assert reg["primary"] == "shared v3 and v4"
    assert reg["release"] == manifest["release"] == home["release"]
    assert reg["seed"] == manifest["seed"] == home["base_seed"] == 2026120202
    assert (
        reg["observer_address"] == geometry["center"] == home["observer_native_address"]
    )
    assert geometry["address_base"] == home["key_offset_base"]
    observer = int(geometry["center"]) - int(geometry["address_base"])
    assert observer == 1597151118 and geometry["level"] == home["level"] == 202
    n = home["last_exact_version"]
    assert n == manifest["last_exact_version"] == 13952
    assert home["first_halo_version"] == n + 1
    assert manifest["closure_certified"] is home["closure_certified"] is False
    assert manifest["origin_count"] == home["origin_count"] == 284099809
    return dict(
        release=manifest["release"],
        manifest=SHA,
        level=home["level"],
        observer_zero_offset=observer,
        productive_ticks=n,
        origins=home["origin_count"],
        closure_certified=False,
        proper_lapse_measured=None,
        horizon_area_measured=None,
    )


def pi_bounds():
    """Machin identity with alternating remainders, exact rational endpoints."""

    def arc(q):
        low = sum(F((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(40))
        return low, low + F(1, 81 * q**81)

    a, b = arc(5)
    c, d = arc(239)
    return 16 * a - 4 * d, 16 * b - 4 * c


def dec(x):
    return D(x.numerator) / D(x.denominator)


def observed_losses(m, r, k, budget):
    """Sharp floor counter with arbitrary initial phase. Radius in Planck lengths."""
    low, high = (s * r * r for s in k)
    assert 0 < low < high < 1
    # Echo of the second signal, by the atanh series.
    assert m + 2 * r * (1 + high / (3 * (1 - high))) < budget
    # d=m(1−sqrt(1−s)). Compare s with exact integer thresholds.
    for j in range(10):
        if F(j * (2 * m - j), m * m) < low < high < F((j + 1) * (2 * m - j - 1), m * m):
            return [j, j + 1]
    raise ValueError("No separated integer cell in this test range")


def read():
    primary = shared()
    lower, upper = pi_bounds()
    k = (4 * lower / (CELLS * PIXEL), 4 * upper / (CELLS * PIXEL))
    # b=(4/K)^(1/3). Integer floor, then two more digits for the lower bound.
    left, right = 0, 10**42
    while right - left > 1:
        mid = (left + right) // 2
        if k[1] * mid**3 < 4:
            left = mid
        else:
            right = mid
    n = right
    assert k[1] * (n - F(83, 1000)) ** 3 < 4 < k[0] * n**3
    # Two lower bounds in the proof, m/b ≤ 1.1 and m/b > 1.1.
    assert F(5, 3) ** 2 > F(7, 5) ** 2 * F(11, 10) ** 3
    assert -3 * F(83, 1000) + F(7, 5) > 1
    assert F(4) * 10 / 11 > (F(3005, 1000) - F(11, 10)) ** 2
    assert F(3005, 1000) * (n - F(83, 1000)) > 3 * n + 1
    short = primary["productive_ticks"]
    ceiling = k[1] * short**3 / 54
    assert ceiling < F("4.69e-112")
    trials = []
    for m, r, budget in (
        (5000, F(3728), short),
        (n, n - F(2, 5), 3 * n + 2),
        (10**41, F(10**41), 3 * 10**41 + 7),
    ):
        trials.append(
            dict(
                emission_interval=m,
                radius_over_ell=str(r),
                centre_budget=budget,
                screen_losses=observed_losses(m, r, k, budget),
                larger_losses=observed_losses(m, r, [z / 4 for z in k], budget),
            )
        )
    with localcontext() as ctx:
        ctx.prec = 40
        K = dec(k[0])
        radius = ELL / K.sqrt()
        return dict(
            primary=primary,
            if_screen_is_horizon=dict(
                cells=CELLS,
                area_per_cell_lP2=str(dec(PIXEL)),
                planck_length_m=str(ELL),
                radius_m=f"{radius:.12E}",
                lambda_m_inverse_square=f"{3 * K / ELL**2:.12E}",
                vacuum_rate_per_s=f"{C / radius:.12E}",
                acceleration_per_s2=f"{(C / radius) ** 2:.12E}",
            ),
            conditional_integer_test=dict(
                prefix_deficit_upper_exclusive="4.69e-112",
                minimum_centre_budget=3 * n + 2,
                designs=trials,
            ),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    receipt = read()
    if receipt != json.loads(RECORD.read_bytes()):
        raise ValueError("Changed comparison")
    print(json.dumps(receipt, indent=2))
