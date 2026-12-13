"""Route Level 202 contact directory groups to an isolated charge comparison."""

import argparse
from hashlib import sha256
from itertools import product
import json
from math import hypot, sin
from pathlib import Path

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...dynamics import PHASE_DENOMINATOR, RATE
from ...runner import check
from ..row_02.planck import ev
from .eligible import PIN

DIGEST = "cb346a79850179dd246fe8419dc19dfe1db83d5835869ab0b5098ef9e2414c17"
# Compact projection for offline replay. --directory verifies every page count.
COUNTS = {
    "abstained": 53_038_830,
    "boundary": 62_787,
    "formed_to_partner/-3": 982_162,
    "formed_to_partner/3": 980_211,
    "formed_to_third/-3": 210_222,
    "formed_to_third/0": 420_776,
    "formed_to_third/1": 382_277,
    "formed_to_third/3": 209_806,
    "formed_to_third/4": 382_189,
    "held_to_held/-1": 4_462_273,
    "held_to_held/-3": 1_487_804,
    "held_to_held/-4": 4_460_763,
    "held_to_held/0": 16_355_237,
    "held_to_held/1": 4_458_613,
    "held_to_held/3": 1_488_686,
    "held_to_held/4": 4_462_051,
    "held_to_nonsingle/-1": 3_585_008,
    "held_to_nonsingle/-3": 1_196_987,
    "held_to_nonsingle/-4": 3_588_683,
    "held_to_nonsingle/0": 2_390_006,
    "held_to_nonsingle/3": 1_195_364,
    "quiet": 372_440_984,
    "strict/-3": 3_124_617,
    "strict/0": 6_253_198,
    "strict/3": 3_123_555,
}
Q = {x: CHARGE_THIRDS[i] for x, i in zip("VCULD", (0, 1, 4, 5, 6), strict=True)}
SETS = {
    "formed_to_partner": ("UL", "UL"),
    "formed_to_third": ("UL", "VCULD"),
    "held_to_held": ("CUL", "CUL"),
    "held_to_nonsingle": ("CUL", "VD"),
}


def verify(path):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError("Different LDC directory")
    data = json.loads(raw)
    assert data["manifest_sha256"] == PIN
    assert {k: v["count"] for k, v in data["groups"].items()} == COUNTS
    assert {
        k: sum(p[2] for p in v["pages"]) for k, v in data["groups"].items()
    } == COUNTS


def cost(delta, field):
    """Sharp charge launch, field outward at the first holder on release."""
    if not delta or abs(delta) not in (1, 3, 4):
        raise ValueError("Need a resolved charge transfer")
    d = delta * (2 * field + delta) / (2 * PHASE_DENOMINATOR)
    w = hypot(RATE, d)
    excess = RATE**2 / (w + d) if d > 0 else w - d
    p = (RATE * sin(w) / w) ** 2
    return dict(
        delta=delta,
        release_field=field,
        p1=p,
        p2=(RATE * sin(2 * w) / w) ** 2,
        odd=0.5 - d * p / RATE,
        gap=2 * w,
        excess=excess,
        nominal_excess_eV=ev(excess, 1),
    )


def route(name, count):
    family, _, tag = name.partition("/")
    r = dict(count=count, eligible_lower=0, eligible_upper=0, example=None, reason=None)
    if family == "strict":
        # Orient the follow-up from the old double to the old vacancy.
        moved = int(tag) != 0
        r.update(
            eligible_lower=count,
            eligible_upper=count,
            launches=["UL" if moved else "LU"],
            example=cost(-3, 3) if moved else cost(3, 0),
        )
    elif family in SETS:
        delta = int(tag)
        launches = sorted(
            a + b for a, b in product(*SETS[family]) if Q[b] - Q[a] == delta
        )
        assert launches and (family != "formed_to_partner" or delta)
        r["launches"] = launches
        allowed = [s for s in launches if "D" not in s]
        if not delta:
            r["reason"] = (
                "No charge contrast. Different equal-charge labels would need another reader."
            )
        elif not allowed:
            r["reason"] = "The receiver is a double outside the release domain."
        elif allowed != launches:
            r.update(
                eligible_upper=count,
                reason="Need receiver load to distinguish a single lower from a double.",
            )
        else:
            r.update(eligible_lower=count, eligible_upper=count, example=cost(delta, 0))
    elif name == "quiet":
        r.update(
            eligible_upper=count,
            reason="A quiet primary comparison alone does not give the settled loads and charges.",
        )
    elif name == "boundary":
        r["reason"] = "The other home is outside the paired core."
    elif name == "abstained":
        r["reason"] = "No mutually enrolled comparison on this link."
    else:
        raise ValueError(name)
    return r


def read():
    groups = {name: route(name, n) for name, n in COUNTS.items()}

    def total(names):
        return {
            k: sum(groups[name][k] for name in names)
            for k in ("count", "eligible_lower", "eligible_upper")
        }

    bookings = [k for k in groups if k.partition("/")[0] in SETS]
    subset = total([k for k in bookings if not k.startswith("formed_to_partner/")])
    remaining = COUNTS["quiet"] - subset["count"]
    # Count bounds from an independent issuer scan do not identify addresses.
    raw = Path(__file__).with_name("eligible.json").read_bytes()
    index = json.loads(raw)
    assert index["manifest_sha256"] == PIN
    c = index["counts"]
    assert c["core_original_partner"] == sum(
        COUNTS[k] for k in bookings if k.startswith("formed_to_partner/")
    )
    assert c["all_three_core"] + c["third_with_H_outside"] == sum(
        COUNTS[k] for k in bookings if k.startswith("formed_to_third/")
    )
    cap = c["settled_B_2"] + c["third_with_H_outside"]
    extra = max(0, COUNTS["formed_to_third/-3"] - cap)
    lower = subset["eligible_lower"] + extra
    return dict(
        release=index["release"],
        run=index["run"],
        manifest_sha256=PIN,
        issuer_sha256=sha256(raw).hexdigest(),
        with_issuer_counts=dict(
            third_double_upper=cap,
            third_minus3_lower=extra,
            bookings_lower=total(bookings)["eligible_lower"] + extra,
            quiet_lower=lower,
            distinct_strict_or_quiet_lower=lower
            + total([k for k in groups if k.startswith("strict/")])["count"],
        ),
        directory_sha256=DIGEST,
        protocol="Fresh sharp launch on one isolated enrolled pair with unequal charges. Examples set the pre-write field to zero on strict pairs and the release field to zero on bookings.",
        groups=groups,
        bookings=total(bookings),
        strict=total([k for k in groups if k.startswith("strict/")]),
        bookings_inside_quiet=subset,
        unbooked_quiet=remaining,
        quiet_with_booking_information=dict(
            count=COUNTS["quiet"],
            eligible_lower=subset["eligible_lower"],
            eligible_upper=remaining + subset["eligible_upper"],
        ),
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__ or (args.write and not args.directory):
        parser.error("Enable assertions and supply --directory when writing")
    if args.directory:
        verify(args.directory)
    path = Path(__file__).with_suffix(".json")
    r = read()
    if args.write:
        path.write_text(json.dumps(r, indent=2, allow_nan=False) + "\n")
    check(r, json.loads(path.read_bytes()))
    print("Contact groups and isolated charge comparisons verified")
