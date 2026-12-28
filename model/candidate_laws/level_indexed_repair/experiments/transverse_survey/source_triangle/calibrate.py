"""Exact positive-clock feasibility for repeatable paths with measured local waiting."""

from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CLOCKS = (43, 95, 66, 64, 93, 126)
RAD_A, RAD_B, FWD, REV, VIA = (
    "43-66",
    "95-66",
    "43-64-93-126-95",
    "95-126-93-64-43",
    "43-66-95",
)


def residual(arm):
    """Physical caller span minus every interior wait, as a linear form in the clock units."""
    assert arm["complete"]
    coeff = {h: 0 for h in CLOCKS}
    coeff[arm["hops"][0]["sender"]] = arm["callerElapsed"]
    for hop in arm["hops"][1:]:
        coeff[hop["sender"]] -= hop["wait"]
    return tuple(coeff.values())


def diff(*vectors):
    return tuple(row[0] - sum(row[1:]) for row in zip(*vectors))


def equations(arms):
    got = {}
    for path in arms:
        a, b = (arms[path][d] for d in ("0", "3"))
        if a["complete"] and b["complete"]:
            got["dose " + path] = diff(residual(a), residual(b))
    for d in ("0", "3"):
        if all(arms[k][d]["complete"] for k in (FWD, REV)):
            got["reverse " + d] = diff(residual(arms[FWD][d]), residual(arms[REV][d]))
        if all(arms[k][d]["complete"] for k in (VIA, RAD_A, RAD_B)):
            got["spokes " + d] = diff(
                residual(arms[VIA][d]),
                residual(arms[RAD_A][d]),
                residual(arms[RAD_B][d]),
            )
    return {k: v for k, v in got.items() if any(v)}


def check_family(seed, arms):
    """Check both coefficients of every residual as a polynomial in lateral length L."""
    half = Fraction(1, 2)
    # The only L-dependent scale is the duration of a credit at observer 64.
    if seed == "1500":
        intercept = (1, half, 1, 4, 3 * half, 3 * half)
    else:
        intercept = (1, half, half, 7 * half, 1, 9 * half)
    slope = (0, 0, 0, -1, 0, 0)
    assert all(a > 0 and a + 2 * b > 0 for a, b in zip(intercept, slope))
    for path, doses in arms.items():
        expected = (0, 1) if path in (FWD, REV) else (2, 0) if path == VIA else (1, 0)
        for arm in doses.values():
            if arm["complete"]:
                observed = residual(arm)
                assert (
                    tuple(
                        sum(a * b for a, b in zip(observed, c))
                        for c in (intercept, slope)
                    )
                    == expected
                )
    return "every lateral length strictly between 0 and 2"


def analyze():
    surveys = json.loads(gzip.decompress((HERE / "readings.json.gz").read_bytes()))
    for seed, by_mask in surveys.items():
        for mask, row in sorted(by_mask.items(), key=lambda pair: int(pair[0])):
            arms = row["arms"]
            eq = equations(arms)
            if seed == "1500" and mask in ("2", "6", "14"):
                # The ordinary radial composition minus twice the remote-dose
                # equality leaves a positive linear combination of clock units.
                witness = diff(eq["spokes 0"], eq["dose " + VIA], eq["dose " + VIA])
                assert witness == (
                    (0, 1, 2, 0, 0, 0) if mask == "14" else (0, 0, 1, 0, 0, 0)
                )
                conclusion = f"positive clock coefficients forced to zero: {witness}"
            elif seed == "1501" and mask in ("2", "3", "10", "11"):
                witness = eq["dose " + FWD]
                assert witness == (0, 0, 0, 1, 0, 0)
                conclusion = "a credit at 64 would have to last zero"
            else:
                conclusion = check_family(seed, arms)
            print(seed, mask, conclusion)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    analyze()
