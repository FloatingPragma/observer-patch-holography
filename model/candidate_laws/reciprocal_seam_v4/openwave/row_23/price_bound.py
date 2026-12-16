"""Two bounds on a charged parity contrast, conditional on the contact model."""

import json
from pathlib import Path

from flint import acb, arb, ctx

SOURCE = Path(__file__).with_name("transfer_scale.json")
OUT = Path(__file__).with_suffix(".json")
# Fixed outward decimal endpoints, checked by strict interval comparisons.
LIMITS = {
    "real": (
        "0.00924968",
        "0.00926884",
        "0.00924584",
        "0.00927268",
        "0.00002300",
        "0.00249",
    ),
    "full": (
        "0.00924678",
        "0.00927174",
        "0.00924688",
        "0.00927165",
        "0.00002486",
        "0.00269",
    ),
}


def real_price(first, second):
    """Rates from +x and +z only. Use the short 0 < w < π/2 branch."""
    ax, az = [2 * p - 1 for p in first]
    bx, bz = [2 * p - 1 for p in second]
    rx = bx + ax * (bz - az) / (1 - az)
    hop = ((1 - az) / 2).sqrt()
    z = -rx / (2 * hop)
    s = (hop**2 + z**2).sqrt()
    return z * s.asin() / (4 * s)


def full_price(first, second):
    """Reconstruct the complex transverse component on the wider 0 < w < π branch."""
    x, y, z = [2 * p - 1 for p in first]
    u, v, w = [2 * p - 1 for p in second]
    i = acb(0, 1)
    transverse = (w - z * z + i * (x * v - y * u)) / (x - i * y)
    hop = ((1 - z) / 2).sqrt()
    angle = (transverse.imag / (2 * hop)).acos()
    return -transverse.real * angle / (8 * hop * angle.sin())


def bounds(data, mode):
    columns = (0, 2) if mode == "real" else (0, 1, 2)
    decode = real_price if mode == "real" else full_price

    def price(channel):
        rows = data[channel]["live_rates"][:2]
        return decode(*[[arb(str(row[j]), "0.00001") for j in columns] for row in rows])

    even, odd = price("even"), price("odd")
    lo, hi, left, right, delta, ratio = LIMITS[mode]
    assert arb(lo) < even < arb(hi)
    assert arb(left) < odd < arb(right)
    assert abs(odd - even) < arb(delta)
    assert abs(odd / even - 1) < arb(ratio)
    return {
        "even": [lo, hi],
        "odd": [left, right],
        "absolute_below": delta,
        "relative_below": ratio,
    }


def report():
    data = json.loads(SOURCE.read_text())
    with ctx.workprec(160):
        return {
            "manifest": data["manifest"],
            "contacts": data["edges"],
            "tolerance": "0.00001",
            "real": bounds(data, "real"),
            "full": bounds(data, "full"),
        }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
