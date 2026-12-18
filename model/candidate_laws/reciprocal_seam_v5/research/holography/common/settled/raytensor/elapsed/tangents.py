"""Predict the difference of two clock assignments using the original pilot journal."""

from hashlib import sha256
import json
from pathlib import Path

from flint import arb

from . import reader

HERE = Path(__file__).parent
PILOTS = HERE.parent / "matter/equal.json"
PIN = "3e62533403fc0d9843b689e635e8bdf687ebff718eb36d11bddda8184a40d613"


def pilot_counts():
    data = PILOTS.read_bytes()
    assert sha256(data).hexdigest() == PIN
    table = json.loads(data)
    assert table["gain"] == "7/128" and table["drive_magnitude"] == "1/36"
    n = table["n"]
    for row in table["banks"]["sharp"]["frames"]:
        # Normal in the incidence plane of the displaced event.
        normal = tuple(row["normal"])
        if normal[2] == "0":
            joint = [bins for arm in row["joint"] for bins in arm]
            assert sum(map(sum, joint)) == n
            delta = sum(a-b+c-d for a, b, _, c, d, _, _ in joint)
            yield normal, arb(delta)/n + arb(0, (arb(64)/n).sqrt())


def forecast(positive, negative, pilots):
    """Squared normalization difference on each normal at the common event."""
    if not (positive > 0 and negative > 0):
        raise ValueError("Both clock rates are needed.")
    # The common price of a masked slot cancels on reversing the drive.
    u = (positive-negative)/(positive+negative)
    q = (1+u)/2
    zs = 2*arb(3).sqrt()/(3*arb.pi())
    if not zs > 2*abs(u):
        raise ValueError("Unresolved branch of the confirmation law.")
    v = u/(zs+(zs**2-4*u**2).sqrt())
    slope = zs*(1-4*v**2)/(1+4*v**2)**2
    return {normal: -6*v*delta*slope**2/(7*q*(1-q)) for normal, delta in pilots}


if __name__ == "__main__":
    record = json.loads((HERE / "returns.json").read_bytes())
    rates = reader.rates(record)
    result = forecast(rates["serial/common+"], rates["serial/common-"], pilot_counts())
    for name, difference in result.items():
        print(*name, "gap in parts per trillion", (difference*10**12).str(6, more=True))
