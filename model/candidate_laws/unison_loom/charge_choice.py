"""Read the choice between holding and transferring on the eight Loom deliveries."""
from hashlib import sha256
import json

from ..unison import charge_modes as cm
from ..unison_dwell.read import receive
from .gap_clock import HASH
from .law import BOOKINGS, HERE


def booking(key):
    raw = (HERE/"manifest.json").read_bytes()
    if sha256(raw).hexdigest() != HASH:
        raise ValueError("different release")
    pin = json.loads(raw)[key]
    folder = HERE/"records"/key
    for name in ("home.json", "versions.npz", "pass.npz"):
        if sha256((folder/name).read_bytes()).hexdigest() != pin["files"][name]:
            raise ValueError("different booking")
    info, tape, signs, receipts = receive(folder)
    if receipts != pin["receipts"]:
        raise ValueError("different receiver")
    return info, tape, signs, receipts


def campaign():
    rows = {}
    for level, seed in BOOKINGS:
        key = f"L{level}-{seed}"
        info, tape, _, receipts = booking(key)
        rows[key] = dict(receivers=[r["receiver"] for r in receipts],
                         active=receipts[0]["active_sha256"], counts=cm.tally(info, tape))
    return dict(records=rows, pooled=cm.pool([v["counts"] for v in rows.values()]))


if __name__ == "__main__":
    print(json.dumps(campaign(), indent=2, allow_nan=False))
