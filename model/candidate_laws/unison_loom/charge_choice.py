"""Read the choice between holding and transferring on the eight Loom deliveries."""
from hashlib import sha256
import json

from ..unison import charge_modes as cm
from ..unison_dwell.read import receive
from .gap_clock import HASH
from .law import HERE


def campaign():
    raw = (HERE/"manifest.json").read_bytes()
    if sha256(raw).hexdigest() != HASH:
        raise ValueError("different release")
    rows = {}
    for key, pin in json.loads(raw).items():
        folder = HERE/"records"/key
        for name in ("home.json", "versions.npz", "pass.npz"):
            if sha256((folder/name).read_bytes()).hexdigest() != pin["files"][name]:
                raise ValueError("different booking")
        info, tape, _, receipts = receive(folder)
        if receipts != pin["receipts"]:
            raise ValueError("different receiver")
        rows[key] = dict(receivers=[r["receiver"] for r in receipts],
                         active=receipts[0]["active_sha256"], counts=cm.tally(info, tape))
    return dict(records=rows, pooled=cm.pool([v["counts"] for v in rows.values()]))


if __name__ == "__main__":
    print(json.dumps(campaign(), indent=2, allow_nan=False))
