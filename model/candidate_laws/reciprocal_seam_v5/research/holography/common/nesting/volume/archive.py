"""Check transport of the three-outcome calibration on the archived sharp cohorts."""

import json
from hashlib import sha256
from math import log, pi

from ...loggate.archives import balance
from .read import HERE


def reading(table):
    a, b, c = table
    n = sum(table)
    return {
        "stay_move_ready": table,
        "n": n,
        "ready_fraction": c / n if n else None,
        "empirical_stay_to_ready": log(a / c) if a * c else None,
        "fair_input_slope": log((a + b) / (2 * c)) if (a + b) * c else None,
        "exchange_conversion": 4 / pi * log((a + b) / (2 * c)) if (a + b) * c else None,
    }


def analyze():
    census = balance.HERE / "scan.json"
    data = json.loads(census.read_text())
    api = balance.archive
    campaign = api.read_verified("campaign.json", balance.PIN)
    assert data["campaign_sha256"] == balance.PIN and data["job"] == api.JOB
    out = {}
    for level in data["levels"]:
        name = level["name"]
        pin = campaign["runs"][name]["sha256"]
        meta = api.read_verified(name + "/manifest.json", pin)
        assert pin == level["manifest_sha256"]
        assert (
            meta["summary"]["offers"] - meta["summary"]["abstained"] == level["active"]
        )
        out[name] = {"manifest": pin}
        for reverse in (False, True):
            bins = [[0, 0, 0], [0, 0, 0]]
            for _, a, b, u, v, flux, lo, hi in level["receipts"]:
                if reverse:
                    a, b, u, v, flux = b, a, v, u, -flux
                if a != 4 or b not in (5, 6):
                    continue
                if b == 5:
                    assert (u, v, flux) == (4, 5, 0)
                    ix = 2
                elif flux:
                    assert (u, v, flux) == (6, 4, -3)
                    ix = 1
                else:
                    assert (u, v) == (4, 6)
                    ix = 0
                bins[0][ix] += lo
                bins[1][ix] += hi
            out[name]["reverse" if reverse else "forward"] = {
                "all": reading([a + b for a, b in zip(*bins, strict=True)]),
                "depth_1_4": reading(bins[0]),
                "depth_above_4": reading(bins[1]),
            }
    assert list(out) == list(api.ORDER)
    return {
        "campaign": balance.PIN,
        "census": sha256(census.read_bytes()).hexdigest(),
        "guarded_reference": reading([1536, 1536, 1024]),
        "levels": out,
    }


if __name__ == "__main__":
    data = analyze()
    (HERE / "archive.json").write_text(json.dumps(data, indent=2) + "\n")
    for orientation in ("forward", "reverse"):
        print(data["levels"][balance.archive.SLICE][orientation]["all"])
