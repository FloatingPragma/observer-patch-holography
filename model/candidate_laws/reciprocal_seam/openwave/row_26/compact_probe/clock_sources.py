"""Recover the enrolled Level 13 aperture and calibrate its three local clock transitions."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...receipts import matches
from ...row_30.cross_level import RUNS, level13_material_records
from model.executable_model.carrier import CELL_SEAMS
from tools.strict_json import loads

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "clock-aperture.json"
PINS = {
    "volume-apertures.json": "26fb800e624bde991b2fe811d335d525a721474262174025e6b43ccc4c6db482",
    "mouth-classes.json": "0792d6f0992fae5d757d794d8f63a6cf5dcd9186cbefa41f23a6a8f4e4a1ed4e",
    "compact-frequency-gaps.json": "9d275e3df987d89307b03630eceb0a5a3aab21e0df811fe6787269c49acc59ec",
    "compact-exchange-audit.json": "baea1e8e14209018c383a418ccd75e11d5eb570649bc29db4dfe54a194e92235",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def clock_phases(counts, shots, epsilon):
    """Read the wrapped clock hand and its angular uncertainty at each appointment."""
    counts = np.asarray(counts)
    require(counts.ndim == 2 and counts.shape[1] == 5 and len(counts) >= 2
            and counts.dtype.kind in "ui" and np.all(counts >= 0) and np.all(counts <= shots),
            "Invalid five-channel clock bank")
    p = counts.astype(float) / shots
    require(np.max(np.abs(p[:,4]-(p[:,0]+p[:,1])/2)) <= 2*epsilon
            and np.max(np.abs(p[:,4]-(p[:,2]+p[:,3])/2)) <= 2*epsilon
            and np.ptp(p[:,4]) <= 2*epsilon, "Dephased clock control differs")
    phasor = (p[:, 0]-p[:, 1]) + 1j*(p[:, 2]-p[:, 3])
    disk = 2*np.sqrt(2)*epsilon
    require(np.all(abs(phasor) > disk), "Clock visibility unresolved")
    return np.angle(phasor), np.arcsin(disk/abs(phasor))


def phase_rate(counts, shots, epsilon, dt, max_rate):
    """Bound a common clock frequency and arbitrary initial phase using every exposure."""
    wrapped, angle = clock_phases(counts, shots, epsilon)
    require(max_rate*dt + 2*max(angle) < np.pi, "Clock winding unresolved")
    phase = np.unwrap(wrapped)
    # At any allowed slope every exposure gives an interval for the intercept.
    # Their intersection exists exactly when every pair intersects.
    i, j = np.triu_indices(len(phase), k=1)
    elapsed = (j-i)*dt
    change, allowance = phase[j]-phase[i], angle[i]+angle[j]
    lo = max(-max_rate, np.max((change-allowance)/elapsed))
    hi = min(max_rate, np.min((change+allowance)/elapsed))
    require(lo <= hi, "No common clock frequency across exposures")
    return float(lo), float(hi)


def outward(interval):
    return [float(np.floor(interval[0]*1e8)/1e8), float(np.ceil(interval[1]*1e8)/1e8)]


def acquire(collider, shards):
    files = {}
    for name, digest in PINS.items():
        raw = (collider/"docs/LSS/data"/name).read_bytes().replace(b"\r\n", b"\n")
        require(sha256(raw).hexdigest() == digest, f"Changed collider input {name}")
        files[name] = loads(raw.decode("utf8"))
    ap = files["volume-apertures.json"]["boards"]["l13"]
    classes = files["mouth-classes.json"]["level13_registered_aperture"]
    gaps = files["compact-frequency-gaps.json"]
    require(classes["aperture_sha256"] == PINS["volume-apertures.json"]
            and gaps["source_sha256"] == PINS["mouth-classes.json"], "Different clock aperture")
    edges = files["compact-exchange-audit.json"]["edges"]
    require({tuple(sorted(e)) for e in edges} == {tuple(sorted(e)) for e in CELL_SEAMS},
            "Collider and OPH internal seams differ")
    identity = RUNS/"level13-material-identity.json"
    native, used = level13_material_records(shards, shards/"manifest.json", identity)
    owners = [s["offset"] for s in ap["stations"]]
    frames = {row["offset"]: row for row in classes["frame_rows"]}
    require(len(owners) == len(set(owners)) == 124 and set(frames) == set(owners), "Missing aperture owner")
    require(all(native(x)["ports"][:3].tolist() == frames[x]["mouths_by_slot"] for x in owners),
            "Clock frame differs from native station mouths")
    links = []
    for i, a, j, b in ap["edges"]:
        x, y = owners[i], owners[j]
        lx, ly = native(x), native(y)
        rx, ry = lx["material"], ly["material"]
        require(lx["peers"][a] == y and ly["peers"][b] == x and rx[47] and ry[47]
                and lx["ports"][a] == ly["ports"][3+b] and ly["ports"][b] == lx["ports"][3+a],
                "Unpaired aperture gateway")
        votes = [int((rx[7] >> a) & 1), int((ry[7] >> b) & 1)]
        if all(votes):
            rank = int(rx[8+2*a]) + 256*int(rx[9+2*a])
            wx, wy = int(rx[4+a]), int(ry[4+b])
            require(rank == int(ry[8+2*b]) + 256*int(ry[9+2*b]) and rank > 0
                    and wx >> 4 == wy >> 4 and wx & 3 == (wy >> 2) & 3
                    and (wx >> 2) & 3 == wy & 3, "Native appointment mismatch")
        links.append([x, a, y, b, *votes])
    require(len(links) == 171 and sum(a*b for *_, a, b in links) == 145
            and used == {k:v["sha256"] for k,v in classes["native_archive"]["shards"].items()},
            "Different native aperture coverage")
    expected = [(1+np.sqrt(5))/2, (np.sqrt(5)-1)/2, np.sqrt(5)]
    exceptional = {x for x in owners if frames[x]["class"] == "123"}
    require(len(exceptional) == 38, "Different internal clock population")
    shots = gaps["shots_per_setting"]
    eps = np.sqrt(np.log(2*gaps["calibrated_settings"]/.005)/(2*shots))
    calibrations = {}
    for row in gaps["runs"]:
        x, levels = row["station"], tuple(row["levels"])
        require(x in exceptional and row["ports_by_slot"] == frames[x]["mouths_by_slot"]
                and row["shots_per_setting"] == shots and row["interior_port"] == 4
                and row["gateway_clicks_per_setting"] == 0, "Different clock record")
        i = [(0,1),(1,2),(0,2)].index(levels)
        bounds = phase_rate(row["integer_interior_clicks"], shots, eps, .2, 5)
        require(bounds[0] <= expected[i] <= bounds[1], "Archived clock line rejected")
        bank = calibrations.setdefault(str(x), {})
        require(str(i) not in bank, "Repeated clock calibration")
        bank[str(i)] = outward(bounds)
    require(len(calibrations) == 38 and all(len(b) == 3 for b in calibrations.values()),
            "Missing archived clock transition")
    return {"inputs": PINS, "native_shards": used, "frames": {str(x):frames[x]["mouths_by_slot"] for x in owners},
            "links": links, "calibration_intervals": calibrations}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, required=True)
    parser.add_argument("--shards", type=Path, required=True)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = acquire(args.collider, args.shards)
    if args.verify:
        require(matches(RECEIPT, result), "Different native clock aperture")
        print("Verified 114 archived clock lines and 171 native gateway bookings")
    else:
        print(json.dumps(result, separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
