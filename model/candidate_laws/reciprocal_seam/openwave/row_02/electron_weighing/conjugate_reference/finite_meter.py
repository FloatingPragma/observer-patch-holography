"""Simulate finite chamber filters and decode work from separate local counters."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, floor, log, sqrt
from pathlib import Path

import numpy as np

from .measure import chamber


HERE = Path(__file__).resolve().parent
POWER = 384
SEED = 490378
ISSUED = 2**35


def sharp_words(length, transfer):
    """Prepare the alternating weak stocks and follow the two source book lists."""
    left = sum((j % 2) << j for j in range(length))
    right = (2**length-1) ^ left
    if transfer < 0:
        # Each chamber exchanges its two middle-end stocks before crossing.
        left ^= 3 << (length-2)
        right ^= 3 << (length-2)
    if transfer:
        left ^= 1 << (length-1)
        right ^= 1 << (length-1)
    return left, right


def instrument(length, sharp, native):
    if sharp != native["launch_mask"]:
        raise ValueError("Launch disagrees with native source and transfer bookings")
    words, table, h16 = chamber(length, sharp.bit_count())
    assert sha256(json.dumps(table, separators=(",", ":")).encode()).hexdigest() == native["table_sha256"]
    # h16 is the fixed sum of the odd and field pointer operators. A
    # proposed shift of the regional stock energy never reprograms these
    # controls. B is nonnegative and symmetric. The largest row sum of B^p bounds its operator norm.
    b = 128 * np.eye(len(words), dtype=np.int64) - h16
    assert (b >= 0).all() and np.array_equal(b, b.T)
    entries = [[(j, int(row[j])) for j in np.flatnonzero(row)] for row in b]

    def advance(vec):
        return [sum(weight * vec[j] for j, weight in row) for row in entries]

    vec = [int(x == sharp) for x in words]
    sums = [1] * len(words)
    for _ in range(POWER):
        vec = advance(vec)
        sums = advance(sums)
    norm2 = sum(v*v for v in vec)
    assert min(vec) > 0
    success = Fraction(norm2, max(sums)**2)
    assert 0 < success <= 1

    # Certify how far the *finite* prepared mean energy can exceed the
    # ground energy. This metadata never enters the meter or its decoder.
    hv = [128*v - bv for v, bv in zip(vec, advance(vec))]
    low = min(Fraction(x, 16*v) for x, v in zip(hv, vec))
    mean = Fraction(sum(x*v for x, v in zip(hv, vec)), 16*norm2)
    bias = ceil((mean-low)*10**9)
    index = {x:i for i, x in enumerate(words)}
    odd, field = [], []
    for j in range(length-1):
        diff2 = sum((vec[i]-vec[index[dest[j]]])**2 for i, (_, _, dest) in enumerate(table))
        odd.append(Fraction(diff2, 4*norm2))
        flux = defaultdict(int)
        for i, (_, doubled, _) in enumerate(table):
            flux[doubled[j]] += vec[i]**2
        field.append({f:Fraction(w, norm2) for f,w in sorted(flux.items())})
    return success, odd, field, bias


def acquire():
    native = json.loads((HERE / "native.json").read_text())
    rng = np.random.Generator(np.random.PCG64(SEED))
    selected = native["birth_branches"][native["selected_branch"]]
    birth_probability = (selected["amplitudeHalves"] / 2)**2
    result = []
    for length in (2, 8):
        for bank in native["banks"]:
            transfer = bank["transfer"]
            sharp = sharp_words(length, transfer)
            regions = [c if length == 8 else c["parked_outer_bonds"]["2"] for c in bank["chambers"]]
            arms = [instrument(length, word, row) for word,row in zip(sharp, regions)]
            passed = float(arms[0][0] * arms[1][0])

            def counts(probs):
                # Each setting has fresh births and independently filtered copies.
                born = int(rng.binomial(ISSUED, birth_probability))
                accepted = int(rng.binomial(born, passed))
                bins = list(probs)
                picks = rng.multinomial(accepted, [float(probs[x]) for x in bins])
                return [ISSUED-born, born-accepted, [[x,int(v)] for x,v in zip(bins,picks)]]

            records = []
            for side, (_, odd, fields, _) in enumerate(arms):
                for j, (p, flux) in enumerate(zip(odd, fields), start=1):
                    records.append([side, j, "odd", *counts({0:1-p, 1:p})])
                    records.append([side, j, "flux2", *counts(flux)])
            # Fresh copies. Both ends compare opposite registered pointers.
            middle = bank["bridge_thirds"] * 2
            records.append([2, 0, "flux2", *counts({middle:Fraction(1)})])
            result.append({"length":length, "transfer":transfer, "sharp":list(sharp),
                           "bias_upper_nano": [a[3] for a in arms], "settings":records})
    return {"seed":SEED, "filter_power":POWER, "issued_per_setting":ISSUED, "banks":result}


def decode(tape):
    """Only counters, booked settings and their calibrated finite ranges enter."""
    issued = tape["issued_per_setting"]
    if type(issued) is not int or issued < 1:
        raise ValueError("Invalid issued count")
    meters = {}
    bridge_readings = {}
    for bank in tape["banks"]:
        length, transfer = bank["length"], bank["transfer"]
        if (type(length) is not int or length not in (2,8)
                or type(transfer) is not int or transfer not in (0,-1,1)):
            raise ValueError("Unexpected source preparation")
        if (length,transfer) in meters:
            raise ValueError("Duplicate preparation bank")
        totals = {"inside":[0.,0.], "bridge":[0.,0.]}
        keys = set()
        for side, j, kind, rejected_birth, rejected_filter, bins in bank["settings"]:
            if type(side) is not int or type(j) is not int or kind not in ("odd","flux2"):
                raise ValueError("Unknown detector setting")
            key = side,j,kind
            if key in keys:
                raise ValueError("Duplicate terminal bank")
            keys.add(key)
            if not bins or any(len(bin_) != 2 for bin_ in bins):
                raise ValueError("Invalid pointer bins")
            readings = [x for x,_ in bins]
            if any(type(x) is not int for x in readings) or len(set(readings)) != len(readings):
                raise ValueError("Duplicate or unknown pointer bin")
            counts = [v for _,v in bins]
            if any(type(v) is not int or v < 0 for v in [rejected_birth,rejected_filter,*counts]):
                raise ValueError("Invalid terminal counts")
            n = sum(counts)
            if n == 0 or n + rejected_birth + rejected_filter != issued:
                raise ValueError("Incomplete terminal counts")
            is_bridge = side == 2
            if kind == "odd":
                if any(value not in (0,1) for value in readings):
                    raise ValueError("Unknown parity pointer")
                contribution = sum(x*v for x,v in bins)/n
                span = 1.
            else:
                # The charge associated with an offered launch is known from
                # the central transfer and is independent of every energy.
                if is_bridge:
                    possible = {-6,0,6}
                    maximum = 6
                    # Preserve the direction that disappears in the work score F²/36.
                    bridge_readings[length,transfer] = sorted(x//2 for x, count in bins if count > 0)
                else:
                    n_lower = length//2 + transfer * (1 if side == 1 else -1)
                    possible = {3*j - 6*k for k in range(max(0,n_lower-length+j), min(j,n_lower)+1)}
                    maximum = 3*j
                if any(x not in possible for x in readings):
                    raise ValueError("Unknown flux pointer")
                contribution = sum(x*x*v for x,v in bins)/(144*n)
                span = maximum**2/144
            slot = totals["bridge" if is_bridge else "inside"]
            slot[0] += contribution
            slot[1] += span**2/n
        wanted = {(side,j,kind) for side in (0,1) for j in range(1,length) for kind in ("odd","flux2")}
        if keys != wanted | {(2,0,"flux2")}:
            raise ValueError("Missing or unexpected local detector")
        meters[length,transfer] = totals
    if set(meters) != {(l,t) for l in (2,8) for t in (0,1,-1)}:
        raise ValueError("Missing or unexpected source preparation")
    rows = []
    for length in (2,8):
        for transfer in (1,-1):
            row = {"length": length, "transfer": transfer,
                   "balanced_bridge_thirds_seen": bridge_readings[length,0],
                   "transferred_bridge_thirds_seen": bridge_readings[length,transfer]}
            for name, pieces in [("interior",["inside"]), ("middle",["bridge"]), ("total",["inside","bridge"])]:
                mean = sum(meters[length,transfer][k][0] - meters[length,0][k][0] for k in pieces)
                variance_bound = sum(meters[length,arm][k][1] for arm in (0,transfer) for k in pieces)
                # Roundoff in conversion of each exact rational categorical
                # probability is below 1e-14 per local score on this menu.
                radius = sqrt(log(2*12/.01)*variance_bound/2) + 1e-10
                row[name] = [floor((mean-radius)*10**6)/10**6, ceil((mean+radius)*10**6)/10**6]
            rows.append(row)
    return rows


def serialized(tape):
    # Keep one local detector and its retained bins on each readable line.
    lines = ["{", *['  '+json.dumps(k)+': '+str(tape[k])+',' for k in ("seed","filter_power","issued_per_setting")],
             '  "banks": [']
    for i, bank in enumerate(tape["banks"]):
        lines.append("    {")
        lines.extend("      "+json.dumps(k)+": "+json.dumps(v)+"," for k,v in bank.items() if k != "settings")
        lines.append('      "settings": [')
        lines.extend("        "+json.dumps(s)+("," if j+1<len(bank["settings"]) else "")
                     for j,s in enumerate(bank["settings"]))
        lines.extend(["      ]", "    }"+("," if i+1<len(tape["banks"]) else "")])
    lines.extend(["  ]","}"])
    return "\n".join(lines)+"\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    for mode in ("write","verify","decode"):
        modes.add_argument("--"+mode, action="store_true")
    args = parser.parse_args()
    file = HERE/"finite-counts.json"
    if args.decode:
        tape = json.loads(file.read_text())
    else:
        tape = acquire()
        if args.write:
            file.write_bytes(serialized(tape).encode())
        elif tape != json.loads(file.read_text()):
            raise ValueError("Changed finite detector counters")
    print(json.dumps(decode(tape), indent=2))


if __name__ == "__main__":
    main()
