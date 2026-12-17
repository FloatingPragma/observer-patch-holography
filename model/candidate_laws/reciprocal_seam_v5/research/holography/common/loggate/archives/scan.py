"""Stream immutable bilateral v5 contact records into an exact sharp-history census."""

import argparse
import json
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.cloud import archive

HERE = Path(__file__).resolve().parent
PIN = "444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b"
LOAD = (0, 1, 1, 1, 1, 1, 2)
Q = (0, 1, 1, 1, 0, -3, -3)
BLOCK = 1 << 19


def tables():
    """Allowed bilateral readings, from the declared sharp instrument."""
    lookup = np.zeros(1 << 24, dtype=np.uint8)
    signatures = [None]
    for a, b in product(range(7), repeat=2):
        gap = abs(LOAD[a] - LOAD[b])
        if gap == 2:
            outcomes = [(4, 5), (5, 4)]
        elif gap == 1:
            outcomes = [(a, b), (b, a)]
        else:
            outcomes = [(a, b)]
        for x, y in outcomes:
            e = Q[x] - Q[a]
            assert e == Q[b] - Q[y] and LOAD[a] + LOAD[b] == LOAD[x] + LOAD[y]
            if gap == 2:
                kind = "strict_electric" if e else "strict_silent"
            elif gap == 1:
                kind = "tie_stay" if a == x else "tie_exchange"
            else:
                kind = "quiet"
            key = a + (b << 4) + (x << 8) + (y << 12) + ((e % 256) << 16)
            assert lookup[key] == 0
            lookup[key] = len(signatures)
            signatures.append((kind, a, b, x, y, e))
    lookup[0x80FFFF] = len(signatures)
    signatures.append(("abstain",))
    return lookup, signatures


def consume(raw, lookup):
    data = np.frombuffer(raw, dtype="<u4").reshape(-1, 6)
    keys = data[:, 4] >> 8
    code = lookup[keys]
    # The last code is the abstention sentinel. Positive depth is a receipt, not a clock.
    depths = data[:, 3] & 65535
    if np.any(code == 0) or np.any((depths == 0) != (code == lookup[0x80FFFF])):
        raise ValueError("illegal charge, placement, load or enrollment")
    return np.bincount(code.astype(np.int16) * 2 + (depths > 4), minlength=160)


def level(root, name, plan, campaign, lookup, signatures):
    pin = campaign["runs"][name]["sha256"]
    local = archive.read_verified(name + "/manifest.json", pin)
    actual = archive.read_verified(name + "/manifest.json", pin, root)
    assert local == actual
    files = archive.check(name, local, plan)
    summary = actual["summary"]
    records = []
    energy = 0
    # Count whole groups. No eligibility filter is applied until every group is checked.
    for kind in archive.GROUPS:
        total = summary["group_counts"][kind]
        if not total:
            continue
        f = name + "/catalogue/" + kind + ".bin"
        expected = files[f]
        assert expected["bytes"] == total * 24
        digest = sha256()
        hist = np.zeros(160, dtype=np.int64)
        with (root / f).open("rb") as src:
            while raw := src.read(BLOCK * 24):
                digest.update(raw)
                hist += consume(raw, lookup)
        assert digest.hexdigest() == expected["sha256"] and hist.sum() == total
        for index, (lo, hi) in enumerate(hist.reshape(-1, 2)):
            if lo + hi == 0:
                continue
            tag, *pair = signatures[index]
            assert tag == kind
            if tag != "abstain":
                energy += pair[-1] ** 2 * int(lo + hi)
                records.append([kind, *pair, int(lo), int(hi)])
        print(name, kind, total, flush=True)
    active = summary["offers"] - summary["abstained"]
    assert energy == summary["price_times_18"]
    assert active == sum(lo + hi for *_, lo, hi in records)
    return {
        "name": name,
        "manifest_sha256": pin,
        "owners": actual["reporting_owners"],
        "seed": actual["seed"],
        "shot": actual["shot"],
        "active": active,
        "abstain": summary["abstained"],
        "sum_squared_flux": energy,
        "receipts": records,
    }


def run(root):
    plan = archive.read_verified("inputs.json", archive.INPUTS)
    campaign = archive.read_verified("campaign.json", PIN)
    assert plan == archive.read_verified("inputs.json", archive.INPUTS, root)
    assert campaign == archive.read_verified("campaign.json", PIN, root)
    lookup, signatures = tables()
    return {
        "job": archive.JOB,
        "release": archive.RELEASE,
        "law": archive.LAW,
        "plan_sha256": archive.INPUTS,
        "campaign_sha256": PIN,
        "levels": [
            level(root, name, plan, campaign, lookup, signatures)
            for name in archive.ORDER
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.root)
    path = HERE / "scan.json"
    if args.write:
        path.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    else:
        assert json.loads(path.read_text()) == result
