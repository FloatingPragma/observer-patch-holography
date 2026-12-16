"""Accumulate actual raw and corrected signs on released original reference grants."""

import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.cloud import archive

PIN = "444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b"
HERE = Path(__file__).resolve().parent
CHARTS = (30, 31)
IMAG = [13, 7, 5]
REAL = [0, 1, 4, 6, 12]


def eligible(rows):
    """Only certified grants on continuously held original stocks."""
    return (rows[:, 2] == 1) & (rows[:, 22] == 1) & (rows[:, 47] == 1)


def collect(root, level):
    name = f"level{level}"
    manifest = archive.read_verified("campaign.json", PIN)["runs"][name]["sha256"]
    plan = archive.read_verified("inputs.json", archive.INPUTS)
    run = archive.read_verified(name + "/manifest.json", manifest, root)
    assert run == archive.read_verified(name + "/manifest.json", manifest)
    files = archive.check(name, run, plan)
    n = run["owners"]
    assert run["seed"] == 2026120113 and run["shot"] == 0

    def read(fname):
        full = name + "/material/" + fname
        f = root / full
        entry = files[full]
        buf = f.read_bytes()
        assert len(buf) == entry["bytes"] and sha256(buf).hexdigest() == entry["sha256"]
        return np.frombuffer(
            buf, dtype="<u4" if fname.endswith("u32") else "u1"
        ).reshape(n, -1)

    # A four-sibling reservation never crosses a block boundary.
    rows = read("rows.u8")
    back = read("reverse.u8")
    visits = read("visits.u8")
    graph = read("neighbors.u32")
    ports = read("ports.u8")
    routes = np.zeros((2, 12, 12), dtype=np.int64)
    hands = np.zeros((256, 2, 3), dtype=np.int64)
    block = 2**18
    tallies = np.zeros((2, 157, 24, 3), dtype=np.int64)
    pilot = np.zeros((24, 3, 2), dtype=np.int64)
    count = grants = 0
    examples = []
    for start in range(0, n, block):
        data = rows[start : start + block]
        admissions = np.flatnonzero(data[:, 22] == 1)
        assert len(set(admissions // 4)) == len(admissions)
        grants += len(admissions)
        ids = np.flatnonzero(eligible(data))
        count += len(ids)
        take = data[ids]
        assert (visits[start + ids, 11] == 1).all() and (take[:, 0:2] == 1).all()
        slot = take[:, 23]
        assert (slot < 3).all()
        peer = (ids // 4) * 4 + np.where(ids % 4 == 3, 0, 3)
        t = back[start + ids, slot]
        assert np.array_equal(graph[start + ids, slot], start + peer)
        assert np.array_equal(graph[start + peer, t], start + ids)
        assert np.array_equal(ports[start + ids, slot], take[:, 25])
        assert np.array_equal(ports[start + peer, t], take[:, 26])
        assert np.array_equal(take[:, 25:27], take[:, 27:29])
        token = data[peer, 37 + t]
        assert ((take[:, 24] & 1) == (ids > peer)).all()
        assert np.array_equal(token, 8 + 2 * take[:, 31] + take[:, 32])
        for c in CHARTS:
            keep = take[:, 24] == c
            selected = take[keep]
            np.add.at(routes[c - 30], (selected[:, 25], selected[:, 26]), 1)
            trial, blade = selected[:, 29:31].astype(int).T
            for arm in range(2):
                record = selected[:, 40 + 2 * arm].astype(int) + 256 * selected[
                    :, 41 + 2 * arm
                ].astype(int)
                extra = np.where(
                    trial == 0, 0, np.where(trial > 24, 2, np.where(trial % 2, 1, 11))
                )
                assert np.array_equal(record, 96 + 84 * arm + extra)
                np.add.at(hands, (record, arm, 0), 1)
                for lane in range(2):
                    np.add.at(
                        hands,
                        (record, arm, lane + 1),
                        (selected[:, 33] >> (2 * arm + lane)) & 1,
                    )
            np.add.at(tallies[c - 30], (trial, blade, 0), 1)
            for arm in range(2):
                np.add.at(
                    tallies[c - 30], (trial, blade, arm + 1), selected[:, 31 + arm]
                )
            # One fifth of sibling families supplies the optional pilot basis.
            if c == 30:
                fit = (
                    (((ids[keep] + start) // 4) % 5 == 0) & (trial >= 1) & (trial <= 24)
                )
                for b in IMAG:
                    mask = fit & (blade == b)
                    np.add.at(pilot, (trial[mask] - 1, IMAG.index(b), 0), 1)
                    np.add.at(
                        pilot, (trial[mask] - 1, IMAG.index(b), 1), selected[mask, 32]
                    )
            if level == 1 or not any(e["chart"] == c for e in examples):
                sample = np.flatnonzero(keep)
                if level != 1:
                    sample = sample[
                        (trial >= 1) & (trial <= 24) & np.isin(blade, IMAG)
                    ][:1]
                for q in sample:
                    examples.append(
                        {
                            "source": int(ids[q] + start),
                            "source_slot": int(slot[q]),
                            "receiver": int(peer[q] + start),
                            "receiver_slot": int(t[q]),
                            "chart": c,
                            "mouths": list(map(int, take[q, 25:27])),
                            "trial": int(take[q, 29]),
                            "blade": int(take[q, 30]),
                            "bits": list(map(int, take[q, 31:33])),
                            "copy": int(token[q]),
                        }
                    )
    result = {
        "manifest_sha256": manifest,
        "grants": grants,
        "eligible": count,
        "routes": [
            [int(c + 30), int(a), int(b), int(routes[c, a, b])]
            for c, a, b in np.argwhere(routes > 0)
        ],
        "chart_counts": tallies[:, :, :, 0].sum(axis=(1, 2)).tolist(),
        "examples": examples,
    }
    if level == 10:
        clock = [
            {"exposures": int(k), "arm": int(a), "counts": hands[k, a].tolist()}
            for k, a in np.argwhere(hands[:, :, 0] > 0)
        ]
        result.update(counts=tallies.tolist(), pilot=pilot.tolist(), clock=clock)
    return result


def receipt(root):
    return {
        "campaign_sha256": PIN,
        "job": archive.JOB,
        "release": archive.RELEASE,
        "seed": 2026120113,
        "shot": 0,
        "level1": collect(root, 1),
        "level10": collect(root, 10),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("observations", type=Path)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    text = json.dumps(receipt(args.observations), separators=(",", ":")) + "\n"
    if args.check:
        if (HERE / "counts.json").read_text() != text:
            raise SystemExit("Archive counts changed")
        print("Matched original holder, counterpart and all booked counts.")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
