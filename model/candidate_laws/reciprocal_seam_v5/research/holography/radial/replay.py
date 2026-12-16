"""Check the public v5 local inverse against four complete sharp releases."""

import argparse
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.cloud import archive

from .inverse import solve, trace
from .wave import angular_mesh, exposure, forward, observations, profile36, third_signs

PIN = "444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b"
HERE = Path(__file__).resolve().parent


def digest(x):
    return sha256(np.asarray(x, dtype="<i8").tobytes()).hexdigest()


def faces(graph, back, currents):
    """Curl on closed oriented faces. One unread side leaves the whole loop unread."""
    result = {}
    visited = set()
    for i in range(len(graph)):
        for s in range(3):
            if (i, s) in visited:
                continue
            x, p = i, s
            loop = []
            while (x, p) not in visited:
                visited.add((x, p))
                loop.append(int(currents[x, p]))
                x, p = graph[x, p], (back[x, p] + 1) % 3
            assert (x, p) == (i, s) and len(loop) in (5, 6)
            result[3 * i + s] = -128 if -128 in loop else sum(loop)
    return result


def shell_summary(graph, rank, data):
    exact = data * np.array([216, 1296, 7776])[:, None]
    openings = {}
    extra = {}
    for h in (2, 3):
        f = profile36(graph, data, h)
        reconstruction = forward(graph, f, h, 4)
        assert np.array_equal(reconstruction[:3], exact)
        extra[h] = reconstruction[3]
        openings[h] = f
    f = openings[2]
    a2, a3 = observations(graph, rank, data)
    witnesses = third_signs(graph, rank, data)
    b, c, d = data
    assert np.array_equal(f[2, a2], 144 * c[a2])
    assert np.array_equal(f[3, a3], 288 * d[a3])
    assert set(a3) <= set(witnesses)
    assert (f[3, witnesses] * np.sign(d[witnesses]) >= 288 * abs(d[witnesses])).all()
    # Same opening but one link deleted. The first two stops cannot see the change.
    short = forward(graph, f[:3])
    assert np.array_equal(short[:2], exact[:2])
    assert np.all(short[2, witnesses] * d[witnesses] <= 0)
    assert np.all((openings[3][3, witnesses] - f[3, witnesses]) != 0)
    # No presumption about the reading preceding the three local visits.
    full = (rank > 0).all(axis=1)
    a, b2, c2 = b[full], c[full], d[full]
    # Proposed discriminator for the two closed models. No fourth v5 visit.
    i = int(np.argmax(np.where(full, abs(extra[2] - extra[3]), 0)))
    assert full[i] and extra[2][i] != extra[3][i]
    return {
        "three_visits": int(full.sum()),
        "proposed_fourth_no_observation": {
            "owner": i,
            "denominator": 36 * 6**4,
            "numerators": [int(extra[h][i]) for h in (2, 3)],
        },
        "screen_reciprocity_defect": int(a @ (c2 + a) - b2 @ b2),
        "second_only_witnesses": len(a2),
        "third_quiet": list(map(int, a3)),
        "third_sign": list(map(int, witnesses)),
        "third_without_layer_wrong": int(np.count_nonzero(short[2] != exact[2])),
        "profile36_sha256": {str(h): digest(x) for h, x in openings.items()},
    }


def analysis(root, level, plan, campaign):
    name = "level" + str(level)
    pin = campaign["runs"][name]["sha256"]
    local = archive.read_verified(f"{name}/manifest.json", pin, archive.RECEIPTS)
    manifest = archive.read_verified(f"{name}/manifest.json", pin, root)
    assert local == manifest
    files = archive.check(name, manifest, plan)
    n = manifest["owners"]

    def read(key):
        key = name + "/" + key
        buf = (root / key).read_bytes()
        assert (
            len(buf) == files[key]["bytes"]
            and sha256(buf).hexdigest() == files[key]["sha256"]
        )
        return buf

    def material(filename, dt="u1"):
        return (
            np.frombuffer(read("material/" + filename), dtype=dt)
            .reshape(n, -1)
            .astype(np.int64)
        )

    positions, graph, back = angular_mesh(level)
    assert np.array_equal(graph, material("neighbors.u32", "<u4"))
    assert np.array_equal(back, material("reverse.u8"))
    rows = material("rows.u8")
    rank = rows[:, 8:14:2] + 256 * rows[:, 9:14:2]
    incoming = rows[:, 4:7] & 3
    model = trace(graph, back, rows[:, 0], rows[:, 1], incoming, rank)
    electric = material("electric.i8", "i1")

    def query(i):
        return electric[i, 6] - electric[i, 5]

    field, values, used, lengths = solve(model, query)
    data = exposure(field, rank)
    curl = faces(graph, back, field)
    wave = shell_summary(graph, rank, data)
    # Omit the comparison at every third-layer witness in turn. No direct
    # field slot, label, private bit, contact or footprint enters any solve.
    witnesses = wave["third_sign"]
    for i in witnesses:
        without, _, other, _ = solve(model, query, exclude=i)
        assert i not in other and np.array_equal(without, field)
    i = (wave["third_quiet"] or witnesses)[0]
    f = profile36(graph, data)
    wave["example"] = {
        "owner": i,
        "root_u_v": positions[i],
        "increments": list(map(int, np.diff(np.r_[0, data[:, i]]))),
        "third_opening_x36": int(f[3, i]),
        "third_alternative_x36": int(profile36(graph, data, 3)[3, i]),
    }

    # Only the checks below consult the individual observed currents.
    assert np.array_equal(field, electric[:, :3])
    assert np.array_equal(data[2], electric[:, 6] - electric[:, 5])
    assert np.array_equal(
        np.where(rank, field, 0), -np.where(rank, field[graph, back], 0)
    )
    clean = {k: v for k, v in curl.items() if v != -128}
    assert len(curl) == n // 2 + 2
    tape = np.frombuffer(read("catalogue/footprints.bin"), dtype="u1").reshape(-1, 40)
    ids = tape[:, 8:24].copy().view("<u8")
    fields = tape[:, 36:38].view("i1")
    for pair, observed in zip(ids, fields, strict=True):
        assert np.array_equal([curl[int(key)] for key in pair], observed)
    # Find a second compatible sharp assignment when ONE selected reading
    # is erased. For the control also withhold the redundant path root.
    for key in sorted(values):
        alternative = dict(values)
        alternative[key] = next(q for q in model.prior[key] if q != values[key])
        altered = model.currents(alternative)
        differences = np.flatnonzero(exposure(altered, rank)[2] != data[2])
        changed = set(used).intersection(differences)
        if len(changed) == 1:
            break
    assert (
        len(changed) == 1
        and len(differences) == 2
        and not np.array_equal(altered, field)
    )
    visible = (field != -128) & (field != 0)
    assert len(witnesses) and wave["screen_reciprocity_defect"] != 0
    return {
        "level": level,
        "manifest_sha256": pin,
        "homes": n,
        "visits": int(np.count_nonzero(rank)) // 2,
        "nonzero": int(visible.sum()) // 2,
        "exchanges": model.transferred,
        "strict": len(tape),
        "selected_deltas": len(used),
        "selected_sha256": digest(used),
        "unread_deltas": n - len(used),
        "unread_nonzero": int(np.count_nonzero(np.delete(data[2], used))),
        "transfer_sha256": digest(field),
        "path_counts": dict(sorted(Counter(lengths).items())),
        "max_inverse_row_sum": (max(lengths) + 1) // 2,
        "closed_faces": len(clean),
        "nonzero_curl": sum(v != 0 for v in clean.values()),
        "footprint_readable": int(np.count_nonzero(fields != -128)),
        "control": {
            "erased": int(next(iter(changed))),
            "different_deltas": list(map(int, differences)),
            "different_visits": int(np.count_nonzero(altered != field)) // 2,
        },
        "wave": wave,
    }


def results(root):
    plan = archive.read_verified("inputs.json", archive.INPUTS, archive.RECEIPTS)
    campaign = archive.read_verified("campaign.json", PIN, archive.RECEIPTS)
    return {
        "law": archive.LAW,
        "release": archive.RELEASE,
        "job": archive.JOB,
        "plan_sha256": archive.INPUTS,
        "campaign_sha256": PIN,
        "seed": 2026120113,
        "shot": 0,
        "levels": [analysis(root, k, plan, campaign) for k in range(1, 5)],
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "observations",
        type=Path,
        help="campaign observations with level1 through level4",
    )
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    result = results(args.observations)
    text = json.dumps(result, indent=2) + "\n"
    if args.check:
        if (HERE / "results.json").read_text() != text:
            raise SystemExit("Result changed")
        print("All four angular inverses and held observations matched.")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
