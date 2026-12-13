"""Predict every arrival at the next central version from the old final front."""

import argparse
import json
from pathlib import Path
import numpy as np

if __package__:
    from . import census_frontier as f
else:
    import census_frontier as f

TARGETS = f.HERE / "census_targets.json"
PIN = "ee0277cf622be7f4cf7861231baa413df5a49ecdf692b111fb4f336d54df25c2"


def shell(path, n, depth):
    result = []
    for k, v, c in f.blocks(path, n):
        mask = v == depth
        result.append(np.column_stack([k[mask], c[mask].astype(np.uint64)]))
    return np.vstack(result)


def signature(rows):
    x = np.asarray(rows, dtype="<u8")
    return dict(
        count=len(rows),
        ingress=np.bincount((x[:, 1] // 4).astype(int), minlength=3).tolist(),
        loads=np.bincount((x[:, 1] % 4).astype(int), minlength=3).tolist(),
        offset_code_u64_sha256=f.sha256(x.tobytes()).hexdigest(),
    )


def expected(root):
    f.require(f.digest(TARGETS) == PIN, "target list changed")
    r, archive = f.receipt(root, True)
    n = r["buffered_owners"]
    outer = shell(archive, r["origin_count"], f.DEPTH)
    keys = f.sample(root, n, "keys.u64", "<u8", 1, None).ravel()
    ids = keys.searchsorted(outer[:, 0])
    f.require(keys[ids] == outer[:, 0], "unknown frontier")
    graph = f.sample(root, n, "neighbors.u32", "<u4", 3, ids)
    f.require(graph < n, "frontier outside old buffer")
    local = np.unique(np.r_[ids, graph.ravel()])
    rows = f.sample(root, n, "rows.u8", "u1", 48, local)
    at = local.searchsorted(ids)
    f.require(rows[at, 0] == outer[:, 1] % 4, "frontier home mismatch")
    active = rows[at, 8:14].copy().view("<u2")
    f.require(active < 65535, "frontier outside archived graph")
    i, s = np.nonzero(active)
    peers = graph[i, s]
    known = f.locate(archive, r["origin_count"], keys[peers])
    slots = {}
    for j in np.flatnonzero(known[:, 0] < 0):
        k = int(keys[peers[j]])
        slots.setdefault(k, []).append(
            (
                int(outer[i[j], 0]),
                int(outer[i[j], 1] // 4),
                int(rows[local.searchsorted(peers[j]), 0]),
            )
        )
    targets = json.loads(TARGETS.read_text())["targets"]
    result = []
    for k in sorted(slots):
        entries = slots[k]
        f.require(len({a[2] for a in entries}) == 1, "home disagreement")
        result.append([k, 4 * min(a[1] for a in entries) + entries[0][2]])
    values = dict(result)
    predictions = []
    for row in targets:
        k = row[4]
        f.require(k in values and values[k] % 4 == row[5], "missing held target")
        f.require(
            (row[0], row[1] // 4, row[5]) in slots[k], "missing strict predecessor"
        )
        predictions.append([k, values[k] // 4, [[a, b] for a, b, _ in slots[k]]])
    stats = signature(result)
    return dict(
        schema="oph.frontier.ingress.v1",
        manifest_sha256=REF_PIN,
        prior_sha256=r["journal_file_sha256"],
        targets_sha256=PIN,
        expected_version=f.DEPTH + 1,
        entire_next_version=stats,
        multiple_predecessors=sum(len(v) > 1 for v in slots.values()),
        different_ingresses=sum(len({a[1] for a in v}) > 1 for v in slots.values()),
        held_slots=np.bincount([v[1] for v in predictions], minlength=3).tolist(),
        held_changes=sum(
            t[1] // 4 != s[1] for t, s in zip(targets, predictions, strict=True)
        ),
        held_columns=[
            "target_offset",
            "expected_slot",
            "predecessor_offset_slot_pairs",
        ],
        held=predictions,
    )


REF_PIN = f.REF["manifest_sha256"]


def check(record, observed):
    targets = json.loads(TARGETS.read_bytes())["targets"]
    f.require(record["targets_sha256"] == f.digest(TARGETS) == PIN, "targets digest")
    f.require(record["expected_version"] == f.DEPTH + 1, "target version")
    f.require(
        signature(observed) == record["entire_next_version"],
        "next arrival digest or counts",
    )
    received = {int(k): int(v) for k, v in observed}
    for row, (k, s, predecessors) in zip(targets, record["held"], strict=True):
        f.require(
            row[4] == k and [row[0], row[1] // 4] in predecessors,
            "lost strict predecessor",
        )
        f.require(s == min(j for _, j in predecessors), "wrong predecessor tie")
        f.require(received.get(k) == 4 * s + row[5], "target slot or load")
    return dict(
        verified=len(targets),
        version=f.DEPTH + 1,
        entire_next_version=signature(observed),
        held_slots=record["held_slots"],
        held_changes=record["held_changes"],
    )


def verify(root, path):
    record = json.loads(path.read_bytes())
    r, archive = f.receipt(root, False)
    nested = r["nested_control"]
    f.require(
        nested["previous_prefix_sha256"]
        == record["prior_sha256"]
        == f.REF["inputs_sha256"][archive.name]
        and nested["unchanged_through_version"] == f.DEPTH
        and nested["matched_origin_value_version_and_slot"] == f.REF["journal_origins"],
        "old prefix",
    )
    observed = shell(archive, r["origin_count"], f.DEPTH + 1)
    data = check(record, observed)
    return dict(
        schema="oph.frontier.slots-verified.v1",
        forecast_sha256=f.digest(path),
        journal_sha256=r["journal_file_sha256"],
        central_receipt_sha256=f.digest(root / "level202-central.json"),
        final_version=r["last_exact_version"],
        **data,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("prepare", "verify"))
    parser.add_argument("run", type=Path)
    parser.add_argument(
        "--predictions", type=Path, default=f.HERE / "census_slots.json"
    )
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.command == "prepare":
        result = expected(args.run)
        if args.output:
            f.save(args.output, result)
        else:
            f.require(
                result == json.loads(args.predictions.read_bytes()),
                "old forecast changed",
            )
    else:
        result = verify(args.run, args.predictions)
        if args.output:
            args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "held"}, indent=2))
