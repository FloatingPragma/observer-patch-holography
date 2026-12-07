"""Independently count the two actual catalogues cited at each of seven launches."""

import argparse
from collections import deque
from fractions import Fraction
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
from struct import pack, unpack_from

import numpy as np

from ....row_26.guard_reconstruction import sphere_transfer as st
from ..measure import STOP, registered

HERE = Path(__file__).resolve().parent


def reader(archive, name, manifest):
    if name != "level13":
        return st.mounted_rows(archive, int(name.split("-r")[1]))
    arrays = []
    for field, dtype, width in (("neighbors.u32", "<u4", 3), ("rows.u8", "u1", 48)):
        rel = f"{name}/material/{field}"
        assert (archive / rel).stat().st_size == manifest["files"][rel]["bytes"]
        arrays.append(
            np.memmap(
                archive / rel, mode="r", dtype=dtype, shape=(manifest["owners"], width)
            )
        )

    @cache
    def row(owner):
        return tuple(map(int, arrays[0][owner])), arrays[1][owner]

    return row


def graph(row):
    @cache
    def neighbors(u):
        peers, record = row(u)
        allowed = []
        for slot, v in enumerate(peers):
            other, reverse = row(v)
            j = other.index(u)
            rank = unpack_from("<H", record, 8 + 2 * slot)[0]
            assert rank == unpack_from("<H", reverse, 8 + 2 * j)[0]
            enrolled = bool((int(record[7]) >> slot) & (int(reverse[7]) >> j) & 1)
            assert bool(rank) == enrolled
            if enrolled:
                hit, back = map(int, (record[4 + slot], reverse[4 + j]))
                assert (hit & 3) == ((back >> 2) & 3)
                allowed.append((slot, v))
        return allowed

    return neighbors


def first_reads(home, row, neighbors, depth):
    # Ordered breadth-first search gives the least ingress slot among shortest
    # routes; the parked data supply both the adjacency and every sharp value.
    facts = {home: (0, 3, int(row(home)[1][0]))}
    queue = deque([home])
    while queue:
        u = queue.popleft()
        d, slot, _ = facts[u]
        if d == depth:
            continue
        for j, v in neighbors(u):
            if v not in facts:
                facts[v] = (d + 1, j if d == 0 else slot, int(row(v)[1][0]))
                queue.append(v)
    return facts


def digest(facts):
    return sha256(
        b"".join(pack("<QIBB", k, *facts[k]) for k in sorted(facts))
    ).hexdigest()


def inspect(archive, name, old):
    raw = (archive / name / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == old["manifest_sha256"]
    manifest = json.loads(raw)
    receipt = json.loads(registered(archive, manifest, manifest["receipt"]))
    base = int(receipt["key_offset_base"])
    u, v = int(old["receiver"]) - base, int(old["beacon"]) - base
    row = reader(archive, name, manifest)
    neighbors = graph(row)
    assert (old["slot"], v) in neighbors(u) and u in [p for _, p in neighbors(v)]
    all_u = first_reads(u, row, neighbors, STOP)
    all_v = first_reads(v, row, neighbors, STOP)
    assert digest(all_u) == old["journal_prefix_canonical_sha256"]
    data = []
    for compared in old["seven_launches"]:
        step = compared["launch"]
        assert (
            compared["cited_beacon_snapshot"],
            compared["beacon_read"],
            compared["central_return"],
        ) == (step - 1, step + 1, step + 2)
        sender = {k for k, (n, _, _) in all_u.items() if n <= step}
        past = {k for k, (n, _, _) in all_v.items() if n <= step - 1}
        equal_version = {k for k, (n, _, _) in all_v.items() if n <= step}
        accepted = {k for k, (n, _, _) in all_v.items() if n <= step + 1}
        assert past <= sender <= accepted
        assert all(all_u[k][2] == all_v[k][2] for k in sender)
        assert [sum(all_u[k][1] == old["slot"] for k in sender), len(sender)] == [
            compared["confirmed_common_min"],
            compared["possible_common_max"],
        ]
        assert (
            compared["confirmed_common_min"]
            <= len(past)
            <= compared["possible_common_max"]
        )
        assert any(n == step and s == old["slot"] for n, s, _ in all_u.values())
        data.append(
            dict(
                launch=step,
                beacon_cited=step - 1,
                shared_with_past_beacon=len(past & sender),
                shared_with_equal_local_version_beacon=len(equal_version & sender),
                shared_with_beacon_at_acceptance=len(accepted & sender),
            )
        )
    ratio = Fraction(
        data[-1]["shared_with_past_beacon"], data[0]["shared_with_past_beacon"]
    )
    max_scale = old["maximum_scale_ratio_on_expanding_vacuum_clock_arm"]
    return dict(
        receiver=u,
        beacon=v,
        address_base=str(base),
        manifest_sha256=old["manifest_sha256"],
        original_central_catalogue_sha256=digest(all_u),
        reconstructed_beacon_catalogue_sha256=digest(all_v),
        bounded_depth=STOP,
        rows=data,
        exact_past_overlap_ratio=str(ratio),
        constant_shape_density_scale_ratio=float(ratio) ** (1 / 3),
        minimum_density_ratio_at_clock_bound=float(ratio) / max_scale**3,
    )


def run(archive):
    path = HERE / "readings.json"
    raw = path.read_bytes()
    old = json.loads(raw)
    return dict(
        source_sha256=sha256(raw).hexdigest(),
        release=old["release"],
        panels={
            name: inspect(archive, name, panel) for name, panel in old["panels"].items()
        },
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=st.DEFAULT)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    text = json.dumps(run(args.archive), indent=2) + "\n"
    path = HERE / "overlap.json"
    if args.write:
        path.write_text(text)
    elif path.read_text() != text:
        raise SystemExit("Different matched launch catalogues.")
    print("Verified seven exact overlaps on both native preparations.")
