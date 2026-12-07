"""Compare the two source owners' accumulated sharp-load reports on the deposited runs."""

import argparse
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
from struct import iter_unpack

import numpy as np

from ......experiments.causal_order import versioned_repair
from ..balance import pinned, st
from .spectroscopy import PARK_SHA

HERE = Path(__file__).resolve().parent
DEPTH = 6


def local_catalogues(row):
    enrolled = st.services(row)

    @cache
    def home(u):
        peers, raw = row(u)
        first = min(enrolled(u), key=enrolled(u).get)
        slot = peers.index(first)
        back, other = row(first)
        reading = int(raw[4 + slot]) & 3
        assert reading == (int(other[4 + back.index(u)]) >> 2) & 3
        assert reading == int(raw[0])
        return reading

    @cache
    def at(u, version):
        if version == 0:
            return {u: (home(u), 0, 3)}
        catalog = at(u, version - 1).copy()
        for slot, v in enumerate(row(u)[0]):
            if v not in enrolled(u):
                continue
            for origin, (value, _, _) in at(v, version - 1).items():
                if origin in catalog:
                    assert catalog[origin][0] == value
                else:
                    catalog[origin] = value, version, slot
        return catalog

    return at


def intersect(a, b):
    origins = a.keys() & b.keys()
    assert all(a[u][0] == b[u][0] for u in origins)
    return sorted(origins)


def summarize(a, b, endpoints, row):
    previous = set()
    growth = []
    for version in range(DEPTH + 1):
        x, y = a(version), b(version)
        shared = set(intersect(x, y))
        additions = sorted(shared - previous)
        assert previous <= shared
        growth.append(
            dict(
                local_version_of_each=version,
                totals=[len(x), len(y)],
                common_total=len(shared),
                new_common=len(additions),
            )
        )
        if version <= 2:
            growth[-1]["new_origin_witnesses"] = [
                dict(
                    origin=u,
                    sharp_load=x[u][0],
                    first_local_versions=[x[u][1], y[u][1]],
                    supplier_offsets=[
                        None if cat[u][1] == 0 else row(owner)[0][cat[u][2]]
                        for owner, cat in zip(endpoints, (x, y))
                    ],
                )
                for u in additions
            ]
        previous = shared
    # Book one actual local version write while the other catalogue is retained.
    # A repeated delivery of an already accepted origin makes zero new insertions.
    a0, b0, a1, b1 = a(0), b(0), a(1), b(1)
    by_step = [len(intersect(x, y)) for x, y in ((a0, b0), (a1, b0), (a1, b1))]
    assert by_step == [0, 1, 2]
    u, v = endpoints
    assert a1[v] == (b0[v][0], 1, row(u)[0].index(v))
    assert b1[u] == (a0[u][0], 1, row(v)[0].index(u))
    assert b0.keys() <= a1.keys() and a0.keys() <= b1.keys()
    return dict(
        prefix=growth,
        single_owner_updates=dict(
            local_version_pairs=[[0, 0], [1, 0], [1, 1]],
            common_totals=by_step,
            original_homes=[a0[u][0], b0[v][0]],
            redelivery_new_origins=0,
            proper_radar=None,
            measured_exchange_gap=None,
        ),
    )


def controlled_writes(row, endpoints, catalogs):
    """Execute both dispatch orders with every input to either first write retained."""
    enrolled = st.services(row)
    owners = sorted(set(endpoints).union(*(enrolled(u) for u in endpoints)))
    index = {u: i for i, u in enumerate(owners)}
    blind_loads = [catalogs(u, 0)[u][0] for u in owners]
    ports = [
        [
            (slot, index[v])
            for slot, v in enumerate(row(u)[0])
            if v in index and v in enrolled(u)
        ]
        for u in owners
    ]
    result = []
    for order in ("ascending", "descending"):
        histories, _, _ = versioned_repair.run(
            ports, blind_loads, order, reference_digest=False
        )
        local = []
        for u in endpoints:
            hist = histories[index[u]]
            stages = []
            for k in (0, 1):
                actual = {
                    owners[i]: versioned_repair.read(hist[k], i)
                    for i in versioned_repair.indices(hist[k].known)
                }
                assert actual == {i: entry[0] for i, entry in catalogs(u, k).items()}
                stages.append(actual)
            local.append(stages)
        left, right = local
        counts = [
            len(left[a].items() & right[b].items()) for a, b in ((0, 0), (1, 0), (1, 1))
        ]
        assert counts == [0, 1, 2]
        result.append(counts)
    return dict(
        dispatch_orders=["ascending", "descending"],
        local_inputs=owners,
        equal_confirmed_prefix=True,
        common_totals_by_stage=result,
        physical_clock_in_this_replica=None,
        proper_range_in_this_replica=None,
    )


def original_small(archive, manifest, endpoints, row):
    sha = manifest["files"][manifest["journal"]]["sha256"]
    path = archive / manifest["journal"]
    assert sha256(path.read_bytes()).hexdigest() == sha
    with np.load(path) as data:
        first = data["first_receipts"]
        catalogs = []
        for u in endpoints:
            entries = {
                i: ((int(w) >> 2) & 3, int(w) >> 4, int(w) & 3)
                for i, w in enumerate(first[u])
                if int(w) != 65535
            }
            catalogs.append(entries)
        assert len(data["neighbors"]) == manifest["reporting_owners"]
    accessors = [
        lambda v, c=c: {o: entry for o, entry in c.items() if entry[1] <= v}
        for c in catalogs
    ]
    replay = local_catalogues(row)
    for u, a in zip(endpoints, accessors):
        for v in range(DEPTH + 1):
            assert a(v) == replay(u, v)
    finish = intersect(*catalogs)
    assert all(len(c) == len(finish) for c in catalogs)
    return dict(
        first_receipts_sha256=sha,
        scope=manifest["journal_scope"],
        event_pairs=summarize(*accessors, endpoints, row),
        controlled_fixed_contact_replay=controlled_writes(row, endpoints, replay),
        seal_versions=[max(e[1] for e in c.values()) + 1 for c in catalogs],
        common_at_closure=len(finish),
    )


def central_observation(archive, name, manifest, endpoints):
    index_name = f"api/{name}/versions.json"
    info = pinned(archive / index_name, manifest["files"][index_name]["sha256"])
    report = pinned(
        archive / manifest["receipt"], manifest["files"][manifest["receipt"]]["sha256"]
    )
    assert (
        info["original_archive_sha256"]
        == manifest["files"][manifest["journal"]]["sha256"]
    )
    assert info["observer"] == report["observer_native_address"]
    base = int(info["key_offset_base"])
    observer = int(info["observer"]) - base
    assert observer not in endpoints
    # The indexed records were stably sorted by receiving version by reader_index.py.
    # Read the deposited receiver's first 57 groups only, including both addresses.
    spans = info["offsets"]
    rel = f"api/{name}/version-entries.bin"
    path = archive / rel
    assert path.stat().st_size == manifest["files"][rel]["bytes"]
    with path.open("rb") as stream:
        raw = stream.read(9 * spans[57])
    assert len(raw) == 9 * spans[57]
    found = {}
    for v in range(57):
        for origin, kind in iter_unpack("<QB", raw[9 * spans[v] : 9 * spans[v + 1]]):
            if origin in endpoints:
                assert origin not in found
                slot, value = divmod(kind, 4)
                found[origin] = dict(
                    origin_offset=origin,
                    load=value,
                    first_receiver_version=v,
                    supplier_slot=slot,
                    supplier_offset=info["supplier_offsets_by_native_slot"][slot],
                    supplier_version=v - 1,
                )
    assert set(found) == set(endpoints)
    return dict(
        receiver_offset=observer,
        address_base=str(base),
        scope=manifest["journal_scope"],
        original_journal_sha256=info["original_archive_sha256"],
        index_sha256=manifest["files"][index_name]["sha256"],
        prefix_read_bytes=len(raw),
        prefix_sha256=sha256(raw).hexdigest(),
        first_receipts=[found[u] for u in endpoints],
    )


def run(archive):
    parked = pinned(HERE.parent / "park.json", PARK_SHA)
    out = {}
    for name, expected in parked["manifests"].items():
        manifest = pinned(archive / name / "manifest.json", expected)
        assert manifest["release"] == parked["release"]
        key = "level2" if name == "level2" else "level202-r3000"
        endpoints = parked["panels"][key]["controls"]["dimer"]
        if name == "level2":
            _, row = st.small_rows(archive, name)
            out[name] = dict(
                endpoints=endpoints,
                original_endpoint_journals=original_small(
                    archive, manifest, endpoints, row
                ),
            )
        else:
            row = st.mounted_rows(archive, int(name.split("-r")[1]))
            at = local_catalogues(row)
            local = summarize(
                lambda n: at(endpoints[0], n),
                lambda n: at(endpoints[1], n),
                endpoints,
                row,
            )
            central = central_observation(archive, name, manifest, endpoints)
            assert [e["load"] for e in central["first_receipts"]] == local[
                "single_owner_updates"
            ]["original_homes"]
            out[name] = dict(
                endpoints=endpoints,
                original_endpoint_journals=None,
                original_central_journal=central,
                reconstructed_endpoint_prefix=local,
                controlled_fixed_contact_replay=controlled_writes(row, endpoints, at),
            )
    first, last = out["level202-r3000"], out["level202-r7904"]
    assert (
        first["reconstructed_endpoint_prefix"] == last["reconstructed_endpoint_prefix"]
    )
    assert (
        first["original_central_journal"]["prefix_sha256"]
        == last["original_central_journal"]["prefix_sha256"]
    )
    return dict(release=parked["release"], manifests=parked["manifests"], panels=out)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=st.DEFAULT)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    encoded = json.dumps(run(args.archive), indent=2) + "\n"
    path = HERE / "journal_growth.json"
    if args.write:
        path.write_text(encoded)
    elif path.read_text() != encoded:
        raise SystemExit("Different shared journal comparison.")
    print(
        "Verified original Level 2 endpoint histories, both Level 202 receiver prefixes and both local reconstructions."
    )
