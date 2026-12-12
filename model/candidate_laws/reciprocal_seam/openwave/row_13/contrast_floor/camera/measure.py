"""Two strict writes and six retained thirds in the archived Level 202 camera."""

import argparse
import gzip
import json
import sqlite3
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from struct import Struct

from .....electric import CHARGE_THIRDS, SHARP_STOCKS, repair_terms
from ....row_12.archived_gate_comparison import EXPECTED_MANIFEST, RELEASE, RUN
from ...archived_sources import CAMERA, load_camera
from ...tagged_composites import singlet

HERE = Path(__file__).resolve().parent
TARGET = HERE / "readings.json"
LAW = HERE.parents[3]
CATALOGUE = "288263d7ac90aeccaa828def34a8ed7deef9c4886a909f983947e0ce71854f86"


def connected(sites, graph):
    rest = set(sites)
    queue = [rest.pop()]
    while queue:
        fresh = graph[queue.pop()] & rest
        queue.extend(fresh)
        rest -= fresh
    return not rest


def edges(sites, graph):
    return [[a, b] for a, b in combinations(sorted(sites), 2) if b in graph[a]]


def born(owners, links):
    terms = []
    for a, b in links:
        assert owners[a].material[0] + owners[b].material[0] == 2
        arm = repair_terms(*(SHARP_STOCKS[owners[p].material[0]] for p in [a, b]))
        assert len({(r.left, r.right, r.flux, r.collar) for r in arm}) == len(arm) == 4
        assert all(F(abs(r.amplitude) ** 2) == F(1, 4) for r in arm)
        terms.append(arm)
    return terms


def assay(owners, groups, graph, probe):
    sites = {v for t in groups for v in t}
    weak = [t[0] for t in groups]
    # One partner stays in the nine. The other complete link crosses the cut.
    links = sorted(
        {tuple(sorted((p, owners[p].peers[owners[p].material[3]]))) for p in weak}
    )
    assert len(links) == 2 and len(sites) == 9 and probe not in sites
    assert all(len(edges(t, graph)) == 2 for t in groups)
    assert connected(sites, graph) and connected(sites | {probe}, graph)
    words = Counter()
    for result in product(*born(owners, links)):
        raw = {}
        weight = F(1)
        for (a, b), term in zip(links, result, strict=True):
            raw[a], raw[b] = CHARGE_THIRDS[term.left], CHARGE_THIRDS[term.right]
            weight *= F(abs(term.amplitude) ** 2)
            assert raw[a] + raw[b] == -3
        triples = tuple(2 + raw[p] for p in weak)
        assert sum(triples) + raw[probe] == 0
        words[triples, raw[probe]] += weight
    assert sum(words.values()) == 1 and len(words) == 4
    assert all(x == F(1, 4) for x in words.values())
    assert all(
        sum(x for (t, _), x in words.items() if sum(t) == q) == F(1, 2) for q in (0, 3)
    )
    observed = tuple(sum(owners[v].settled for v in t) for t in groups)
    z = owners[probe].settled
    assert (observed, z) in words
    labels = [owners[v].colour for t in groups for v in t[1:]]
    assert set(labels) == {1, 3}
    assert tuple(labels) not in singlet(((0, 1), (2, 3), (4, 5)))
    # Each probe sector has only two possible weak words, related by one swap.
    # For the other contacts one of the required incoming histories is absent.
    for q in (0, -3):
        a, b = [t for t, r in words if r == q]
        assert sum(x != y for x, y in zip(a, b, strict=True)) == 2 and sorted(
            a
        ) == sorted(b)
    # Separate control on the booked forward copy. Sum changes at the fixed owners.
    currents = {}
    for v in sorted(sites | {probe}):
        o = owners[v]
        if o.booked >= 0:
            other = o.peers[o.booked]
            assert other in owners and o.current == owners[other].settled - o.settled
            currents[v] = (other, o.current)
    after = tuple(
        sum(owners[v].settled + currents.get(v, (None, 0))[1] for v in t)
        for t in groups
    )
    assert after == (2, 2, 2) and z + currents[probe][1] == -3
    assert all(set(owners[v].peers).isdisjoint({None}) for v in sites)
    return {
        "groups_weak_first": groups,
        "internal_edges": [edges(t, graph) for t in groups],
        "core_edges": edges(sites, graph),
        "strict_links": links,
        "probe": probe,
        "probe_ring": owners[probe].ring,
        "probe_camera_neighbors": owners[probe].peers,
        "archived_triples_thirds": observed,
        "archived_Q9_thirds": sum(observed),
        "archived_probe_thirds": z,
        "seeded_colours_in_list_order": labels,
        "overlap_squared_with_three_pair_determinant": 0,
        "fresh_score_upper_per_probe_before_other_operations": 1,
        "forward_bookings_peer_and_change_thirds": currents,
        "forward_copy_fixed_triples_thirds": after,
        "forward_copy_probe_thirds": z + currents[probe][1],
        "fresh_given_six_retained_thirds": [
            {
                "triples_thirds": t,
                "Q9_thirds": sum(t),
                "probe_thirds": q,
                "probability": str(x),
            }
            for (t, q), x in sorted(words.items())
        ],
    }


def scan(owners):
    graph = {
        a: {
            b
            for b, s in zip(o.peers, o.services, strict=True)
            if b is not None and s >> 4 != 3
        }
        for a, o in owners.items()
    }
    assert all(a in graph[b] for a in graph for b in graph[a])
    colour = {a for a, o in owners.items() if o.colour is not None}
    partners = {}
    for a, o in owners.items():
        slots = [i for i, v in enumerate(o.services) if v >> 4 == 1]
        if o.material[2] != 2:
            assert not slots
            continue
        assert slots == [o.material[3]]
        partners[a] = o.peers[slots[0]]
    assert all(
        partners[b] == a and b in graph[a] for a, b in partners.items() if b is not None
    )
    pairs = sorted((a, b) for a, b in partners.items() if b is not None and a < b)
    for (a, b), terms in zip(pairs, born(owners, pairs), strict=True):
        assert any(
            (CHARGE_THIRDS[t.left], CHARGE_THIRDS[t.right])
            == (owners[a].settled, owners[b].settled)
            for t in terms
        )
    # A three-site connected set has a vertex incident to both other sites.
    paths = set()
    for center, neighbors in graph.items():
        for x, y in combinations(neighbors, 2):
            t = {x, y, center}
            if len(t & colour) == 2 and len(t & partners.keys()) == 1:
                paths.add((*sorted(t - colour), *sorted(t & colour)))
    # Independent construction from each strict endpoint, extending by two retained singles.
    assert paths == {
        (w, *sorted([a, b]))
        for w in partners
        for a in graph[w] & colour
        for b in ((graph[w] | graph[a]) & colour) - {a}
    }
    counts = Counter()
    selected = []
    for groups in combinations(sorted(paths), 3):
        sites = set(sum(groups, ()))
        weak = {t[0] for t in groups}
        other = {partners[v] for v in weak} - weak
        if len(sites) != 9:
            counts["overlap"] += 1
        elif None in other:
            counts["unseen_partner"] += 1
        elif len(other) != 1:
            counts["other_than_two_dyads"] += 1
        elif not connected(sites, graph):
            counts["disconnected_nine"] += 1
        else:
            counts["eligible"] += 1
            selected.append(assay(owners, groups, graph, other.pop()))
    assert len(selected) == 2 and len(paths) == 48 and sum(counts.values()) == 17296
    assert all(
        r["probe_ring"] == 24 and r["probe_camera_neighbors"].count(None) == 2
        for r in selected
    )
    support = [set(sum(r["groups_weak_first"], ())) for r in selected]
    assert len(support[0] & support[1]) == 8
    return {
        "run": RUN,
        "release": RELEASE,
        "manifest_sha256": EXPECTED_MANIFEST,
        "uncompressed_camera_sha256": CAMERA,
        "owners": len(owners),
        "retained_thirds": len(colour),
        "strict_endpoints": len(partners),
        "full_strict_pairs": len(pairs),
        "candidate_paths": len(paths),
        "path_triples_by_first_failed_check": dict(sorted(counts.items())),
        "witnesses": selected,
    }, pairs


def native(archive, owners, pairs, witnesses):
    """Read bounded windows and one catalogue shard. Leave all mounted inputs unchanged."""
    run = archive / RUN
    manifest = (run / "manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == EXPECTED_MANIFEST
    first, last = min(owners), max(owners)
    windows = {}

    def read(name, fmt):
        unpack = Struct(fmt)
        path = run / "material" / name
        assert (
            path.stat().st_size
            == json.loads(manifest)["files"][RUN + "/material/" + name]["bytes"]
        )
        with path.open("rb") as file:
            file.seek(first * unpack.size)
            data = file.read((last - first + 1) * unpack.size)
        assert len(data) == (last - first + 1) * unpack.size
        windows[name] = sha256(data).hexdigest()
        return lambda i: unpack.unpack_from(data, (i - first) * unpack.size)

    raw = read("rows.u8", "48B")
    elec = read("electric.i8", "8b")
    key = read("keys.u64", "<Q")
    core = read("core-mask.u8", "B")
    peer = read("neighbors.u32", "<3I")
    back = read("reverse.u8", "3B")
    for i, o in owners.items():
        assert key(i) == (o.key,) and core(i) == (1,)
        assert raw(i)[:4] == o.material and raw(i)[4:7] == o.services
        assert tuple(p if p in owners else None for p in peer(i)) == o.peers
        e = elec(i)
        assert e[5:] == (o.incoming, o.settled, o.booked)
        if o.booked >= 0:
            assert e[3] - e[o.booked] == o.current and e[4] == e[o.booked]

    def rank(i, slot):
        return raw(i)[8 + 2 * slot] + 256 * raw(i)[9 + 2 * slot]

    for a, b in pairs:
        i, j = raw(a)[3], raw(b)[3]
        assert back(a)[i] == j and back(b)[j] == i and rank(a, i) == rank(b, j)
        assert elec(a)[i] == -elec(b)[j] == owners[a].settled - owners[a].incoming
    (probe,) = {r["probe"] for r in witnesses}
    outside = {}
    for k, j in enumerate(peer(probe)):
        if j in owners:
            continue
        assert first <= j <= last and core(j) == (1,)
        u = back(probe)[k]
        assert peer(j)[u] == probe and back(j)[u] == k
        outside[j] = elec(j)[6]
    assert len(outside) == 2
    links = sorted({p for r in witnesses for p in r["strict_links"]})
    assert len(links) == 2
    blob = archive / "audits" / (RUN + "-defect-catalogue") / "catalogue"
    cat = (blob / "catalogue.json").read_bytes()
    assert sha256(cat).hexdigest() == CATALOGUE
    assert (
        json.loads((LAW / "runs" / RUN / "catalogue-census.json").read_bytes())[
            "catalogue_sha256"
        ]
        == CATALOGUE
    )
    ids = [7904 * 10**10 + 3 * key(a)[0] + raw(a)[3] for a, b in links]
    (part,) = [
        p
        for p in json.loads(cat)["parts"]
        if all(p["first"] <= n <= p["last"] for n in ids)
    ]
    zipped = (blob / part["file"]).read_bytes()
    assert sha256(zipped).hexdigest() == part["compressed_sha256"]
    data = gzip.decompress(zipped)
    assert sha256(data).hexdigest() == part["sha256"]
    db = sqlite3.connect(":memory:")
    try:
        db.deserialize(data)
        db.row_factory = sqlite3.Row
        stations = []
        for (a, b), target in zip(links, ids, strict=True):
            (r,) = db.execute(
                """SELECT component_id,shape,edges,first_row,second_row,
                    first_slot,second_slot,first_offset,second_offset,formation_rank,
                    first_primary_flux_thirds,second_primary_flux_thirds,
                    first_settled_charge_thirds,second_settled_charge_thirds
                    FROM seams JOIN footprints USING(component_id) WHERE first_row=? AND second_row=?""",
                (a, b),
            )
            assert (
                r["component_id"] == target
                and r["shape"] == "single_seam_dipole"
                and r["edges"] == 1
            )
            for prefix, i in zip(("first", "second"), (a, b), strict=True):
                slot = raw(i)[3]
                assert (
                    r[prefix + "_offset"] == key(i)[0] and r[prefix + "_slot"] == slot
                )
                assert r["formation_rank"] == rank(i, slot)
                assert r[prefix + "_primary_flux_thirds"] == elec(i)[slot]
                assert r[prefix + "_settled_charge_thirds"] == elec(i)[6]
            stations.append(dict(r))
    finally:
        db.close()
    return {
        "first_and_last_storage_row": [first, last],
        "native_window_sha256": windows,
        "probe_native_neighbors": peer(probe),
        "probe_neighbors_beyond_camera_settled_thirds": outside,
        "catalogue_sha256": CATALOGUE,
        "shard": part["file"],
        "expanded_shard_sha256": part["sha256"],
        "catalogue_seams": stations,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--archive", type=Path, help="Observations directory, including audits"
    )
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    owners = load_camera()
    out, pairs = scan(owners)
    if args.archive:
        out["native"] = native(args.archive, owners, pairs, out["witnesses"])
    if args.write:
        if not args.archive:
            p.error("Generating the full receipt requires --archive")
        TARGET.write_text(json.dumps(out, indent=2) + "\n")
    saved = json.loads(TARGET.read_bytes())
    if not args.archive:
        del saved["native"]
    assert json.loads(json.dumps(out)) == saved
    print(out["path_triples_by_first_failed_check"])
    print(
        "Native windows and catalogue verified"
        if args.archive
        else "Deposited camera only"
    )
