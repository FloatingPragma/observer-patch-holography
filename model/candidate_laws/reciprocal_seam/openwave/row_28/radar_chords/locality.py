"""Replay a matched charged circuit on three authenticated seven-face charts."""

import argparse
from collections import Counter, deque
from copy import deepcopy
from hashlib import file_digest
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from .experiment import RELEASE, digest, require


RUNS = {
    # manifest SHA-256, first owner of the designated central hexagon
    'level8': ('9d07963031855c80293882694d086fb310fa34ceefcdcb1ca84f551935cf57ce', 955296),
    'level10': ('e2e8e20eb10c2821d274e064b26ed912feccdf463d6b462bfd74596d97568d3b', 16533747),
    'level202-r3000': ('4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47', 1597170299),
}


def sides(face):
    return zip(face, face[1:] + face[:1], strict=True)


def sha(path):
    with path.open('rb') as handle:
        return file_digest(handle, 'sha256').hexdigest()


def charts(archive, run, expected, anchor):
    folder = archive / run
    manifest_file = folder / 'manifest.json'
    require(sha(manifest_file) == expected, f'Unexpected manifest for {run}')
    m = json.loads(manifest_file.read_bytes())
    require(m['run'] == run and m['release'] == RELEASE, 'Run is not from current electric-seam release')
    checked = []

    def shard(name):
        rel = f'material/{name}'
        path = folder / rel
        require(sha(path) == m['files'][f'{run}/{rel}']['sha256'], f'Hash mismatch: {path}')
        checked.append(name)
        return path

    population = json.loads(shard('geometry.json').read_bytes())['owners']

    def read(file, dtype, stride):
        return np.memmap(shard(file), dtype=dtype, mode='r', shape=(population, stride))

    offsets = read('keys.u64', '<u8', 1)[:, 0] if run.startswith('level202') else None
    core = read('core-mask.u8', 'u1', 1)[:, 0] if offsets is not None else None
    root = int(np.searchsorted(offsets, anchor)) if offsets is not None else anchor
    if offsets is not None:
        require(0 <= root < population and int(offsets[root]) == anchor, 'Cannot recover registered owner')
    neighbors, reverse = read('neighbors.u32', '<u4', 3), read('reverse.u8', 'u1', 3)
    rows, electric = read('rows.u8', 'u1', 48), read('electric.i8', 'i1', 8)

    def face(anchor, slot):
        a, s = start = (anchor, slot)
        route = []
        for _ in range(6):
            require(core is None or core[a], 'Selected face touched an uncertified edge')
            route.append(a)
            b, t = int(neighbors[a, s]), int(reverse[a, s])
            require(b < population and t < 3 and int(neighbors[b,t]) == a and int(reverse[b,t]) == s,
                    'Selected crossing lacks reciprocal ownership')
            require((int(rows[a,7]) >> s) & (int(rows[b,7]) >> t) & 1,
                    'Selected crossing lacks two-ended enrollment')
            require(int(electric[a,s]) != -128 and int(electric[a,s]) == -int(electric[b,t]),
                    'Selected archive crossing is missing a signed electric comparison')
            a, s = b, (t+1) % 3
        require((a,s) == start and len(set(route)) == 6, 'Selected record is not a simple hexagon')
        return tuple(route)

    center = face(root, 0)
    group = [center]
    for u,v in sides(center):
        (slot,) = np.flatnonzero(neighbors[v] == u)
        group.append(face(v, int(slot)))
    addresses = [int(offsets[i]) if offsets is not None else i
                 for i in dict.fromkeys(v for shape in group for v in shape)]
    roles = {v:i for i,v in enumerate(dict.fromkeys(v for shape in group for v in shape))}
    return tuple(tuple(roles[v] for v in shape) for shape in group), addresses, checked


def prepared_records(faces, addresses):
    # Choose addresses only after defining the physical roles on the oriented chart.
    edge = lambda a,b: tuple(sorted((a,b)))
    graph = {i:set() for i in range(len(addresses))}
    role_edges = {edge(a,b) for face in faces for a,b in sides(face)}
    for a,b in role_edges:
        graph[a].add(b)
        graph[b].add(a)
    root = faces[0][0]
    predecessors = {root:None}
    queue = deque([root])
    while queue:
        parent = queue.popleft()
        for neighbor in sorted(graph[parent]-predecessors.keys()):
            predecessors[neighbor] = parent
            queue.append(neighbor)
    initial = Counter()
    stock = dict.fromkeys(addresses, 4)
    stock[addresses[root]] = 5
    for ref in sorted(set(graph)-set(faces[0]))[:3]:
        stock[addresses[ref]] = 1
        u = ref
        while predecessors[u] is not None:
            a, b = addresses[u], addresses[predecessors[u]]
            initial[edge(a,b)] += 1 if a < b else -1
            u = predecessors[u]
    f = [tuple(addresses[v] for v in cycle) for cycle in faces]
    e = [edge(addresses[a],addresses[b]) for a,b in role_edges]
    park = ElectricField(e, initial, faces=f)
    require(park.divergence() == {v: CHARGE_THIRDS[s] for v,s in stock.items()}, 'Prepared Gauss record differs')
    records = {}
    for label, route in [('park', ()), ('plus', f[0]), ('minus', (f[0][0], *reversed(f[0][1:])))]:
        field, loads = deepcopy(park), stock.copy()
        for a,b in sides(route):
            term = swap_term(loads[a], loads[b], field.read(a,b))
            loads[a], loads[b] = term.left, term.right
            field.apply_term(a,b,term)
        require(loads == stock, 'Launched marker did not restore its local stock')
        samples = []
        for _ in range(13):
            require(field.divergence() == park.divergence(), 'Pulse changed enclosed electric budget')
            word = []
            for face in f:
                for a,b in sides(face):
                    x, y = field.read(a,b), field.read(b,a)
                    require(x == -y, 'Two ends disagree on the sign convention')
                    word.extend((str(x),str(y)))
            samples.append(word)
            field.step()
        records[label] = samples
    require(records['plus'] != records['park'] and records['minus'] != records['plus'], 'Controls did not resolve the pulse')
    return records, len(role_edges)


def audit(archive):
    canonical = first = None
    receipt = {'release': RELEASE, 'runs': {}}
    for run, (manifest, anchor) in RUNS.items():
        adjacency, endpoints, shards = charts(archive, run, manifest, anchor)
        readings, edges = prepared_records(adjacency, endpoints)
        if first is None:
            canonical, first = adjacency, readings
        require(adjacency == canonical and readings == first, f'Observer words differ in {run}')
        receipt['runs'][run] = {'manifest_sha256': manifest, 'authenticated_material_shards': shards,
                                'matched_owner_offsets': endpoints, 'edges': edges}
    receipt['oriented_faces_by_role'] = canonical
    receipt['records_per_run'] = sum(len(w) for arm in first.values() for w in arm)
    receipt['identical_records_sha256'] = digest(first)
    receipt['scope'] = 'Commissioned matched stock and flux on an enrolled parked chart. No proper time assigned.'
    return receipt


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('observations', type=Path)
    cli.add_argument('--verify', action='store_true')
    args = cli.parse_args()
    output = json.dumps(audit(args.observations), indent=2, sort_keys=True)+'\n'
    if args.verify:
        require(output == Path(__file__).with_name('locality.json').read_text(), 'Saved receipt differs from replay')
        print('Verified matched circuit records and source shards')
    else:
        print(output, end='')
