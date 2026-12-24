"""The public import order from paired reports, with every terminal seal as a check."""
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ..chime import delivery
from ..unison import observer, versions
from ..unison_rise import consensus
from . import growing_view
from .clock import HERE

LAWS = HERE.parent
SUPPORT = Path(consensus.__file__).resolve().parents[1]
ARCHIVE = Path(observer.__file__).resolve().parents[1]


def source_root(law):
    """Resolve each collection on disk while keeping its original receipt keys."""
    if law in ('unison', 'arc'):
        return ARCHIVE
    return SUPPORT if law == 'rise' else LAWS


def archives():
    base = source_root('unison')/'unison'
    for key in ('0', '1', '2', '3', 'repeat', 'prospective'):
        yield 'unison', base/'records'/key
    for key in ('1801', '1802', '1803', '1804', '2804', '3804', 'series'):
        yield 'arc', base/'round_screen'/'records'/key
    for key in ('panel', 'reach', 'pair', 'duplex'):
        yield 'rise', source_root('rise')/'unison_rise'/'records'/key
    for law in ('loom', 'spindle'):
        for extra in ('', 'clock_replica'):
            root = LAWS/('unison_'+law)/extra
            for key in json.loads((root/'manifest.json').read_bytes()):
                yield law, root/'records'/key


def files(law, path):
    tape, book = path/'pass.npz', path/'versions.npz'
    if law == 'rise':
        shared = {'panel':'quiet', 'reach':'early'}.get(path.name, path.name)
        tape, book = path.parent/shared/'field.npz', path/'lab.npz'
    return path/'home.json', tape, book


def open_history(law, path):
    header, field, seals = files(law, path)
    log = json.loads(header.read_bytes())
    with np.load(field, allow_pickle=False) as f, np.load(seals, allow_pickle=False) as g:
        tape, book = dict(f), dict(g)
    if law == 'rise':
        tape['lab'] = book.pop('lab')
    versions.audit(log, tape, book)
    return log, tape, book


def packet_graph(inbox):
    """Only the origin label and its three measured opening pairs go into this step."""
    ordered = sorted(inbox, key=lambda p: p['home'])
    data = np.stack([np.column_stack([p['lo'][0], p['hi'][0]]) for p in ordered])
    return growing_view.overlaps(data)


def topology(faces, graph):
    """Certify that the received incidence gives a closed orientable triangular sphere."""
    rings, sides = defaultdict(dict), {}
    for i, face in enumerate(faces):
        a, b, c = map(int, face)
        if len({a, b, c}) != 3:
            raise ValueError('repeated vertex')
        for x, y, z in ((a,b,c), (b,c,a), (c,a,b)):
            if (x,y) in sides or y in rings[x]:
                raise ValueError('repeated half edge')
            sides[x,y] = i
            rings[x][y] = z
    for ring in rings.values():
        start = x = next(iter(ring))
        seen = set()
        while x not in seen:
            seen.add(x)
            x = ring[x]
        if x != start or seen != set(ring):
            raise ValueError('singular corner')
    dual = np.zeros_like(graph)
    for (x,y), i in sides.items():
        dual[i, sides[y,x]] = True
    if not np.array_equal(dual, graph) or len(rings)-len(sides)//2+len(graph) != 2:
        raise ValueError('wrong surface or contact graph')
    return len(rings)


def ranges(graph):
    d = shortest_path(graph, directed=False, unweighted=True, method='D')
    if not np.isfinite(d).all():
        raise ValueError('disconnected')
    d = d.astype('<i2')
    # The truncated distance relation at each successive write must be
    # exactly the union of the four predecessor relations.
    prev = np.eye(len(d), dtype=bool)
    peers = np.nonzero(graph)[1].reshape(-1, 3)
    for lag in range(1, int(d.max())+1):
        prev = prev | prev[peers[:,0]] | prev[peers[:,1]] | prev[peers[:,2]]
        if not np.array_equal(prev, d <= lag):
            raise ValueError('wrong import closure')
    if not np.all((d[peers[:,0], peers[:,1]] == 2)
                  & (d[peers[:,0], peers[:,2]] == 2)
                  & (d[peers[:,1], peers[:,2]] == 2)):
        raise ValueError('missing three-branch star')
    return d


def obstruction(d, limit):
    """Diagonal lower bounds vs side upper bounds. An absent comparison only bounds
    separation up to the last available version. Return None on search failure."""
    a = 0
    floor = np.minimum(d.astype(np.int64)-1, limit).clip(min=0)**2
    for c in np.argsort(-d[a], kind='stable'):
        eligible = np.flatnonzero((d[a] <= limit) & (d[c] <= limit)
                                  & (d[a] > 0) & (d[c] > 0))
        if len(eligible) < 2:
            continue
        side = d[a,eligible].astype(np.int64)**2+d[c,eligible].astype(np.int64)**2
        gap = floor[a,c]+floor[np.ix_(eligible, eligible)]-side[:,None]-side[None,:]
        np.fill_diagonal(gap, -1)
        if gap.max() >= 0:
            u, v = np.unravel_index(gap.argmax(), gap.shape)
            b, e = eligible[u], eligible[v]
            cycle = [a, b, c, e]
            return dict(cycle=list(map(int, cycle)), distances=d[np.ix_(cycle,cycle)].tolist(),
                        lower_squared=int(floor[a,c]+floor[b,e]),
                        upper_squared=int(side[u]+side[v]), gap=int(gap[u,v]))
    return None


def pairs(d, T):
    # For gap k, T+1-k ordered choices of the starting version.
    lag = np.maximum(d.astype(np.int64), 1)
    count = np.maximum(0, T+1-lag)
    return int((count*(count+1)//2).sum())


def check(law, path, cache):
    raw, tape, book = open_history(law, path)
    peers = (0, 15 if law == 'rise' else len(raw['faces'])-1)
    packets = list(observer.packets(raw, tape, book))
    results = []
    for who in peers:
        inbox, routes = delivery.receive(raw, packets, who)
        graph = packet_graph(inbox)
        # This separately replays every public byte, the local signs and the seal.
        log, delivered, signs, receipt = observer.delivered(
            raw, tape, book, who, corner_bundle=law != 'unison')
        N, T = len(graph), log['passes']
        if 'seed' in log or set(log['final_loads']) >= {0,2} or receipt['last_repair'] != T:
            raise ValueError('unsettled or unredacted')
        corners = topology(log['faces'], graph)
        signature = sha256(graph.tobytes()).hexdigest()
        if signature not in cache:
            cache[signature] = ranges(graph)
        d = cache[signature]
        if not np.array_equal([r[1] for r in sorted(routes)], d[who]):
            raise ValueError('wrong receiver arrivals')
        results.append((log, delivered, signs, receipt, signature))
    left, right = results
    if (left[0] != right[0] or left[4] != right[4] or left[3]['active_sha256'] != right[3]['active_sha256']
            or not np.array_equal(left[2], right[2]) or set(left[1]) != set(right[1])):
        raise ValueError('receivers disagree')
    for key in left[1]:
        np.testing.assert_array_equal(left[1][key], right[1][key], strict=True)
    root = left[3]['active_sha256']
    hist = consensus.seals(d, T, root, book)
    if sum(hist.values()) != N:
        raise ValueError('missing seal')
    return dict(files={p.relative_to(source_root(law)).as_posix():sha256(p.read_bytes()).hexdigest()
                       for p in files(law, path)}, graph=signature, homes=N, corners=corners,
                writes=T, diameter=int(d.max()), seals=hist, receivers=list(peers),
                active_sha256=root, signs=int(np.count_nonzero(signs)), events=N*(T+1),
                pairs=pairs(d,T), obstruction=obstruction(d,T))


def report():
    rows, cache = {}, {}
    for law, path in archives():
        key = law+'/'+path.name
        row = rows[key] = check(law, path, cache)
        print(key, row['writes'], (row['obstruction'] or {}).get('gap'), flush=True)
    return rows


if __name__ == '__main__':
    rows = report()
    Path(__file__).with_suffix('.json').write_text(json.dumps(rows, indent=2)+'\n')
