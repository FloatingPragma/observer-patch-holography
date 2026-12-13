"""First reply of a private tag. Integer arithmetic with an active receiving instrument."""

from itertools import pairwise, permutations
import networkx as nx

from ...dynamics import _layers
from ...source import check_chart
from ..free_records.box import cli
from ..repair_geometry.geometry import charts


def calendar(edges):
    return [[edges[k] for k in layer] for layer in _layers(edges)]


def step(vector, pairs):
    # The equal-charge gate, scaled by 2. Spectator amplitudes are unchanged.
    out = {a: (2 * x, 2 * y) for a, (x, y) in vector.items()}
    for a, b in pairs:
        u, v = vector[a]
        x, y = vector[b]
        out[a] = u + v + x - y, v - u + x + y
        out[b] = x + y + u - v, y - x + u + v
    return out


def echo(schedule, sender, target, delay=0, silent=False):
    """Start at release. At first detection re-emit colour 3, or hold it for delay sweeps."""
    slots = [dict.fromkeys(a for e in layer for a in e) for layer in schedule]
    blank = dict.fromkeys({i for layer in slots for i in layer}, (0, 0))
    live = blank | {sender: (1, 0)}
    period = len(schedule)
    reception = None
    replies = []
    for n in range(1, (len(blank) + delay + 1) * period + 1):
        layer = (n - 1) % period
        for i, (due, v) in enumerate(replies):
            replies[i] = (due, step(v, schedule[layer] if n > due else []))
        live = step(live, schedule[layer])
        if live[target] != (0, 0):
            if reception is None:
                reception = n
            if not silent:
                replies.append((n + delay * period, blank | {target: live[target]}))
            live[target] = (0, 0)  # distinguishable first answers have separate records
        power = sum(sum(u * u for u in v[sender]) for _, v in replies)
        if power:
            # The theory predicts a power of 1/2. Test before encoding it.
            assert power & (power - 1) == 0
            return [reception, n, 2 * n - (power.bit_length() - 1)]
    assert silent
    return None


def predict(edges, schedule, sender, target):
    g = nx.Graph(edges)
    path = nx.shortest_path(g, sender, target)
    d = len(path) - 1
    positions = {frozenset(e): t for t, layer in enumerate(schedule, 1) for e in layer}
    route = [positions[frozenset(e)] for e in pairwise(path)]
    p = len(schedule)
    s = route[0]
    arrival = s + sum((b - a) % p for a, b in pairwise(route))
    before = sum(positions[frozenset(e)] < s for e in g.edges(sender))
    sides = sum(g.degree(i) - 2 for i in path[1:-1]) + g.degree(target) - 1
    return [arrival, s + d * p, 2 * d + sides + before]


def survey(edges, keys):
    schedule = calendar(edges)
    rows = []
    for a, b in permutations(range(len(keys)), 2):
        detected = echo(schedule, a, b)
        assert detected == predict(edges, schedule, a, b)
        # The sender can time its local sweep by repeated use of any one port.
        rows.append([a, b, *detected, (detected[1] - 1) // len(schedule)])
    return dict(
        owners=keys,
        ordered_edges=[list(e) for e in edges],
        period=len(schedule),
        records=rows,
    )


def read(mounted=False):
    c = check_chart(mounted)
    path = [0, 16, 12]
    edges = [tuple(path.index(i) for i in z["edge"]) for z in c["contacts"]]
    small = survey(edges, path)
    schedule = calendar(edges)
    assert echo(schedule, 0, 1, silent=True) is None
    delayed = echo(schedule, 0, 1, delay=1)
    far = echo(schedule, 0, 2)
    assert delayed[1] == far[1] and delayed[2] != far[2]
    _, _, camera = charts(mounted)
    layouts = [
        survey([tuple(e) for e in x["edges"]], x["keys"]) for x in camera["layouts"]
    ]
    return dict(
        level1=c,
        camera_manifest=camera["manifest_sha256"],
        camera_window=camera["window"],
        columns=[
            "sender_index",
            "receiver_index",
            "first_outbound",
            "first_return",
            "negative_log2_unconditional_probability",
            "decoded_range",
        ],
        path=small,
        near_extra_sweep=delayed,
        reversed_order=survey(edges[::-1], path),
        layouts=layouts,
    )


if __name__ == "__main__":
    cli(read, __file__)
