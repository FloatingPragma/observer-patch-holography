"""Compare dual-register launches at all original vertices and edge midpoints."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import Settlement, notebook, np, prepare, whole
from screen import Screen


def circuits(level):
    # A corner at first refinement selects a triangle and one corner slot.
    # Select that slot once, then the descendant at local slot zero.
    first = Screen(1)
    if level == 202:
        adjacent = whole.chart
    else:
        mesh = prepare(level, stock=1)
        across = Screen(level).across

        def adjacent(u):
            return [2 * int(v) + 1 - u % 2 for v in across[u // 2]]

    for axis in range(first.n_corners):
        cells, positions = np.where(first.homes == axis)
        homes = {(4 * int(h) + int(p)) * (4 ** (level - 2))
                 for h, p in zip(cells, positions, strict=True)}
        start = 2 * min(homes)
        x = start
        ring, exits = [], []
        for _ in homes:
            doors = adjacent(x)
            outside, = [v for v in doors if v // 2 not in homes]
            ring.append(x // 2)
            exits.append(outside // 2)
            x = doors[doors.index(outside) - 1]
        assert set(ring) == homes and x // 2 == start // 2
        support = {2 * h + side for h in ring + exits for side in (0, 1)}
        assert len(support) == 4 * len(ring)
        if level == 202:
            mesh = whole.native_map(support)
        loc = {u: 2 * mesh.names.index(u // 2) + u % 2 for u in sorted(support)}
        if all(mesh.active[i] for i in loc.values()):
            yield axis, ring, exits, loc, mesh


def test_ring(ring, exits, loc, mesh):
    n = len(ring)
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    for j in range(n):
        for lane in (0, 1):
            u = loc[2 * ring[j] + lane]
            v = loc[2 * ring[(j + 1) % n] + 1 - lane]
            w = loc[2 * exits[j] + 1 - lane]
            hand[u] = mesh.near[u].tolist().index(v)
            assert mesh.near[u, (int(hand[u]) + 1) % 3] == w
            stock[w] = 0

    def opening(change=None):
        ready = hand.copy()
        if change is not None:
            k = loc[change]
            ready[k] = (int(ready[k]) + 1) % 3
        a = replace(mesh, stock=stock, hand=ready, mask=np.zeros_like(mesh.mask),
                    sources=[])
        return Settlement(a).advance()

    def shoot(base, schedule):
        charges = [[loc[2 * ring[0] + int(i)] for i in pair]
                   for pair in schedule.split("/")]
        b = whole.reserve(base, sum(charges, []))
        for batch in charges:
            whole.advance_reserved(b, batch)
        return notebook(b, loc)

    base = opening()
    controls = {s: shoot(base, s) for s in ("0", "1", "01", "0/1", "1/0")}
    turns = [shoot(opening(2 * h + lane), "01") for h in ring for lane in (0, 1)]
    # Retain physical names only inside this experiment.
    def address(i):
        return None if i < 0 or i == mesh.sink else 2 * int(mesh.names[i // 2]) + i % 2

    ports = {u: [[address(int(j)) for j in row[i]] for row in (mesh.near, mesh.priority)]
             for u, i in loc.items()}
    return dict(ring=ring, exits=exits, ports=ports, controls=controls, turns=turns)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    cases = {}
    for level in (202, 2, 3, 4):
        cases[level] = {i: test_ring(r, e, loc, mesh) for i, r, e, loc, mesh in circuits(level)}
        print(level, len(cases[level]), flush=True)
    raw = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "pairs.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Paired flights reproduced.")
