"""Orient simple cap boundaries on the same triangulation used by the repair law."""

from collections import deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
PREVIOUS = (
    LAW / "openwave/spin_order/charge_turns/two_apertures/orbit/enclosed/contours.py"
)
mesh = run_path(str(PREVIOUS))["mesh"]


def path(graph, a, b):
    queue = deque([a])
    parent = {a: None}
    while queue:
        u = queue.popleft()
        if u == b:
            vertices = [u]
            while vertices[-1] != a:
                vertices.append(parent[vertices[-1]])
            return list(reversed(vertices))
        for v in sorted(graph[u] - parent.keys()):
            parent[v] = u
            queue.append(v)
    raise ValueError("Disconnected corner graph")


class Survey:
    def __init__(self, level, drain):
        self.faces = mesh(level)
        self.sides = {}
        self.corners = {}
        for home, face in enumerate(self.faces):
            for i, a in enumerate(face):
                b = face[(i + 1) % 3]
                self.sides[a, b] = (home, i)
                self.corners.setdefault(a, set()).add(b)
        self.cap = set(self.faces[drain])
        self.defects = {a for a, near in self.corners.items() if len(near) == 5}
        assert len(self.defects) == 12 and len(self.cap & self.defects) <= 1

    def contour(self, inside):
        # Each boundary triangle has one outgoing and one incoming crossing.
        links = {}
        for a in inside:
            for b in self.corners[a] - inside:
                first, _ = self.sides[a, b]
                last, _ = self.sides[b, a]
                assert first not in links
                links[first] = last
        if not links:
            return []
        first = min(links)
        cycle = [first]
        while links[cycle[-1]] != first:
            v = links[cycle[-1]]
            assert v not in cycle
            cycle.append(v)
        if len(cycle) != len(links):
            raise ValueError("Boundary has more than one circuit")
        return cycle

    def sweep(self):
        inside = self.cap.copy()
        yield sorted(inside), self.contour(inside)
        # The remaining corners must also stay connected. Test the actual
        # boundary rather than assigning an embedding height to the screen.
        while len(inside) < len(self.corners):
            frontier = set.union(*(self.corners[u] for u in inside)) - inside
            for v in sorted(frontier):
                try:
                    route = self.contour(inside | {v})
                except ValueError:
                    continue
                inside.add(v)
                yield [v], route
                break
            else:
                raise ValueError("No single-circuit continuation")

    def based(self):
        # Pin one vertex of home zero inside and the next one outside.
        # Contract the absorber triangle so no boundary ever enters it.
        a, b, _ = self.faces[0]
        assert {a, b}.isdisjoint(self.cap)
        groups = [self.cap, *({v} for v in sorted(self.corners.keys() - self.cap))]
        inside = {a}
        yield [a], self.contour(inside)
        while inside != self.corners.keys() - {b}:
            frontier = set.union(*(self.corners[u] for u in inside)) - inside
            for group in groups:
                if b in group or group & inside or not group & frontier:
                    continue
                try:
                    route = self.contour(inside | group)
                except ValueError:
                    continue
                assert 0 in route and route[0] == 0
                inside.update(group)
                yield sorted(group), route
                break
            else:
                raise ValueError("No boundary through home zero")
        yield [b], []

    def pairs(self):
        # Pair neighbouring original corners. Their subdivided edge gives a
        # narrow contour. Include the whole drain cap if the contour hits it.
        original = mesh(0)
        neighbors = {
            u: {v for f in original if u in f for v in f if v != u}
            for u in self.defects
        }

        def match(remaining):
            if not remaining:
                return []
            a = min(remaining)
            for b in sorted(remaining & neighbors[a]):
                region = set(path(self.corners, a, b))
                if region & self.cap:
                    region.update(self.cap)
                if region & self.defects != {a, b}:
                    continue
                route = self.contour(region)
                rest = match(remaining - {a, b})
                if rest is not None:
                    return [([a, b], route), *rest]
            return None

        pairs = match(self.defects)
        assert pairs is not None and len(pairs) == 6
        return pairs
