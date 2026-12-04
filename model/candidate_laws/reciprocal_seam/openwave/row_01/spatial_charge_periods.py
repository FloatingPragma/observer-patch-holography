"""Spatial periods of oriented electric seam records on the Level 202 screen."""

from collections import Counter, defaultdict, deque
from dataclasses import dataclass
from fractions import Fraction
from math import gcd, lcm
from numbers import Rational

from ..row_02.defect_comparison.particle_catalogue.screen_geometry import screen_coordinates
from ..row_04.phase_domain import enrolled_hexagons


def _edge(a, b):
    return (a, b) if a < b else (b, a)


def _reverse(step):
    return step[1], step[0]


def _winding(point, segments):
    """Signed intersections of the dual polygon with the horizontal ray to the right."""
    x, y = point
    winding = 0
    for (x0, y0), (x1, y1) in segments:
        side = (x1 - x0) * (y - y0) - (y1 - y0) * (x - x0)
        if y0 <= y < y1 and side > 0:
            winding += 1
        elif y1 <= y < y0 and side < 0:
            winding -= 1
    return winding


def _turn(step, flux):
    """Signed thirds at a measured crossing, in turns on the e calibration."""
    a, b = step
    reading = flux[_edge(a, b)]
    if isinstance(reading, bool) or not isinstance(reading, Rational):
        raise ValueError("Signed seam records require exact rational readings in thirds")
    value = Fraction(reading) / 3
    return value if a < b else -value


@dataclass
class PeriodClass:
    """Chord periods on an integral cycle basis and the circle section, if it exists."""

    periods: dict
    generator: Fraction
    phases: dict | None

    @property
    def integral(self):
        return self.phases is not None


class ScreenDual:
    """A dual step crosses a measured owner link from its right face to its left.

    Faces are the bounded physical cells. Unavailable links and links beside
    the camera boundary cannot be crossed. Distinct crossings carry their
    own identity, even when they connect the same pair of faces.
    """

    @classmethod
    def from_camera(cls, gateways, measured, owners=None):
        """Recover every physical hexagon and its orientation from owner addresses."""
        selected = set(owners) if owners is not None else None
        all_links = {_edge(a, b) for a, b in gateways}
        readings = {_edge(a, b) for a, b in measured}
        if not readings <= all_links:
            raise ValueError("Measured seam is absent from the physical camera")
        physical = {e for e in all_links if selected is None or (e[0] in selected and e[1] in selected)}
        neighbors = defaultdict(set)
        for a, b in physical:
            neighbors[a].add(b)
            neighbors[b].add(a)
        # The crop can retain an owner while omitting all of its incident links.
        camera_sites = {p for link in all_links for p in link}
        sites = sorted(camera_sites if selected is None else camera_sites & selected)
        coordinates = screen_coordinates("l202", sites)
        xy = {a: (int(x), int(y)) for a, (x, y, _) in zip(sites, coordinates, strict=True)}
        directions = {(2, -1), (-2, 1), (-1, 2), (1, -2), (1, 1), (-1, -1)}
        if any((xy[b][0] - xy[a][0], xy[b][1] - xy[a][1]) not in directions for a, b in physical):
            raise ValueError("Physical gateway does not join adjacent native triangles")
        return cls(xy, physical, enrolled_hexagons(neighbors), readings & physical)

    def __init__(self, xy, gateways, faces, measured):
        self.neighbors = {p: set() for p in xy}
        physical = {_edge(a, b) for a, b in gateways}
        for a, b in physical:
            self.neighbors[a].add(b)
            self.neighbors[b].add(a)
        # A component's leftmost owner lies outside walks on that component.
        # A different component can surround it on a disconnected crop.
        unseen = set(self.neighbors)
        self.anchors = {}
        while unseen:
            root = min(unseen, key=lambda a: (xy[a], a))
            self.anchors[root] = xy[root]
            unseen.remove(root)
            queue = deque([root])
            while queue:
                others = self.neighbors[queue.popleft()] & unseen
                unseen.difference_update(others)
                queue.extend(others)
        enrolled = {_edge(a, b) for a, b in measured}
        left = {}
        self.faces = []
        for face in faces:
            face = tuple(face)
            links = tuple(zip(face, face[1:] + face[:1], strict=True))
            area = sum(xy[a][0] * xy[b][1] - xy[a][1] * xy[b][0] for a, b in links)
            if not area or len(set(face)) != len(face):
                raise ValueError("Degenerate screen face")
            if area < 0:
                face = face[::-1]
                links = tuple(_reverse(link) for link in links)
            for step in links:
                if _edge(*step) not in physical or step in left:
                    raise ValueError("Invalid oriented screen incidence")
                left[step] = len(self.faces)
            self.faces.append(face)

        if len(self.anchors) > 1:
            self.centroids = [tuple(Fraction(sum(xy[p][i] for p in face), len(face)) for i in range(2))
                              for face in self.faces]

        self.boundary = {p for p, peers in self.neighbors.items() if not peers}
        self.dual = {}
        self.adjacent = [[] for _ in self.faces]
        for edge in sorted(physical):
            backward = _reverse(edge)
            if backward not in left or edge not in left:
                self.boundary.update(edge)
            elif edge in enrolled:
                right_face, left_face = left[backward], left[edge]
                self.dual[edge] = (right_face, left_face)
                self.adjacent[right_face].append((left_face, edge))
                self.adjacent[left_face].append((right_face, backward))

        self.parent = {}
        self.tree_order = []
        tree_edges = set()
        for root in range(len(self.faces)):
            if root in self.parent:
                continue
            self.parent[root] = None
            queue = deque([root])
            while queue:
                current = queue.popleft()
                self.tree_order.append(current)
                for other, step in self.adjacent[current]:
                    if other not in self.parent:
                        self.parent[other] = (current, step)
                        tree_edges.add(_edge(*step))
                        queue.append(other)
        self.chords = tuple(sorted(self.dual.keys() - tree_edges))

    def _ends(self, step):
        a, b = step
        ends = self.dual.get(_edge(a, b))
        if ends is None:
            raise ValueError("Crossing requires two camera faces and an enrolled seam")
        return ends if a < b else _reverse(ends)

    def _closed(self, contour):
        contour = tuple(contour)
        ends = [self._ends(step) for step in contour]
        if not ends or any(u[1] != v[0] for u, v in zip(ends, ends[1:] + ends[:1], strict=True)):
            raise ValueError("Expected an oriented closed dual walk")
        return contour

    def measurable_region(self, owners):
        """Smallest enlargement whose boundary uses only available crossings."""
        region = set(owners)
        if not region or not region <= self.neighbors.keys():
            raise ValueError("Unknown or empty owner region")
        queue = deque(region)
        while queue:
            a = queue.popleft()
            if a in self.boundary:
                raise ValueError("Region reaches the edge of the physical camera")
            for b in self.neighbors[a] - region:
                if _edge(a, b) not in self.dual:
                    region.add(b)
                    queue.append(b)
        return frozenset(region)

    def contours(self, owners):
        """Decompose a regional boundary into oriented measured dual walks."""
        region = set(owners)
        if self.measurable_region(region) != region:
            raise ValueError("Region has an unread crossing")
        outgoing = defaultdict(list)
        for a in sorted(region):
            for b in sorted(self.neighbors[a] - region):
                start, _ = self._ends((a, b))
                outgoing[start].append((a, b))
        walks = []
        for start in sorted(outgoing):
            while outgoing[start]:
                current = start
                walk = []
                while True:
                    step = outgoing[current].pop()
                    walk.append(step)
                    _, current = self._ends(step)
                    if current == start:
                        break
                walks.append(self._closed(walk))
        return tuple(walks)

    def star(self, owner):
        (contour,) = self.contours([owner])
        return contour

    def period(self, contour, flux):
        return sum((_turn(step, flux) for step in self._closed(contour)), Fraction())

    def indices(self, contour):
        """Infer each owner's signed winding from the walk, with exterior index zero."""
        contour = self._closed(contour)
        counts = Counter(contour)
        indices = dict.fromkeys(self.anchors, 0)
        if len(self.anchors) > 1:
            points = [self.centroids[self._ends(step)[0]] for step in contour]
            segments = tuple(zip(points, points[1:] + points[:1], strict=True))
            indices = {p: _winding(xy, segments) for p, xy in self.anchors.items()}
        queue = deque(indices)
        while queue:
            a = queue.popleft()
            for b in self.neighbors[a]:
                value = indices[a] - counts[a, b] + counts[b, a]
                if b not in indices:
                    indices[b] = value
                    queue.append(b)
                elif indices[b] != value:
                    raise ValueError("Walk has inconsistent planar winding")
        if indices.keys() != self.neighbors.keys():
            raise ValueError("Physical component has no exterior reference")
        return {owner: index for owner, index in indices.items() if index}

    def fundamental_cycle(self, chord):
        """The chord in canonical direction, followed by its oriented tree return."""
        if chord not in self.chords:
            raise ValueError("Expected a non-tree dual edge")
        first, last = self.dual[chord]

        def to_root(face):
            path = []
            while self.parent[face] is not None:
                face, step = self.parent[face]
                path.append(_reverse(step))
            return path

        head, tail = to_root(first), to_root(last)
        while head and tail and head[-1] == tail[-1]:
            head.pop()
            tail.pop()
        return (chord, *tail, *(_reverse(step) for step in reversed(head)))

    def classify(self, flux):
        """Integrate a tree, then read the residual on every independent cycle."""
        lift = {}
        for face in self.tree_order:
            parent = self.parent[face]
            lift[face] = Fraction() if parent is None else lift[parent[0]] + _turn(parent[1], flux)
        periods = {}
        for step in self.chords:
            start, end = self.dual[step]
            periods[step] = lift[start] + _turn(step, flux) - lift[end]
        denominator = lcm(*(p.denominator for p in set(periods.values())))
        divisor = gcd(*(int(p * denominator) for p in set(periods.values())))
        generator = Fraction(divisor, denominator)
        phases = {face: p % 1 for face, p in lift.items()} if generator.denominator == 1 else None
        return PeriodClass(periods, generator, phases)

    def sample_phases(self, contour, flux, subdivisions):
        """Endpoint readings of a piecewise-linear circle interpolation of signed seams."""
        if type(subdivisions) is not int or subdivisions <= 0:
            raise ValueError("Each crossing requires a positive integer sample count")
        phase = Fraction()
        samples = [phase]
        largest_step = Fraction()
        for edge in self._closed(contour):
            delta = _turn(edge, flux) / subdivisions
            largest_step = max(largest_step, abs(delta))
            for _ in range(subdivisions):
                phase = (phase + delta) % 1
                samples.append(phase)
        return samples, largest_step


def sampled_degree(samples):
    """Unwrap by shortest arcs. Unique recovery of the lifts needs steps below half a turn."""
    if any(isinstance(p, bool) or not isinstance(p, Rational) or not 0 <= p < 1 for p in samples):
        raise ValueError("Circular phase samples require exact residues in [0, 1)")
    if len(samples) < 2 or samples[0] != samples[-1]:
        raise ValueError("Phase path does not close")
    total = Fraction()
    for a, b in zip(samples, samples[1:]):
        displacement = (b - a) % 1
        if displacement == Fraction(1, 2):
            raise ValueError("Antipodal phase readings have two shortest arcs")
        total += displacement if displacement < Fraction(1, 2) else displacement - 1
    return int(total)
