"""Absolute signed seam readings on balanced placements of a native strict birth."""

from collections import Counter, deque
from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

from ... import RELEASE
from ...electric import CHARGE_THIRDS, DOUBLE, ElectricField, SHARP_STOCKS, VACANT, repair_terms, swap_term
from ..row_04.phase_domain import APERTURE_SHA256, HERE as APERTURE, enrolled_hexagons, require


HERE = Path(__file__).resolve().parent
PRIMARY = (1557806150, 1557806151)
HELD = (1557806866, 1557806867)
CATALOGUE = (1431127786, 1431127797)
CATALOGUE_RECEIVER = 1431127787


def edge(a, b):
    return (a, b) if a < b else (b, a)


def traverse(neighbors, origins, avoid=()):
    """Shortest paths with ties resolved by ascending native address."""
    roots = sorted(set(origins))
    parent = dict.fromkeys(roots)
    distance = dict.fromkeys(roots, 0)
    excluded = set(avoid)
    queue = deque(roots)
    while queue:
        a = queue.popleft()
        for b in sorted(neighbors[a]):
            if b not in parent and b not in excluded:
                parent[b] = a
                distance[b] = distance[a] + 1
                queue.append(b)
    return parent, distance


@dataclass(frozen=True)
class Birth:
    rank: int
    stocks: tuple
    archived_change: int | None


@dataclass(frozen=True)
class Camera:
    sites: tuple
    gateways: tuple
    edges: tuple
    neighbors: dict
    physical_neighbors: dict
    faces: tuple
    births: dict
    archive_sha256: str

    def path(self, start, stop, avoid=()):
        parent, _ = traverse(self.neighbors, (start,), avoid)
        if stop not in parent:
            raise ValueError("No enrolled route between the two placements")
        route = [stop]
        while route[-1] != start:
            route.append(parent[route[-1]])
        return tuple(reversed(route))


def camera_from_records(sites, gateways, enrolled, births, digest):
    sites = tuple(sorted(sites))
    gateways = tuple(sorted(gateways))
    edges = tuple(sorted(enrolled))
    neighbors = {p: set() for p in sites}
    physical = {p: set() for p in sites}
    for endpoints, graph in ((gateways, physical), (edges, neighbors)):
        for a, b in endpoints:
            require(a < b and b not in graph[a], "Invalid paired seam")
            graph[a].add(b)
            graph[b].add(a)
    require(set(edges) <= set(gateways) and births.keys() <= set(edges), "Unregistered source seam")
    return Camera(sites, gateways, edges, neighbors, physical, tuple(enrolled_hexagons(neighbors)), births, digest)


@cache
def source_camera():
    raw = (APERTURE / "phase-aperture.json").read_bytes()
    require(sha256(raw).hexdigest() == APERTURE_SHA256, "Different Level 202 camera")
    data = json.loads(raw)
    manifest = (HERE.parents[1] / "runs/level202-r7904/manifest.json").read_bytes()
    run = json.loads(manifest)
    require(data["manifest_sha256"] == sha256(manifest).hexdigest()
            and data["run"] == run["run"] and run["release"] == RELEASE, "Different native release")
    births, enrolled, gateways = {}, [], []
    for a, b, rank, first, second, change in data["gateways"]:
        gateways.append((a, b))
        if rank is None:
            continue
        enrolled.append((a, b))
        if first >> 4 == 1:
            stocks = (SHARP_STOCKS[first & 3], SHARP_STOCKS[second & 3])
            outcomes = {term.flux for term in repair_terms(*stocks)}
            require(change in outcomes, "Archived change absent from native birth")
            births[a, b] = Birth(rank, stocks, change)
    return camera_from_records((p for p, _ in data["sites"]), gateways, enrolled, births, APERTURE_SHA256)


@cache
def catalogue_camera():
    """The listed lepton's material camera has no archived seam-flux outcomes."""
    raw = (HERE / "lepton-cut.json").read_bytes()
    digest = sha256(raw).hexdigest()
    require(digest == "81af816003aabdefdb502f1749b8a2e37941bb7ebfdb3f4c05c8b01690dd915c",
            "Different deposited lepton geometry")
    data = json.loads(raw)["archive"]
    identity_raw = (HERE.parent / "row_02/defect_comparison/electron_decision/identity.json").read_bytes()
    require(sha256(identity_raw).hexdigest() == data["identity_sha256"], "Different catalogue identity")
    identity = json.loads(identity_raw)
    require(identity["original_source_partner_receiver"] == data["owners"] == [*CATALOGUE, CATALOGUE_RECEIVER]
            and identity["inputs_sha256"] == data["public_archive_digests"], "Different booked source")
    rows = {int(p): row for p, row in data["recorded_chart"].items()}
    gateways, enrolled = set(), set()
    for p, row in rows.items():
        for slot, q in enumerate(row["neighbours"]):
            gateways.add(edge(p, q))
            if q in rows:
                reciprocal = rows[q]["neighbours"].index(p)
                if (row["enrollment"] >> slot) & (rows[q]["enrollment"] >> reciprocal) & 1:
                    enrolled.add(edge(p, q))
    native = identity["two_independent_original_births"][0]
    require([native["active"], native["partner"]] == list(CATALOGUE) and native["sharp_loads"] == [2, 0]
            and native["formation_rank"] == 1 and edge(CATALOGUE[0], CATALOGUE_RECEIVER) in enrolled,
            "Different native lepton birth or delivery")
    return camera_from_records({p for seam in gateways for p in seam}, gateways, enrolled,
                               {CATALOGUE: Birth(1, (DOUBLE, VACANT), None)}, digest)


@dataclass(frozen=True)
class Snapshot:
    flux: dict
    stocks: dict

    def read(self, a, b):
        return self.flux[a, b] if a < b else -self.flux[b, a]


@dataclass(frozen=True)
class Branch:
    collar: tuple
    amplitude: Fraction
    charged_at_birth: int
    parked: dict
    transported: dict


@dataclass(frozen=True)
class SourceRun:
    references: tuple
    limbs: tuple
    blank: dict


def balanced_preparation(camera, birth, route, references=None):
    """Three fixed +e/3 stocks each supply one third of inward flux to the double."""
    donor = birth[camera.births[birth].stocks.index(DOUBLE)]
    parent, _ = traverse(camera.neighbors, (donor,))
    _, distances = traverse(camera.physical_neighbors, (*birth, *route))
    choices = sorted((p for p in parent if distances[p] > 0), key=lambda p: (-distances[p], p))
    refs = tuple(choices[:3] if references is None else references)
    require(len(refs) == len(set(refs)) == 3 and set(refs) <= set(choices),
            "Three distinct reachable references must lie off the birth and route")
    initial = dict.fromkeys(camera.sites, VACANT)
    initial[donor] = DOUBLE
    flux = Counter()
    for colour, ref in enumerate(refs, 1):
        initial[ref] = colour
        p = ref
        while p != donor:
            q = parent[p]
            flux[edge(p, q)] += 1 if p < q else -1
            p = q
    return refs, initial, flux


def capture(camera, field, stocks):
    divergence = field.divergence()
    require(stocks.keys() == set(camera.sites) and divergence.keys() <= stocks.keys()
            and all(divergence.get(p, 0) == CHARGE_THIRDS[s] for p, s in stocks.items()),
            "Absolute flux and calibrated stock disagree")
    flux = {(a, b): field.read(a, b) for a, b in camera.edges}
    require(all(value == -field.read(b, a) for (a, b), value in flux.items()), "Nonreciprocal seam")
    return Snapshot(flux, stocks.copy())


def release(camera, initial, flux, birth, term, route, waits):
    stocks = initial.copy()
    field = ElectricField(camera.edges, flux, faces=camera.faces)
    capture(camera, field, stocks)
    a, b = birth
    field.apply_term(a, b, term)
    stocks[a], stocks[b] = term.left, term.right
    for p, q in pairwise(route):
        swap = swap_term(stocks[p], stocks[q], field.read(p, q))
        field.apply_term(p, q, swap)
        stocks[p], stocks[q] = swap.left, swap.right
    for p, q in camera.edges:
        quiet, = repair_terms(stocks[p], stocks[q], field.read(p, q))
        require((quiet.left, quiet.right, quiet.flux, quiet.collar, quiet.amplitude) ==
                (stocks[p], stocks[q], quiet.prior_flux, None, 1), "Active ordinary contact during free wait")
    records = {}
    for tick in range(max(waits) + 1):
        if tick in waits:
            records[tick] = capture(camera, field, stocks)
        if tick < max(waits):
            field.step(Fraction(1, 3))
    return records


def source_runs(camera, birth, route, *, park_at=0, waits=(0, 1, 3), references=None):
    """Compare two stops on one booked route, with identical birth, references and free waits."""
    a, b = birth
    require(birth in camera.births, "Missing authenticated strict birth")
    route = tuple(route)
    waits = tuple(waits)
    require(route and route[0] in birth and set(route[1:]).isdisjoint(birth) and len(set(route)) == len(route)
            and all(q in camera.neighbors[p] for p, q in pairwise(route)), "Invalid booked route")
    require(0 <= park_at < len(route) and waits and all(isinstance(t, int) and t >= 0 for t in waits),
            "Invalid placement or free wait")
    refs, initial, flux = balanced_preparation(camera, birth, route, references)
    terms = repair_terms(*camera.births[birth].stocks, flux[a, b])
    limbs, by_output = [], {}
    for term in terms:
        require(sorted((CHARGE_THIRDS[term.left], CHARGE_THIRDS[term.right])) == [-3, 0],
                "Different native birth sector")
        output = (term.left, term.right, term.flux)
        if output not in by_output:
            parked = release(camera, initial, flux, birth, term, route[:park_at+1], waits)
            moved = release(camera, initial, flux, birth, term, route, waits)
            by_output[output] = parked, moved
        charged = a if CHARGE_THIRDS[term.left] == -3 else b
        limbs.append(Branch(term.collar, Fraction(term.amplitude), charged, *by_output[output]))
    require(len({(limb.collar, limb.charged_at_birth) for limb in limbs}) == len(limbs)
            and sum(limb.amplitude**2 for limb in limbs) == 1,
            "Incomplete strict-birth records")
    empty = ElectricField(camera.edges, faces=camera.faces)
    blank = capture(camera, empty, dict.fromkeys(camera.sites, VACANT))
    return SourceRun(refs, tuple(limbs), dict.fromkeys(waits, blank))
