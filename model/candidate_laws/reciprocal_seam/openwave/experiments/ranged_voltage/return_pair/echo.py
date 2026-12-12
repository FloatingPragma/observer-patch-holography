"""Read two booked replies from signed endpoint records, with a matched silent arm."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import networkx as nx

from model.candidate_laws.reciprocal_seam import electric
from model.candidate_laws.reciprocal_seam.openwave.row_20 import camera_shells as shells
from model.candidate_laws.reciprocal_seam.openwave.row_29 import camera_pulse as wave

HERE = Path(__file__).resolve().parent
OW = HERE.parents[2]
A, S = 1557806150, 1557806151
TARGETS = ((1557804903, 15), (1557806199, 77))
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
FLOORS = [Q(0), Q(1, 100), Q(1, 10**6), Q(1, 10**12)]


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rim(face, host, reverse=False):
    j = face.index(host)
    ports = face[j:] + face[:j] + (host,)
    return ports[::-1] if reverse else ports


def choose(graph, faces, refs):
    banned = set(faces[67]) | set(faces[15]) | set(faces[77])
    host, face = TARGETS[1]
    check(set(graph[host]) == {1557806196, 1557806197} <= set(faces[face]),
          "original route obstruction changed")
    for start in range(len(refs)):
        triple = (refs + refs)[start:start+3]
        if banned.intersection(triple):
            continue
        paths = {}
        for host, face in TARGETS:
            candidates = []
            for ref in triple:
                reachable = graph.subgraph(set(graph) - set(faces[67]) - (set(triple)-{ref}))
                distances = nx.single_source_shortest_path_length(reachable, host)
                if ref in distances:
                    path = [ref]
                    while path[-1] != host:
                        p = path[-1]
                        path.append(min(v for v in reachable[p] if distances[v] == distances[p]-1))
                    candidates.append(tuple(path))
            if candidates:
                paths[host] = min(candidates, key=lambda p: (len(p), p))
        if len(paths) == 2:
            return start, triple, paths
    raise ValueError("No common eligible portfolio triple")


def prepare(graph, edges, faces, triple):
    initial = defaultdict(int)
    parents = {v: p for p, v in nx.bfs_edges(graph, S, sort_neighbors=sorted)}
    for ref in triple:
        x = ref
        while x != S:
            y = parents[x]
            initial[tuple(sorted((x, y)))] += 1 if x < y else -1
            x = y
    field = electric.ElectricField(edges, initial, faces=faces)
    stock = dict.fromkeys(graph, 4)
    stock.update(zip(triple, (1, 2, 3)))
    # The two coin reports at this selected branch give identical sharp records.
    terms = [t for t in electric.repair_terms(0, 6, field.read(A, S))
             if t.flux-t.prior_flux == -3]
    check(len(terms) == 2 and {(t.left, t.right) for t in terms} == {(5, 4)}
          and sum(t.amplitude**2 for t in terms) == Q(1, 2), "wrong herald")
    field.apply_term(A, S, terms[0])
    stock[A] = 5
    check(all(field.enclosed([v]) == electric.CHARGE_THIRDS[s] for v, s in stock.items()),
          "opening mismatch")
    return stock, {e: int(field.read(*e)) for e in edges}


def directed(p, q):
    return ((p, q), 1) if p < q else ((q, p), -1)


def boundary(face):
    return [directed(p, q) for p, q in pairwise(face + (face[0],))]


class Arm:
    """Exact E and B numerators with common denominator 9**n after n steps."""
    def __init__(self, stock, field, chart):
        self.stock = stock.copy()
        self.e = field.copy()
        self.chart = chart
        self.b = [0]*len(chart)
        self.den = 1

    def move(self, a, b):
        edge, sign = directed(a, b)
        term = electric.swap_term(self.stock[a], self.stock[b], Q(sign*self.e[edge], self.den))
        self.stock[a], self.stock[b] = term.left, term.right
        value = sign*term.flux*self.den
        check(value.denominator == 1, "inexact write")
        self.e[edge] = value.numerator

    def step(self):
        self.b = [9*b - 3*sum(sign*self.e[e] for e, sign in sides)
                  for b, sides in zip(self.b, self.chart)]
        self.e = {e: 9*x for e, x in self.e.items()}
        for b, sides in zip(self.b, self.chart):
            for e, sign in sides:
                self.e[e] += sign*(b//3)
        self.den *= 9


def relays(face, host):
    ring = rim(face, host)
    paths = []
    for i in range(6):
        a, b = ring[:i+1][::-1], ring[i:]
        paths.append(min((a, b), key=len))
    return paths


class Listener:
    """Trigger only from six delivered signed differences for each sample."""
    def __init__(self, face, host, floor):
        self.edges = boundary(rim(face, host)[:-1])
        self.delay = [len(p)-1 for p in relays(face, host)]
        self.pending = defaultdict(list)
        self.inbox = defaultdict(dict)
        self.value, self.next, self.hit = Q(0), 1, None
        self.floor = floor

    def send(self, n, left, right, drop=False):
        for i, (edge, sign) in enumerate(self.edges):
            if not (drop and i == 0):
                pair = (sign*left.e[edge], sign*right.e[edge])
                self.pending[n+self.delay[i]].append((n, i, pair, left.den))

    def read(self, t):
        for n, i, pair, den in self.pending.pop(t, []):
            self.inbox[n][i] = (pair[0] - pair[1], den)
        while self.hit is None and len(self.inbox[self.next]) == 6:
            reports = self.inbox.pop(self.next)
            self.value -= sum(Q(x, 3*d) for x, d in reports.values())
            if self.value and abs(self.value) >= self.floor:
                self.hit = dict(sample=self.next, receipt=t, value=str(self.value),
                                differences=[str(Q(*reports[i])) for i in range(6)])
            self.next += 1


def run(prep, faces, host, face, path, *, floor=Q(0), mode="forward", wait=0,
        drop=False, launch=True, sender=S, charged=A):
    chart = tuple(map(boundary, faces))
    active, mute, blank = [Arm(*prep, chart) for _ in range(3)]
    if launch:
        for x, y in pairwise(rim(faces[67], charged)):
            active.move(x, y)
            mute.move(x, y)
    target = Listener(faces[face], host, floor)
    home = Listener(faces[67], sender, floor)
    k = len(path)-1
    answer = list(pairwise(rim(faces[face], host, mode == "reverse")))
    moves = defaultdict(list)
    fire = None
    t = 0
    while True:
        target.read(t)
        home.read(t)
        if fire is None and target.hit:
            # A request travels to the holder. The carrier returns one link
            # per comparison. The first rim exchange precedes step fire+1.
            first = t+k
            fire = first+k+wait
            for j, edge in enumerate(pairwise(path)):
                moves[first+j].append((edge, True))
            if mode != "mute":
                for j, edge in enumerate(answer):
                    moves[fire+(0 if mode == "batch" else j)].append((edge, False))
            for j, edge in enumerate(pairwise(path[::-1])):
                moves[fire+6+j].append((edge, True))
        if (fire is None and t == 35) or (fire is not None and t >= fire+max(35, 6+k)):
            break
        for edge, shared in moves.pop(t, []):
            active.move(*edge)
            if shared:
                mute.move(*edge)
        if fire is None:
            target.send(t+1, active, blank, drop)
            blank.step()
        if fire is None or t < fire+32:
            home.send(t+1, active, mute)
        active.step()
        mute.step()
        t += 1
    check(active.stock == mute.stock == prep[0], "stock did not return")
    if home.hit:
        check(fire is not None and home.hit["sample"] > fire, "spurious early echo")
    corrected = home.hit["receipt"] - 6 - 2*k - wait if home.hit else None
    return dict(mode=mode, floor=str(floor), extra_wait=wait, lost=drop, launch=launch,
                outbound=target.hit, rim_start=fire, home=home.hit,
                corrected=corrected, half=str(Q(corrected, 2)) if corrected else None)


def study():
    camera, edges, faces, launch = wave.load_chart()
    manifest = OW.parent / "runs/level202-r7904/manifest.json"
    check(sha256(manifest.read_bytes()).hexdigest() == MANIFEST == camera["manifest_sha256"],
          "manifest mismatch")
    check(launch == 67 and len(faces) == 188, "different opening")
    graph, hops, _ = shells.source_component(camera, 24, A)
    ref = sorted(x for x in graph if hops[x] == 18)
    index, triple, paths = choose(graph, faces, ref)
    prep = prepare(graph, edges, faces, triple)
    charge = {p: Q(1, 3) for p in triple}
    charge[A] = -1
    volt = shells.grounded_potential(graph, S, charge)
    data = {"release":"20261203-electric-seams-v1", "run":camera["run"], "manifest_sha256":MANIFEST,
            "design_sha256":sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "opening":list(faces[67]), "sender":S, "sender_routes":relays(faces[67], S),
            "portfolio_index":index, "positive_thirds":triple, "receivers":[]}
    for host, face in TARGETS:
        path = paths[host]
        def trial(**kwargs):
            return run(prep, faces, host, face, path, **kwargs)
        tests = [trial(mode=m) for m in ("forward", "reverse", "batch", "mute")]
        tests.extend([trial(wait=3), trial(drop=True), trial(launch=False)])
        tests += [trial(floor=f) for f in FLOORS[1:]]
        base, rev, batch, mute, later, lost, quiet = tests[:7]
        check(all(not v["home"] for v in (mute, lost, quiet)), "control leak")
        check(not lost["outbound"] and not quiet["outbound"], "false detection")
        check(base["corrected"] == later["corrected"], "uncorrected wait")
        check(batch["corrected"] == 2*batch["outbound"]["sample"], "batch mismatch")
        data["receivers"].append(dict(host=host, face=face, route=path,
            ports=faces[face], report_routes=relays(faces[face], host),
            selected_voltage=str(volt[host]), trials=tests))
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--create", action="store_true")
    args = p.parse_args()
    out = HERE / "receipt.json"
    data = json.dumps(study(), indent=2) + "\n"
    if args.create:
        with out.open("x") as f:
            f.write(data)
    else:
        check(out.read_text() == data, "receipt mismatch")
        print("Verified two local triggers, return clocks and controls.")
