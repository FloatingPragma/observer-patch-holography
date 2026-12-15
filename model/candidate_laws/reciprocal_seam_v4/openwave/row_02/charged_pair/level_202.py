"""Mount the two charge experiments at a recorded strict opening on Level 202."""

from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from .....reciprocal_seam.electric import CHARGE_THIRDS, SHARP_STOCKS, repair_terms, swap_term
from .....reciprocal_seam.openwave.row_02.charged_recoil_grating import closed_rims
from .....reciprocal_seam.openwave.row_04.phase_domain import APERTURE_SHA256, HERE
from ....dynamics import Sector, _layers
from ....source import MANIFEST, RUNS
from . import companion, companion_clock, guide_phases, send_line, source_push as push

PATH = (1557804865, 1557804867, 1557804864, 1557804352, 1557804355,
        1557804354, 1557806465, 1557806476, 1557806470, 1557806471)
REF = 1557804866
EDGES = [*pairwise(PATH), (REF, PATH[1])]
RUN = "level202-r7904"


def wiring(mounted=False):
    data = (HERE / "phase-aperture.json").read_bytes()
    assert sha256(data).hexdigest() == APERTURE_SHA256
    camera = json.loads(data)
    raw = (RUNS / RUN / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == camera["manifest_sha256"] == closed_rims.MANIFEST
    manifest = json.loads(raw)
    assert camera["run"] == manifest["run"] == RUN
    graph = nx.Graph()
    for i, j, rank, a, b, delta in camera["gateways"]:
        if rank:
            assert i < j
            graph.add_edge(i, j, record=(rank, a, b, delta))
    if mounted:
        other = closed_rims.enroll(MANIFEST.parent.parent / RUN, list(graph.edges()))
        for i, j, _, _, rank, a, b, delta in other["oriented_gates_owner_peer_slots_rank_receipts_flux"]:
            actual = (rank, a, b, delta) if i < j else (rank, b, a, -delta)
            assert graph[i][j]["record"] == actual
    ranks = [graph[i][j]["record"][0] for i, j in EDGES]
    order = sorted(range(2, 9), key=ranks.__getitem__)
    layers = [[order[j] for j in group] for group in _layers([EDGES[j] for j in order])]
    assert [sorted(group) for group in layers] == [[2, 4, 6, 8], [3, 5, 7]]
    opening = list(graph[REF][PATH[1]]["record"])
    assert opening == [18, 24, 18, -3]
    outside = graph.copy()
    outside.remove_edges_from(EDGES[:-1])
    tree = list(nx.bfs_edges(outside, PATH[0], sort_neighbors=sorted))
    assert set(PATH[1:]) | {REF} <= {b for _, b in tree}
    return dict(release=manifest["release"], seed=manifest["seed"], manifest_sha256=closed_rims.MANIFEST,
                aperture_sha256=APERTURE_SHA256, path=list(PATH), reference=REF, priorities=ranks,
                opening=opening, layers=layers), tree


def prepare(tree, fields, opening, *, reserved=()):
    """Correct both charge branches to a lower at PATH[1]. Pay the reference link once."""
    colours = [b for _, b in tree if b not in (*PATH, REF, *reserved)][:6]
    held = {b: 1+i % 3 for i, b in enumerate(colours)}
    labels = dict.fromkeys(PATH, 0)
    labels.update({PATH[0]: 5, PATH[1]: 5, REF: 4})
    demand = {b: CHARGE_THIRDS[t] for b, t in (held | labels).items()}
    for (a, b), e in zip(EDGES[:-1], fields, strict=True):
        demand[a] -= e
        demand[b] += e
    flux = {}
    for a, b in reversed(tree):
        if e := demand.pop(b, 0):
            flux[b, a] = e
            demand[a] = demand.get(a, 0)+e
    assert demand == {PATH[0]: 0}
    final = flux.pop((REF, PATH[1]), 0)-flux.pop((PATH[1], REF), 0)
    _, left, right, delta = opening
    x, y = SHARP_STOCKS[left & 3], SHARP_STOCKS[right & 3]
    assert (x, y) == (0, 6)
    reports = []
    for t in repair_terms(x, y, final):
        reports.append([t.collar[0], t.left, t.flux-final, float(t.amplitude**2)])
        if t.left == 5:
            t = swap_term(t.left, t.right, t.flux)
        assert (t.left, t.right, t.flux) == (4, 5, final)
    assert sum(row[-1] for row in reports) == 1 and delta in {r[2] for r in reports}
    setup = dict(fields=[*fields, final], strict=reports, held=[list(p) for p in held.items()],
                 exterior=[[a, b, e] for (a, b), e in sorted(flux.items())])
    return setup, Sector(EDGES, labels, setup["fields"])


def kick(s, start, n):
    """Read the entire two-wait action after moving the source. Undo every swap."""
    loc = np.arange(len(s.words))
    route = []
    if n > 0:
        for i in range(2, 6):
            edges = list(range(i, 10-i+2*(i % 2)))
            route += edges+edges[-2::-1]
    route += list(range(1, 9))
    if n:
        route += list(range(9))+list(range(7, -1, -1))
    for j in route:
        loc = s.swaps[j, loc]
    cost = np.zeros(len(loc))
    for _ in range(2):
        cost += s.electric[loc]
        for j in range(1, 9, 2):
            loc = s.swaps[j, loc]
    for j in reversed(route):
        loc = s.swaps[j, loc]
    assert np.array_equal(loc, np.arange(len(loc)))
    return np.exp(-1j*max(1, abs(n))*cost[start])


def release(s, layers, row, *, echo=False, on_hit=None):
    """Restrict the actual tree to one parked lower and a mobile charge and upper."""
    labels = np.array(s.words)[:, [s.owners.index(a) for a in (*PATH, REF)]]
    ix = np.flatnonzero((labels[:, 0] == 5) & (labels[:, 1] == 0) & (labels[:, -1] != 5))
    assert len(ix) == 64
    arm = labels[ix, 2:-1]
    pos = np.argmax(arm == 5, axis=1)
    bare = np.array([np.flatnonzero((pos == j) & (labels[ix, -1] == 4)).item() for j in range(8)])
    same = np.array([np.flatnonzero((pos == j) & (arm[:, j ^ 1] == 4)).item() for j in range(8)])
    eye = np.eye(64)
    odd = (eye[:, bare]-eye[:, same])/np.sqrt(2)

    def visit(active):
        assert np.isin(s.swaps[active][:, ix], ix).all()
        return expm(-1j*s._generator(active)[np.ix_(ix, ix)])

    turns = [visit(group) for group in layers]
    sweep = turns[1] @ turns[0]
    hold = visit([2])
    wait = np.diag(np.exp(-1j*s.electric[ix]))
    comparison = {}
    if echo:
        rates = guide_phases.local(wait.diagonal()[bare], [t[np.ix_(bare, bare)] for t in turns],
                                   kick(s, ix[bare], 0))
        correction = guide_phases.corrections(rates)
        sweep = guide_phases.apply(turns, pos, correction)
        comparison["calibration"] = rates

    def apply(n):
        x = kick(s, ix, n)
        return guide_phases.undo_blank(x, pos, n, correction) if echo else x

    loc = send_line.controller(hold, wait, row["waits"])
    receiver = send_line.controller(visit([8]), wait, row["waits"]).T
    v = loc @ odd[:, row["lower_start"]]
    state = send_line.age(hold, np.outer(v, v.conj()))
    # Terminal transposition between REF and the neutral seat returns the route.
    def sign(j):
        perm = ix.copy()
        for edge in [9, *range(1, 2+j), *range(j, 0, -1), 9]:
            perm = s.swaps[edge, perm]
        return eye[:, [np.flatnonzero(ix == k).item() if k in ix else i
                       for i, k in enumerate(perm)]]

    side = row["lower_start"]
    hits, away = eye[pos == 6+side], eye[pos < 6]
    h = hits @ receiver
    detectors = (h, hits @ (eye-sign(7-side)) @ receiver/2, away, away @ (eye-sign(7))/2)
    records = []
    rho = state
    for stop in range(1, max(companion.STOPS)+1):
        rho = sweep @ rho @ sweep.conj().T
        if stop in companion.STOPS:
            records.append([np.trace(x @ rho @ x.conj().T).real for x in detectors])
            if on_hit is not None:
                # On separate copies continue after the charge line, before the sign.
                on_hit(stop, ix[pos == 6+side], h @ rho @ h.conj().T)

    u = sweep[np.ix_(bare, bare)]
    starts = push.launch(hold[np.ix_(bare[:2], bare[:2])])
    blank = push.crossings(apply(0)[bare], u, starts)
    charged, tagged = [], []
    spread = sum(odd[:, j:j+2] @ odd[:, :2].T for j in range(0, 8, 2))/2
    for n in push.PULSES:
        pair = []
        for sign_n in (n, -n):
            pulse = apply(sign_n)
            pair.append(push.crossings(pulse[bare], u, starts))
            x = pulse[:, None]*spread
            rho = x @ state @ x.conj().T
            rates = []
            for _ in range(2):
                rho = sweep @ rho @ sweep.conj().T
                rates.append(rho.diagonal().real[pos >= 4].sum())
            tagged.append(rates)
        charged.append(pair)
    return dict(**comparison, arrivals=np.round(records, 11).tolist(), blank=blank,
                charged=charged, right=np.round(np.array(tagged).T, 11).tolist())


def read(mounted=False):
    chart, tree = wiring(mounted)
    data = Path(send_line.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    panels = []
    for row in json.loads(data)["panels"]:
        f = row["field"]
        for flat in ([False, True] if f == 0 else [False]):
            fields = [0 if flat else (f if j % 2 == 0 else -3-f) for j in range(9)]
            setup, s = prepare(tree, fields, chart["opening"])
            rates = release(s, chart["layers"], row)
            clock = companion_clock.clock(f, -setup["fields"][-1], bridge=fields[1],
                                           sites=(PATH[1], REF, PATH[2], PATH[3]))
            result = dict(field=f, flat=flat, **setup, **rates, clock=clock,
                          shift=companion_clock.shift(clock))
            if not flat:
                result["bare"] = push.estimate(rates["blank"], rates["charged"])
                result["slopes"] = companion.slopes(rates["right"], result["bare"]["push"])
            else:
                echo = release(s, chart["layers"], row, echo=True)
                echo["bare"] = push.estimate(echo["blank"], echo["charged"])
                echo["slopes"] = companion.slopes(echo["right"], echo["bare"]["push"])
                result["echo"] = echo
            panels.append(result)
    return dict(**chart, launch_sha256=sha256(data).hexdigest(), panels=panels,
                electron_rest_energy=None)


if __name__ == "__main__":
    push.m.cli(read, __file__)
