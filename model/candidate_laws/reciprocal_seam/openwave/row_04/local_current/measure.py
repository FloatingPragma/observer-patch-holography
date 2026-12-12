"""Local work measured from signed differences of opening reports."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
import json
import numpy as np
import networkx as nx
from . import capture
from .capture import U, HERE, prior
from ...check_readings import check
from ..equal_visit import acquire

FILE = HERE / "result.json"
RAW = HERE / "front.json"


def twins(level, mounted):
    _, c, A, _, loc, archive = acquire.chart(level, mounted)
    L = (c.T @ c).tocsr().astype(int)
    corners = np.rint(6 * A).astype(int)
    assert np.array_equal(A, corners / 6)
    assert np.all(L.diagonal() <= corners) and np.all(L.diagonal() > 0)
    assert nx.is_connected(nx.from_scipy_sparse_array(L))
    links = []
    for i in range(len(A)):
        near = L.getrow(i)
        links.append(
            {int(k): int(-v) for k, v in zip(near.indices, near.data) if k != i}
        )
    candidates = 0
    hits = []
    for i, col in enumerate(links):
        for j in set(col).union(*(links[k].keys() for k in col)):
            if j >= i:
                continue
            candidates += 1
            if all(
                links[j].get(k, 0) * corners[i] == col.get(k, 0) * corners[j]
                for k in (set(links[j]) | set(col)) - {i, j}
            ):
                hits.append([i, j])
    return dict(
        level=level,
        archive_sha256=archive,
        manifest_sha256=acquire.PINS[level - 1],
        pairs=len(A) * (len(A) - 1) // 2,
        near=candidates,
        hits=hits,
        births=len(loc),
    )


def launch(c, A, idx):
    C = c.toarray().astype(int)
    assert np.all((C != 0).sum(axis=1) % 2 == 0)
    assert np.array_equal(C, c.toarray()) and not np.any(C.sum(axis=1))
    F = np.rint(A * 6).astype(int)
    assert np.all(abs(C).sum(axis=0) <= F)
    D = nx.from_numpy_array(np.abs(C.T @ C))
    width = nx.diameter(D)
    incident = [list(map(int, np.flatnonzero(r))) for r in C]
    start = [incident[i] for i in idx]
    assert all(len(a) == 2 for a in start)
    distances = [
        [
            nx.multi_source_dijkstra_path_length(D, a, weight=None)[j]
            for j in range(len(A))
        ]
        for a in start
    ]
    return C, F, width, incident, start, distances


def pulse(C, F, idx, width, incident):
    records = []
    E = np.eye(len(C), dtype=int)[:, idx] * Q(1)
    B = np.zeros((len(F), 3), int) * Q(1)
    weights = np.array([Q(int(a), 6) for a in F])[:, None]
    for n in range(2 * width + 3):
        newB = B - (C.T @ E) / (3 * weights)
        newE = E + (C @ newB) / 3
        flow = (E + newE) * (abs(C) @ newB) / 6
        energy = (abs(C).T @ (E * E)) / 2 + weights * B * newB
        diffE = newE - E
        diffB = newB - B
        variation = (abs(C).T @ (diffE**2)) / 2 + weights * diffB * (
            diffB - (C.T @ diffE) / (3 * weights)
        )
        assert (energy >= 0).all() and (variation >= 0).all()
        assert (energy.sum(axis=0) == 1).all()
        assert not any(any(E[i]) for i, x in enumerate(incident) if not x)
        if records:
            rec = records[-1]
            assert (rec["energy"] - C.T @ rec["flow"] == energy).all()
            assert (variation.sum(axis=0) == rec["variation"].sum(axis=0)).all()
        records.append(dict(E=E, B=B, flow=flow, energy=energy, variation=variation))
        E, B = newE, newB
    words = list(product(range(2), repeat=3))
    for r in records:
        E, B = r["E"], r["B"]
        gram = E.T @ E + B.T @ (weights * B - C.T @ E / 3)
        assert (gram + gram.T == 2 * np.eye(3, dtype=int)).all()
        arms = E @ np.array(words).T
        assert (arms @ (2 * np.array(words) - 1) / 4 == E).all()
    return records


def exact_front(C, F, start, idx, distances, width, records, t):
    def flat(a):
        return [[str(x) for x in row] for row in a]

    raw = dict(
        seams=[list(u) for u in t.seams],
        corners=F.tolist(),
        incidence=[[int(j), int(i), int(C[j, i])] for j, i in zip(*np.nonzero(C))],
        idx=idx,
        electric=[flat(r["E"]) for r in records],
    )
    first = []
    for i in range(3):
        arrived = []
        for j, dist in enumerate(distances[i]):
            n = next((k for k, r in enumerate(records) if r["energy"][j, i]), -1)
            assert n == -1 or n >= dist
            arrived.append(n)
        balls = []
        for radius in range(max(distances[i])):
            region = np.array(distances[i]) <= radius
            boundary = C[:, region].sum(axis=1)
            balance = Q(0)
            history = []
            for rec in records:
                assert balance == sum(rec["energy"][~region, i])
                history.append(round(balance * U))
                balance += boundary @ rec["flow"][:, i]
            balls.append(history)
        first.append(
            dict(
                start=start[i],
                distance=distances[i],
                arrived=arrived,
                variation=str(records[0]["variation"][:, i].sum()),
                outside=balls,
            )
        )
    return raw, dict(width=width, counts=len(records), sources=first)


def later(C, F, idx, start, records, d):
    # Closed form of the first-order rotation. Propagate only the three
    # signed responses, independent of any initial location reports.
    area = F / 6
    H = C / np.sqrt(area)
    w, v = np.linalg.eigh(H.T @ H)
    assert abs(w[0]) < 1e-12 and min(w[1:]) > 1
    w, v = w[1:], v[:, 1:]
    theta = np.arccos(1 - w / 18)
    u = H @ v / np.sqrt(w)
    p = u[idx].T
    init = np.eye(len(C))[:, idx]
    stationary = init - u @ p

    def field(n):
        q = np.cos((n + 0.5) * theta) / np.cos(0.5 * theta)
        e = stationary + u @ (q[:, None] * p)
        b = (
            -(v @ ((np.sin(n * theta) / np.cos(0.5 * theta))[:, None] * p))
            / np.sqrt(area)[:, None]
        )
        return e, b

    for n, z in enumerate(records):
        e, b = field(n)
        for key, k in zip(("E", "B"), (e, b)):
            assert np.max(abs(k - z[key].astype(float))) < 1e-11
    ans = []
    for row in d["refined"]:
        i, j, k = row["positions"]
        n = row["selected"]["age"]
        e, b = field(n)
        en, bn = field(n + 1)
        val = abs(C).T @ (e * e) / 2 + (b * bn) * area[:, None]
        current = (en + e) * (abs(C) @ bn) / 6
        assert abs(val.sum(axis=0) - 1).max() < 1e-9
        assert np.max(abs(bn - b + (C.T @ e) / (3 * area[:, None]))) < 1e-9
        for a, m in ((i, j), (j, i)):
            r = start[m]
            hit = next(age for age, z in enumerate(records) if z["E"][idx[m], a])
            vread = (e + field(n - 1)[0]) / 2
            # A stationary comparison passes the total energy test too.
            ans.append(
                dict(
                    positions=[a, m],
                    age=n,
                    first=hit,
                    first_value=str(records[hit]["E"][idx[m], a]),
                    initial=round(U * float(records[0]["energy"][r, a].sum())),
                    share=round(U * float(val[r, a].sum())),
                    outward=round(U * float(C[:, r].sum(axis=1) @ current[:, a])),
                    voltage=round(U * float(vread[idx[m], a])),
                    dc=round(U * float(stationary[idx[m], a])),
                    field_work=round(U * float(0.5 * stationary[idx[a], a])),
                )
            )
    return ans


def run(mounted=False, write=False):
    t, c, A, _, sites, archive = acquire.chart(1, mounted)
    inp = prior.HERE / "native.json"
    d = json.loads(inp.read_bytes())
    assert archive == d["archive_sha256"] and list(sites.values()) == [1, 1, 1]
    idx = [t.seams.index(x) for x in sites]
    C, F, width, incident, start, distances = launch(c, A, idx)
    records = pulse(C, F, idx, width, incident)
    raw, front = exact_front(C, F, start, idx, distances, width, records, t)
    if write:
        RAW.write_text(json.dumps(raw, separators=(",", ":")) + "\n")
    assert raw == json.loads(RAW.read_bytes())
    compact = capture.compact(mounted)
    compact["trials"] = capture.trials(compact["contacts"])
    compact["work"] = capture.edge_work()
    return dict(
        release=d["release"],
        manifest_sha256=d["manifest_sha256"],
        archive_sha256=archive,
        prior_sha256=acquire.digest(prior.FILE),
        native_sha256=acquire.digest(inp),
        front_sha256=acquire.digest(RAW),
        design_sha256=acquire.digest(HERE / "DESIGN.md"),
        unit=U,
        front=front,
        late=later(C, F, idx, start, records, d),
        charts=[twins(i, mounted) for i in range(1, 5)],
        compact=compact,
    )


TOL = {k: 20 for k in ("share", "outward", "voltage", "dc", "field_work")}
TOL.update({k: 1 for k in ("plain", "corrected", "bare")})
if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    record = run(args.mounted, args.write)
    if args.write:
        FILE.write_text(json.dumps(record, indent=2) + "\n")
    check(record, json.loads(FILE.read_bytes()), TOL)
    for z in record["late"]:
        print(z)
    print(record["compact"]["trials"])
