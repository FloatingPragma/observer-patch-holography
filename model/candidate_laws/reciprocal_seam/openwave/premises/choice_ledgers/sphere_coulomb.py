"""Row 01 seam gain, third computation: own parse, exact Coulomb calibration, two spectator preparations.

From the RER root:
    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/sphere_coulomb.py \
        --archive OBSERVATIONS
OBSERVATIONS is the `observations` folder of release 20261203-electric-seams-v1 (run guide, RUNS.md).

Imports nothing from RER or the Collider. The rules are those of the specification's electric seams:
charges in thirds (0, 1, 1, 1, 0, -3, -3); a strict (double, vacancy) write leaves the double end with the
weak upper or the weak lower with probability 1/2 each; the flux shift is E(a,b) += g (Q(a)' - Q(a)); a
booked full exchange uses the same update for the charge exchanged.

(1) One cell built here from golden-ratio coordinates, with its own port labels.
(2) Level 1 sphere: neighbors.u32, reverse.u8, rows.u8 and electric.i8 parsed here; strict births from the
    primary receipts; field calibrated by an exact solve of L phi = rho (no spanning tree); route to the
    largest-key owner three enrolled seams from the double end. Two spectator preparations: neutral
    spectators, and the archived native initial charges (column 5 of electric.i8). One exterior reference owner
    (farthest from the double end, largest key) balances the sphere in both.
(3) Mixed gains (strict write and booked exchanges with different gains) and a reader that drops the
    operated seam.
Writes sphere-coulomb.json beside this script.
"""
import argparse
from collections import deque
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RELEASE, SEED = "20261203-electric-seams-v1", 2026120113
MANIFEST_SHA = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
INPUTS = ("neighbors.u32", "reverse.u8", "rows.u8", "electric.i8")
Q = {"vac": 0, "col": 1, "up": 0, "low": -3, "dbl": -3}
TERMS = [("up", "low"), ("low", "up")]          # stocks at (double end, vacancy end), probability 1/2 each


def fmt(x):
    x = F(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


class Field:
    def __init__(self):
        self.e = {}

    def get(self, x, y):
        return self.e.get((x, y), F(0))

    def add(self, x, y, d):
        self.e[(x, y)] = self.get(x, y) + d
        self.e[(y, x)] = self.get(y, x) - d

    def cut(self, region, nbr):
        region = set(region)
        return sum((self.get(x, y) for x in region for y in nbr[x] if y not in region), F(0))


_CACHE = {}


def coulomb(nbr, rho):
    key = tuple(rho)
    if key not in _CACHE:
        _CACHE[key] = _coulomb(nbr, rho)
    fld = Field()
    fld.e = dict(_CACHE[key].e)
    return fld


def _coulomb(nbr, rho):
    """Exact solve of L phi = rho with phi[0] = 0; outward flux E(x,y) = phi(x) - phi(y)."""
    n = len(nbr)
    assert sum(rho) == 0
    A = [[F(0)] * (n - 1) + [F(rho[i])] for i in range(1, n)]
    for r, i in enumerate(range(1, n)):
        A[r][i - 1] += len(nbr[i])
        for j in nbr[i]:
            if j:
                A[r][j - 1] -= 1
    m = n - 1
    for c in range(m):
        p = next(r for r in range(c, m) if A[r][c] != 0)
        A[c], A[p] = A[p], A[c]
        inv = 1 / A[c][c]
        A[c] = [v * inv for v in A[c]]
        for r in range(m):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    phi = [F(0)] + [A[r][m] for r in range(m)]
    fld = Field()
    for x in range(n):
        for y in nbr[x]:
            if x < y:
                fld.add(x, y, phi[x] - phi[y])
    return fld


def residuals(fld, nbr, charge):
    out = {}
    for x in range(len(nbr)):
        r = sum((fld.get(x, y) for y in nbr[x]), F(0)) - charge[x]
        if r:
            out[x] = fmt(r / 3)
    return out


def one_cell():
    g = (1 + 5 ** 0.5) / 2
    pts = []
    for s1, s2 in product((1, -1), (1, -1)):
        pts += [(0, s1, s2 * g), (s1, s2 * g, 0), (s2 * g, 0, s1)]
    d2 = lambda p, q: sum((a - b) ** 2 for a, b in zip(p, q))
    edges = [(i, j) for i, j in combinations(range(12), 2) if abs(d2(pts[i], pts[j]) - 4) < 1e-9]
    assert len(edges) == 30
    nbr = {i: sorted({j for e in edges for j in e if i in e} - {i}) for i in range(12)}
    a, b = 0, nbr[0][0]
    comp = next(x for x in nbr[a] if x != b)
    release = next(x for x in nbr[b] if x not in nbr[a] and x != a)
    rows = []
    for gain in (F(1), F(1, 2), F(0), F(2)):
        for left, right in TERMS:
            stock = {x: "vac" for x in range(12)}
            stock[a], stock[release] = "dbl", "up"
            extra = {comp: 3}
            ch = lambda: [Q[stock[x]] + extra.get(x, 0) for x in range(12)]
            fld = Field()
            fld.add(a, comp, F(-3))
            assert not residuals(fld, nbr, ch())
            before = Q[stock[a]]
            stock[a], stock[b] = left, right
            fld.add(a, b, gain * (Q[stock[a]] - before))
            ends = (fmt(fld.cut([a], nbr) / 3), fmt(fld.cut([b], nbr) / 3))
            q_in = Q[stock[release]] - Q[stock[b]]
            stock[b], stock[release] = stock[release], stock[b]
            fld.add(b, release, gain * q_in)
            rows.append({"gain": fmt(gain), "stocks_a_b": [left, right], "endpoint_cuts_e": ends,
                         "release_cut_e": fmt(fld.cut([release], nbr) / 3),
                         "release_enclosed_e": fmt(F(Q[stock[release]], 3)),
                         "residuals_e": residuals(fld, nbr, ch())})
    return {"ports": {"double": a, "vacancy": b, "compensator": comp, "release": release}, "rows": rows}


def load_sphere(observations):
    root = Path(observations) / "level1"
    man = root / "manifest.json"
    if sha256(man.read_bytes()).hexdigest() != MANIFEST_SHA:
        raise ValueError("Level 1 manifest differs from the release")
    files = json.loads(man.read_text())["files"]
    digests = {}
    for name in INPUTS:
        digests[name] = sha256((root / "material" / name).read_bytes()).hexdigest()
        if digests[name] != files[f"level1/material/{name}"]["sha256"]:
            raise ValueError(name)
    nb = np.fromfile(root / "material/neighbors.u32", dtype="<u4").reshape(80, 3)
    rv = np.fromfile(root / "material/reverse.u8", dtype=np.uint8).reshape(80, 3)
    rows = np.fromfile(root / "material/rows.u8", dtype=np.uint8).reshape(80, 48)
    el = np.fromfile(root / "material/electric.i8", dtype=np.int8).reshape(80, 8)
    nbr = {i: [] for i in range(80)}
    births = []
    for i in range(80):
        for s in range(3):
            p, t = int(nb[i, s]), int(rv[i, s])
            if (rows[i, 7] >> s & 1) and (rows[p, 7] >> t & 1):
                nbr[i].append(p)
            status = int(rows[i, 4 + s]) >> 4
            if status == 1 and rows[i, 0] == 2:
                births.append((i, p))
    for i in nbr:
        nbr[i].sort()
    return nbr, births, [int(x) for x in el[:, 5]], digests


def bfs(nbr, start, avoid=()):
    dist, par, q = {start: 0}, {start: None}, deque([start])
    while q:
        x = q.popleft()
        for y in nbr[x]:
            if y not in dist and y not in avoid:
                dist[y], par[y] = dist[x] + 1, x
                q.append(y)
    return dist, par


def sphere_run(nbr, birth, base_charge, ref_owner, g_strict, g_swap, drop_seam_reader=False):
    a, b = birth
    dist, par = bfs(nbr, a, avoid={b})
    stop = max(x for x, d in dist.items() if d == 3)
    route = [stop]
    while route[-1] != a:
        route.append(par[route[-1]])
    route.reverse()
    joint_ends, joint_recv, res_all = {}, {}, []
    for left, right in TERMS:
        charge = list(base_charge)
        charge[a], charge[b] = Q["dbl"], Q["vac"]
        total = sum(charge) - charge[ref_owner]
        charge[ref_owner] = -total                             # one exterior reference balances the sphere
        fld = coulomb(nbr, charge)
        assert not residuals(fld, nbr, charge)
        before = charge[a]
        charge[a], charge[b] = Q[left], Q[right]
        fld.add(a, b, g_strict * (charge[a] - before))
        if drop_seam_reader:
            ends = tuple(fmt((fld.cut([x], nbr) - fld.get(x, y)) / 3) for x, y in ((a, b), (b, a)))
        else:
            ends = (fmt(fld.cut([a], nbr) / 3), fmt(fld.cut([b], nbr) / 3))
        enc_ends = (fmt(F(charge[a], 3)), fmt(F(charge[b], 3)))
        for x, y in zip(route, route[1:]):
            q_in = charge[y] - charge[x]
            charge[x], charge[y] = charge[y], charge[x]
            fld.add(x, y, g_swap * q_in)
        recv = (fmt(fld.cut([a, b], nbr) / 3), fmt(fld.cut([stop], nbr) / 3))
        enc_recv = (fmt(F(charge[a] + charge[b], 3)), fmt(F(charge[stop], 3)))
        key_e, key_r = f"{ends} enclosed {enc_ends}", f"{recv} enclosed {enc_recv}"
        joint_ends[key_e] = fmt(F(joint_ends.get(key_e, 0)) + F(1, 2))
        joint_recv[key_r] = fmt(F(joint_recv.get(key_r, 0)) + F(1, 2))
        res_all.append(residuals(fld, nbr, charge))
    return {"route": route, "endpoint_cuts": joint_ends, "receivers_near_far": joint_recv, "residuals_e": res_all}


def main():
    cli = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    cli.add_argument("--archive", required=True, help="observations folder of the release")
    nbr, births, native, digests = load_sphere(cli.parse_args().archive)
    out = {"schema": "reciprocal-seam.choice-ledgers.sphere-coulomb.v1", "release": RELEASE, "seed": SEED,
           "level1_manifest_sha256": MANIFEST_SHA, "input_sha256": digests,
           "units": "cut and enclosed readings in e", "native_charge_column_of_electric_i8": 5, "route_hops": 3,
           "route_rule": "shortest enrolled path from the double end avoiding the vacancy end to the largest-key owner",
           "one_cell": one_cell(),
           "enrolled_seams": sum(len(v) for v in nbr.values()) // 2, "births": births}
    neutral = [0] * 80                                          # vacancy or weak upper on every spectator
    runs = []
    for birth in births:
        a, b = birth
        far = bfs(nbr, a)[0]
        ref = max((x for x in far if x not in (a, b)), key=lambda x: (far[x], x))
        for prep, base in (("neutral spectators", neutral), ("archived native initial charges", native)):
            for gs, gw in ((F(1), F(1)), (F(1, 2), F(1, 2)), (F(0), F(0)), (F(2), F(2)),
                           (F(1, 2), F(1)), (F(1), F(1, 2))):
                r = sphere_run(nbr, birth, base, ref, gs, gw)
                runs.append({"birth": birth, "preparation": prep, "reference_owner": ref,
                             "gain_strict": fmt(gs), "gain_swap": fmt(gw), **r})
        r = sphere_run(nbr, birth, neutral, ref, F(1), F(1), drop_seam_reader=True)
        runs.append({"birth": birth, "preparation": "neutral spectators", "weakened_reader": "operated seam dropped",
                     "gain_strict": "1", "gain_swap": "1", **r})
    out["sphere_runs"] = runs
    (HERE / "sphere-coulomb.json").write_text(json.dumps(out, indent=1, default=str) + "\n")
    print("one cell ports", out["one_cell"]["ports"])
    for r in out["one_cell"]["rows"]:
        print("  g", r["gain"], r["stocks_a_b"], "ends", r["endpoint_cuts_e"], "release", r["release_cut_e"],
              "(enc", r["release_enclosed_e"] + ")", "G", r["residuals_e"])
    print("enrolled seams", out["enrolled_seams"], "births", births)
    for r in runs:
        tag = r.get("weakened_reader", "")
        print(r["birth"], r["preparation"][:9], "gs", r["gain_strict"], "gw", r["gain_swap"], tag,
              "| ends", r["endpoint_cuts"], "| recv", r["receivers_near_far"])


if __name__ == "__main__":
    main()
