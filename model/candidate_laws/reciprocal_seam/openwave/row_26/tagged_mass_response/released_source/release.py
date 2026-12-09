"""Check stationary preparation, support work and free release on the 52--40 source."""

import argparse
from hashlib import sha256
import json
import math
from itertools import permutations, product
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.linalg import expm


HERE = Path(__file__).resolve().parent
from .. import rim_optics as rim
from .stationary import closed_source


def acquire(run):
    raw = (run / "manifest.json").read_bytes()
    if sha256(raw).hexdigest() != rim.MANIFEST:
        raise ValueError("Archive manifest does not match the registered Level 202 release")
    def mapped(name, dtype, width):
        return np.memmap(run/"material"/name, dtype=dtype, mode="r").reshape(-1, width)
    neighbours = mapped("neighbors.u32", "<u4", 3)
    reverse = mapped("reverse.u8", "u1", 3)
    readings = mapped("electric.i8", "i1", 8)
    words = mapped("rows.u8", "u1", 48)
    owners = mapped("keys.u64", "<u8", 1)
    scope = set(rim.SOURCE)
    for _ in range(2):
        scope |= {int(v) for u in scope for j, v in enumerate(neighbours[u]) if words[u,4+j]>>4 != 3}
    return {str(u):dict(owner=int(owners[u,0]),neighbours=neighbours[u].tolist(),
                        reverse=reverse[u].tolist(),ports=words[u,4:7].tolist(),
                        load=int(words[u,1]),charge=int(readings[u,6]),flux=readings[u,:3].tolist())
            for u in sorted(scope)}


def archive(run):
    pin = json.loads((HERE/"source.json").read_bytes())
    assert (pin["release"],pin["run"],pin["manifest_sha256"],pin["component"]) == (
        rim.RELEASE,rim.RUN,rim.MANIFEST,79044077650042)
    if run is not None and acquire(run) != pin["rows"]:
        raise ValueError("Checked-in source readings differ from the mounted release")
    rows = {int(k):v for k,v in pin["rows"].items()}
    assert [rows[u]["owner"] for u in rim.SOURCE] == [1359216692,1359216680]
    def adjacent(u):
        for j,v in enumerate(rows[u]["neighbours"]):
            if rows[u]["ports"][j]>>4 == 3:
                continue
            k = rows[u]["reverse"][j]
            assert (rows[v]["neighbours"][k], rows[v]["reverse"][k]) == (u,j)
            assert rows[v]["ports"][k]>>4 != 3 and rows[u]["flux"][j] == -rows[v]["flux"][k]
            yield v, rows[u]["flux"][j]
    nodes = [*rim.SOURCE]
    edges = [rim.SOURCE]
    for u in rim.SOURCE:
        for v, f in adjacent(u):
            if v in rim.SOURCE:
                assert f == (3 if u == 52 else -3)
                continue
            assert f == 0 and (rows[v]["load"],rows[v]["charge"]) == (1,1)
            nodes.append(v)
            edges.append((u,v))
    assert len(set(nodes)) == 6
    assert [(rows[u]["load"],rows[u]["charge"]) for u in rim.SOURCE] == [(1,0),(1,-3)]
    cut = [(u,v,rows[v]["load"],rows[v]["charge"],f) for u in nodes[2:]
           for v,f in adjacent(u) if v not in nodes]
    assert len(cut) == 6
    return nodes, [(nodes.index(u),nodes.index(v)) for u,v in edges], cut

def swap(word, edge, k):
    stocks, flux = word
    a,b = edge
    t = rim.swap_term(stocks[a], stocks[b], flux[k])
    labels, fields = list(stocks), list(flux)
    labels[a],labels[b],fields[k] = t.left,t.right,t.flux
    return tuple(labels),tuple(fields)


def openings(colors, edges):
    initial = ((4,5,*colors), (3,0,0,0,0))
    return initial,swap(initial,edges[0],0)


def short_blocks(edges):
    # A boundary exit is seen as a weak stock deposited at a named colour site.
    # Orthogonality and the whole class of unmodified colour completions are checked.
    for colors in product((1,2,3), repeat=4):
        pair = openings(colors,edges)
        escaped = [swap(w,edges[k],k) for w in pair for k in range(1,5)]
        assert len(set(escaped)) == 8 and set(escaped).isdisjoint(pair)
        assert all(swap(w,edges[0],0) not in escaped for w in escaped)
        assert all([w[1][0] for w in escaped[4*j:4*j+4]] == [pair[j][1][0]]*4
                   for j in range(2))
    return len(set(escaped))


def chamber(edges):
    # A declared colour-1 completion of the four charge-+1 single neighbours.
    # On a tree the endpoint charge changes fix every seam flux.
    first,second = openings([1]*4, edges)
    words = [first]
    index = {first: 0}
    for w in words:
        for k,e in enumerate(edges):
            moved = swap(w,e,k)
            if moved not in index:
                index[moved] = len(words)
                words.append(moved)
    assert len(words) == 30 and len({w[0] for w in words}) == len(words)
    assert {w[0] for w in words} == set(permutations(first[0]))
    h = []
    swaps = []
    for k,e in enumerate(edges):
        permutation = sp.zeros(len(words))
        electric = sp.zeros(len(words))
        for j,w in enumerate(words):
            permutation[index[swap(w,e,k)],j] = 1
            electric[j,j] = sp.Rational(w[1][k]**2,18)
        assert permutation == permutation.T and permutation**2 == sp.eye(len(words))
        swaps.append(permutation)
        h.append((sp.eye(len(words))-permutation)/2+electric)
    selected = [index[first],index[second]]
    return words, h, swaps, selected


def run(run_directory=None):
    nodes,edges,cut = archive(run_directory)
    exits = short_blocks(edges)
    words, terms, swaps, base = chamber(edges)
    h = sum(terms,sp.zeros(len(words)))
    source = terms[0]
    spectator = h - source
    ident = sp.eye(2)
    x, z = sp.Matrix([[0,1],[1,0]]),sp.diag(1,-1)
    a = source.extract(base,base)
    assert a == 3*ident/4 - x/2 + z/4
    assert spectator.extract(base,base) == 2*ident
    outside = [i for i in range(len(words)) if i not in base]
    k = h.extract(outside,base)
    assert k.T*k == ident
    dd = (h*source*h - (h*h*source + source*h*h)/2).extract(base,base)
    assert dd == x/2
    # Each of the four side shutters controls an orthogonal exit.
    for mask in product((0,1), repeat=4):
        opened = source + sum((m*t for m,t in zip(mask,terms[1:])),sp.zeros(len(words)))
        km = opened.extract(outside,base)
        assert km.T*km == sum(mask)*ident/4
    # Native dephasing of the two sharp openings gives this pair of static ensembles.
    states = {"dephased_A":ident/2+(z-2*x)/10, "dephased_B":ident/2-(z-2*x)/10,
              "exchange_even":(ident+x)/2, "exchange_odd":(ident-x)/2}
    s = 1/4
    unitary = expm(-1j*s*np.array(h, dtype=float))
    energy = np.array(source,dtype=float)
    # The native inward seam energy is measured by its electric pointer and odd exchange.
    # Confirm the finite-time output with an independent Taylor polynomial and norm tail.
    ell = max(sum(abs(v) for v in row) for row in h.tolist())
    degree = 24
    term = np.eye(len(words), dtype=complex)
    approx = term.copy()
    for n in range(1,degree+1):
        term = term @ (-1j*np.array(h,dtype=float)*s/n)
        approx += term
    tail = (float(ell)*s)**(degree+1)/math.factorial(degree+1)
    assert tail < 1e-12 and np.linalg.norm(approx-unitary,2) < tail+5e-14
    records = {}
    for name,rho in states.items():
        book = (rho*a).trace()
        coef = (rho*dd).trace()
        if name.startswith("dephased"):
            assert a*rho == rho*a
        full = np.zeros((len(words),len(words)), complex)
        full[np.ix_(base,base)] = np.array(rho, dtype=float)
        after = unitary @ full @ unitary.conj().T
        read = (energy @ after).trace().real
        leak = after.diagonal()[outside].sum().real
        assert np.allclose(np.trace(after @ np.array(h,dtype=float)),float(book+2))
        # Shuttered control at the same exposure, with the source contact still active.
        closed_u = expm(-1j*s*np.array(source,dtype=float))
        kept = closed_u @ full @ closed_u.conj().T
        assert abs((energy @ kept).trace().real-float(book)) < 1e-13
        assert abs(kept.diagonal()[outside].sum()) < 1e-13
        records[name] = dict(initial_energy=str(book), signed_quadratic_coefficient=str(coef),
                             remaining_seam_energy=round(read,9), escaped_probability=round(leak,9),
                             transferred_energy=round(float(book)-read,9))
    assert records["dephased_A"]["initial_energy"] == "1"
    assert records["dephased_B"]["initial_energy"] == "1/2"
    assert records["dephased_A"]["signed_quadratic_coefficient"] == "-1/5"
    assert records["dephased_B"]["signed_quadratic_coefficient"] == "1/5"
    return dict(release=rim.RELEASE, run=rim.RUN, manifest_sha256=rim.MANIFEST,
                owners_in_local_order=nodes, bonds=[[nodes[u],nodes[v]] for u,v in edges],
                one_step_color_completions=81, distinct_boundary_records=exits,
                source_work_with_all_side_contacts_parked="minus 2 contact units in every arm",
                full_release_quadratic_escape="1 for every density on the two original openings",
                finite_colour_completion=[1]*4, finite_contact_action=s, finite_time_results=records,
                stationary_six_owners=closed_source(words,h,base,nodes,cut))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify",action="store_true")
    cli.add_argument("--run", type=Path, help="reacquire the twelve rows from the mounted run directory")
    opt = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable Python assertions for exact checks")
    payload = json.dumps(run(opt.run),indent=2,sort_keys=True)+"\n"
    file = HERE/"result.json"
    if opt.verify:
        assert file.read_text() == payload
        print("52--40 static preparation, four support controls and released work verified")
    else:
        file.write_text(payload)
