"""Resolve and measure all subthreshold one-lower-stock lines for triples and quartets."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

from .composite_inertia import GUIDES, SHOTS, TIMES, ramsey
from .independent_composite_check import phase_interval

HERE = Path(__file__).resolve().parent
OUT = HERE / "mixed_cluster_spectra.json"


def matrix(entries, size):
    values, rows, cols = zip(*entries)
    return coo_matrix((values, (rows, cols)), shape=(size, size)).tocsr()


def transitions(length, n):
    # The one lower stock marks the origin of each translation orbit.
    words = list(combinations(range(1, length), n - 1))
    index = {w: i for i, w in enumerate(words)}
    moves = {d: [] for d in (-1, 0, 1)}
    uniform = []
    contiguous = []
    for i, uppers in enumerate(words):
        occupied = {0, *uppers}
        contiguous.append(sum((x + 1) % length not in occupied for x in occupied) == 1)
        diag = 0
        for a in range(length):
            b = (a + 1) % length
            for_a = 2 if a == 0 else int(a in occupied)
            for_b = 2 if b == 0 else int(b in occupied)
            if for_a == for_b:
                continue
            diag += .5 + 8 * ((for_a == 0) != (for_b == 0))
            where = b if a == 0 else a if b == 0 else 0
            shifted = tuple(sorted(((b if x == a else a if x == b else x) - where) % length for x in uppers))
            d = -1 if where == length - 1 else where
            moves[d].append((-.5, i, index[shifted]))
        moves[0].append((diag, i, i))
        for where in occupied:
            upper = tuple(sorted((x - where) % length for x in occupied if x != where))
            uniform.append((i, index[upper], where))
    return tuple(matrix(moves[d], len(words)) for d in (-1, 0, 1)), np.array(uniform), np.array(contiguous)


def lines(matrices, uniform, contiguous, n, k):
    left, centre, right = matrices
    h = centre + np.exp(-1j * k) * left + np.exp(1j * k) * right
    assert np.linalg.norm((h - h.T.conj()).data) < 1e-12
    energies, waves = eigsh(h, k=n, which="SA", v0=np.random.default_rng(198).normal(size=h.shape[0]), tol=1e-13)
    order = np.argsort(energies)
    rows, cols, shifts = uniform.T
    sym = coo_matrix((np.exp(1j * k * shifts) / n, (rows, cols)), shape=h.shape).tocsr()
    results = []
    for j in order:
        e, wave = energies[j], waves[:, j]
        assert np.linalg.norm(h @ wave - e * wave) < 2e-9 and e < 32
        weight = np.linalg.norm(sym @ wave)**2
        assert abs(weight - (1 if j == order[0] else 0)) < 1e-8
        results.append((float(e), float(sum(abs(wave[contiguous])**2))))
    # Removing the n contiguous word orbits leaves >=4 contrast boundaries, hence H>=32.
    assert sum(contiguous) == n
    return results


def full_word_control(length, n):
    """Independent absolute-address calculation. A pair of unlike words is swapped literally."""
    words = []
    for occ in combinations(range(length), n):
        for lower in occ:
            words.append(tuple(2 if i == lower else int(i in occ) for i in range(length)))
    index = {word: j for j, word in enumerate(words)}
    entries = []
    for i, word in enumerate(words):
        diag = 0
        for a in range(length):
            b = (a + 1) % length
            if word[a] == word[b]:
                continue
            diag += .5 + 8 * ((word[a] == 0) != (word[b] == 0))
            changed = list(word)
            changed[a], changed[b] = changed[b], changed[a]
            entries.append((-.5, i, index[tuple(changed)]))
        entries.append((diag, i, i))
    h = matrix(entries, len(words))
    visited = set()
    orbits = []
    for word in words:
        if word in visited:
            continue
        orbit = []
        for _ in range(length):
            visited.add(word)
            orbit.append(index[word])
            word = word[-1:] + word[:-1]
        orbits.append(orbit)
    address = np.asarray(orbits).T
    output = []
    for j in range(length // 2 + 1):
        phase = np.exp(2j * pi * j * np.arange(length) / length) / sqrt(length)
        projector = coo_matrix((np.tile(phase[:,None], (1,len(orbits))).ravel(),
                                (address.ravel(),np.tile(np.arange(len(orbits)),length))),shape=(len(words),len(orbits))).tocsr()
        output.append(np.linalg.eigvalsh((projector.T.conj() @ h @ projector).toarray())[:n])
    return np.array(output)


def run():
    guide_data = json.loads(GUIDES.read_bytes())["two_booked_guides"]
    lengths = [10, *(len(g["guide_coordinates"]) for g in guide_data)]
    assert lengths == [10,18,30]
    rng = np.random.default_rng(202612030547)
    num_series = len(lengths) * 5 * 5  # five mixed bands, one absolute and four relative readings
    error = np.arcsin(sqrt(2)*np.sqrt(2*np.log(2*num_series*len(TIMES)*2/.01)/SHOTS))
    parent = json.loads((HERE / "composite-inertia.json").read_bytes())
    panels=[]
    for length in lengths:
        for n in (3, 4):
            matrices, uniform, contiguous = transitions(length,n)
            k=2*pi/length
            spectrum=np.array([lines(matrices,uniform,contiguous,n,k*j) for j in range(length//2+1)])
            energies=spectrum[:,:,0]
            control=max(abs(energies[0,0] - p['zero_momentum_energy']) for p in parent['panels'] if p['ports']==length and p['stocks']==n and p['weak_sector']=='symmetric')
            assert control<1e-8
            independent=None
            if length==10:
                independent=float(np.max(abs(energies-full_word_control(length,n))))
                assert independent<1e-9
            for i in range(1,n):
                energy=energies[:,i]
                min_j=int(np.argmin(energy))
                # At a band minimum parity-reflected momenta yield the full Brillouin zone.
                read={}
                def wrapped_j(j):
                    j%=length
                    return min(j,length-j)
                centre=energy[min_j]
                samples={}
                abs_est,counts=ramsey(centre/16, rng)
                interval,_=phase_interval(counts,TIMES,SHOTS,error)
                assert 16*interval[0]<=centre<=16*interval[1]
                for offset in (-2,-1,1,2):
                    gap=energy[wrapped_j(min_j+offset)]-centre
                    detected,xy=ramsey(gap, rng)
                    bounds,_=phase_interval(xy,TIMES,SHOTS,error)
                    assert bounds[0]<=gap<=bounds[1]
                    samples[offset]=detected
                    read[offset]={"gap":round(gap,12),"ramsey_estimate":round(detected,12),"clicks":xy}
                curv=(16*(samples[-1]+samples[1])-(samples[-2]+samples[2]))/(12*k*k)
                bound=34*error/(12*k*k*TIMES[-1])
                assert curv>bound
                panels.append({"ports":length,"stocks":n,"mixed_band":i,"charge":-1,"hypercharge":-n/2,"weak_isospin":n/2-1,
                    "minimum_abs_momentum_index":min_j,"gap_at_band_minimum":round(centre,10),
                    "absolute_gap_from_counts":round(16*abs_est,9),"absolute_gap_99_bound":round(16*error/TIMES[-1],10),
                    "absolute_xy_clicks":counts,"contiguous_weight_at_minimum":round(float(spectrum[min_j,i,1]),8),
                    "finite_inertia_joint_99_low_central_high":[round(float(1/x),6) for x in (curv+bound,curv,curv-bound)],
                    "energies_for_abs_momentum_indices":np.round(energy,11).tolist(),"symmetric_zero_control_max_error":round(float(control),12),
                    "ten_port_full_word_max_line_error":None if independent is None else round(independent,12),
                    "relative_quadratures":read})
    return {"scope":"Fresh coherent mode preparations, vacancy comparison and momentum interference on the commissioned one-lower-stock guide, above the supplied vacant reference. No physical rest mass inferred.",
            "geometry":{"lengths":lengths,"intercell_births":[g["birth"] for g in guide_data],"input_sha256":sha256(GUIDES.read_bytes()).hexdigest()},
            "single_quadrature_shots":SHOTS,"relative_exposures":TIMES,"absolute_exposures_divisor":16,
            "joint_99_phase_error":round(float(error),12),"panels":panels}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    result=json.dumps(run(),indent=2,allow_nan=False)
    if args.verify:
        if json.loads(result)!=json.loads(OUT.read_bytes()):
            raise ValueError("Mixed-cluster spectra or simulated detector records changed")
        print("Verified 15 mixed-band panels, full-zone and independent ten-port controls, and 75 phase series.")
    else:
        print(result)
