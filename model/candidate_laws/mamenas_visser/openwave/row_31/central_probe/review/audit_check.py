"""Cross-review of the archived observer records, using no producer imports.

Run with the repository Python. All operations are local and read-only.
"""
import argparse
import json
from collections import deque
from math import atan, cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.optimize import linear_sum_assignment
from scipy.sparse.csgraph import shortest_path


STUDY = Path(__file__).resolve().parents[1]
CARRIERS = next(p for p in STUDY.parents if (p / "model/executable_model/carriers").is_dir()) / "model/executable_model/carriers"
PHI = (1 + sqrt(5)) / 2


def observed_angle(contrast):
    # Internal icosahedral seam: |u+v|=|u×v|=2φ and these axes are orthogonal.
    return pi * PHI * contrast * sqrt(4 + contrast * contrast) / 20


def nominal_axis_leakage(contrast):
    # Overlap of the nominal and posted rotation axes. The circular level has
    # two transverse components and the axial level has one longitudinal one.
    d = cos(atan(contrast/2)-atan(sqrt(2)/2))
    phase = observed_angle(contrast)
    blank = cos(phase)+(1-cos(phase))*d**2
    mark = cos(phase)+(1-cos(phase))*(1-d**2)/2-1j*sin(phase)*d
    return 1-abs(blank)**2, 1-abs(mark)**2


def close(left, right, atol=4e-11):
    np.testing.assert_allclose(left, right, atol=atol, rtol=0)


def match_poles(left, right):
    cost = abs(np.asarray(left)[:, None] - right)
    assert cost.shape[0] == cost.shape[1]
    rows, cols = linear_sum_assignment(cost)
    error = max(cost[rows, cols], default=0.)
    assert error < 2e-8, error
    return error


def board(cells):
    # CELL.npz uses an isomorphic historical labelling. The federation's first
    # intact cell has the explicit (0,1),(0,5),... numbering used by the law.
    name = {1: "FEDERATION_LEVEL0", 20: "FEDERATION_LEVEL0", 80: "FEDERATION_LEVEL1", 320: "FEDERATION_LEVEL2"}[cells]
    with np.load(CARRIERS / f"{name}.npz") as saved:
        edges = saved["edges"]
    if cells == 1:
        edges = edges[np.max(edges,axis=1)<12]
        assert len(edges) == 30
    left, right = edges.T
    length = 12 * cells
    rows, cols = np.r_[left, right], np.r_[right, left]
    adj = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(length, length))
    adj.sort_indices()
    parent = {0: None}
    queue = deque([0])
    depth = {0: 0}
    while queue:
        u = queue.popleft()
        for v in adj.indices[adj.indptr[u]:adj.indptr[u+1]]:
            if v not in parent:
                queue.append(v)
                parent[v] = u
                depth[v] = depth[u]+1
    farthest = max(depth.values())
    end = min(p for p in depth if depth[p] == farthest)
    path = []
    while end is not None:
        path.append(int(end))
        end = parent[end]
    return adj, path[::-1]


def site_projectors(n):
    eye = np.eye(n)
    local = []
    for parity in (0, 1):
        for i in range(parity, n-1, 2):
            odd = (eye[i]-eye[i+1]) / sqrt(2)
            local.append(eye-np.outer(odd, odd))
    product = eye
    for projection in local:
        product = projection @ product
    return local, product


def poles(matrix):
    vals = np.linalg.eigvals(matrix)
    return vals[abs(vals) > 1e-10]


def frequencies(counts, expected, width):
    count = np.array(counts, float)
    total = sum(count)
    actual = count/total
    assert min(count) >= 0
    assert min(expected) >= -1e-13
    assert max(abs(actual-expected)) < width
    return max(abs(actual-expected))


def principal(arch, cells, route):
    local, host = site_projectors(len(route)-1)
    assert route == arch["paths"][str(cells)] and route[1] == 1
    errors = []
    for lab in arch["labs"].values():
        row = lab["boards"][str(cells)]
        shots = arch["shots_per_bank"]
        cross = (lab["source_AB"][0] - lab["source_AB"][1]) / shots
        s = sqrt(min(2, 2-2*cross))
        close(s, lab["setting"])
        g = np.exp(-1j*observed_angle(s))
        close(g, complex(*lab["parked_phase_at_first_and_next_radius"][0]))
        z = complex(*[(lab["spin_return"][axis][0]-lab["spin_return"][axis][1])/shots for axis in ("X", "Y")])
        z /= abs(z)
        factor = np.ones(len(host), complex)
        factor[0] = g
        op = host * factor
        active = poles(op)
        match_poles(active, [complex(*p["complex"]) for p in row["sharp"]["active_poles"]])
        peak = g*g/(2*g-1)
        close(peak, complex(*row["sharp"]["ray_pole"]))
        for j, (target, gap) in row["held_phase_test"]["targets_and_nearest_pole_separations"].items():
            close(target, min(np.angle(active))/int(j)**2)
            close(gap, min(abs(np.angle(active)-target)))
        initial = np.zeros(len(host), complex)
        initial[0] = 1
        ratio = 1/(2*z-1)
        envelope = np.array([1, *[z*ratio**((k+1)//2) for k in range(1,len(host))]])
        envelope /= np.linalg.norm(envelope)
        for label, launch in (("local_impulse", initial), ("calibrated_envelope", envelope)):
            v = launch.copy()
            rejects = []
            for time in range(4):
                data = row["records"][label][str(time)]
                admit = float(np.vdot(v,v).real)
                cross_return = np.vdot(launch,v)
                close(cross_return, complex(*data["theory"]["contrast"]))
                close(rejects, data["theory"]["first_minus_mark_arm"])
                probs = np.r_[abs(v)**2, rejects]
                close(sum(probs),1)
                errors.append(frequencies(data["terminal_address_then_first_refusal_counts"],probs,.003))
                for axis, x in (("X",cross_return.real),("Y",cross_return.imag)):
                    succ = (1+abs(cross_return)**2)/2
                    expect = np.array([(succ+x)/2,(succ-x)/2,(admit-abs(cross_return)**2)/2,(1-admit)/2])
                    close(expect,data["theory"][axis])
                    errors.append(frequencies(data["path_counts_plus_minus_other_first_refusal"][axis],expect,.003))
                v *= factor
                for pr in local:
                    u = pr @ v
                    rejects.append(np.linalg.norm(v-u)**2)
                    v = u
    assert max(abs(np.angle(poles(host)))) < 1e-9
    return max(errors)


def direct_age(adj, ages, menu):
    # Iterate every original global offer for every port, without thinning,
    # sparse Poisson solves, Chebyshev expansions, or a stationary substitution.
    n = adj.shape[0]
    lap = sparse.diags(adj.sum(axis=1).A1) - adj
    transport = (sparse.eye(n)-lap/(2*menu)).tocsr()
    state = np.zeros(n)
    state[0] = 1
    total = np.zeros(n)
    for _ in range(ages):
        total += state
        state = transport @ state
    close(sum(total)/ages,1,6e-10)
    return total/ages


def branched(records, adj):
    dist = shortest_path(adj, indices=[0,1],unweighted=True)
    for radius, row in records.items():
        ids = np.flatnonzero((dist[0] == dist[1]+1) & (dist[0] <= int(radius)))
        assert ids.tolist() == row["ports"]
        adjacency = adj[ids,:][:,ids].toarray()
        edges = int(np.sum(adjacency)/2)
        assert edges == row["host_edges"]
        step = np.eye(len(ids))-(np.diag(adjacency.sum(axis=1))-adjacency)/(2*edges)
        op = np.linalg.matrix_power(step,edges).astype(complex)
        op[:,np.argmax(ids == 1)] *= np.exp(-1j*observed_angle(sqrt(2)))
        vals = poles(op)
        archived = [mag*np.exp(1j*phase) for phase,mag,*_ in row["pole_phase_radius_rootmass_ipr"]]
        match_poles(vals, archived)


def matching_menu_size(adj):
    if adj.shape[0]==12:
        return adj.nnz//2
    colors=[]
    upper=sparse.triu(adj,format="coo")
    for i,j in sorted(zip(upper.row,upper.col)):
        for used in colors:
            if i not in used and j not in used:
                used.update((i,j))
                break
        else:
            colors.append({i,j})
    return len(colors)


def distributed(row, adj, route, menu):
    h = direct_age(adj,row["age"],menu)
    assert menu == row["offered_menu_size"]
    sites = route[1:]
    n = len(sites)
    _,host = site_projectors(n)
    g = np.exp(-1j*observed_angle(sqrt(2)))
    profile = h[sites]
    close(profile,row["tag_probability"])
    volts = (profile-1/adj.shape[0])*row["age"]/(2*menu)
    close(volts,row["green_voltage"])
    errors = []
    for key, occupancy in (("source", profile),("uniform", np.full(n,1/adj.shape[0]))):
        factor = 1+occupancy*(g-1)/2
        info = row["exposures"][key]
        close(factor,[complex(*z) for z in info["parked_factors"]])
        vals = poles(host*factor)
        match_poles(vals,[mag*np.exp(1j*phase) for phase,mag,*_ in info["poles_phase_radius_firstsite_ipr"]])
        if key == "source":
            vals=vals[np.argsort(np.angle(vals))]
            rel=np.angle(vals)-np.angle(1+(g-1)/(2*adj.shape[0]))
            half=2*np.arcsin(np.minimum(1.,(1-abs(vals))/(2*np.sqrt(abs(vals)))))
            close([min(rel),half[np.argmin(rel)]],row["deepest_offset_and_own_half_power_width"])
            assert list(np.flatnonzero(-rel>half)) == row["source_poles_whose_attractive_offset_exceeds_own_half_power_width"]
        release = np.eye(n)[:,0]
        amplitude = release.copy()
        density = np.outer(release,release)
        classical = np.outer(factor,factor.conj())
        np.fill_diagonal(classical,1)
        for tick in range(1,7):
            amplitude = host@(amplitude*factor)
            density = host@(density*classical)@host.T
            for lab in row["lab"].values():
                if tick not in (1,3,6):
                    continue
                d = lab["mobile_impulse"][key][str(tick)]
                close(complex(*d["signed_return"]),amplitude[0])
                close(d["terminal_mark_probability"],np.trace(density).real)
                probs = np.r_[density.diagonal().real,1.-np.trace(density).real]
                errors.append(frequencies(d["positions_then_refusal"],probs,.003))
                for axis,x in (("X",amplitude[0].real),("Y",amplitude[0].imag)):
                    succ = (1+density[0,0].real)/2
                    expected = np.array([(succ+x)/2,(succ-x)/2,(np.trace(density).real-density[0,0].real)/2,probs[-1]/2])
                    errors.append(frequencies(d["XY_plus_minus_wrong_address_refusal"][axis],expected,.003))
        for lab in row["lab"].values():
            yplus = np.array(lab["parked_Yplus_by_source"][key])/lab["shots_per_bank"]
            assert max(abs(yplus-(1+factor.imag)/2)) < .00005
            assert max(abs(np.asarray(lab["inferred_voltages"])-volts)-lab["simultaneous_99pct_halfwidths"]) < 0
    return max(errors)


def field_readout(field, uniform_source):
    for lab in field["320"]["distributed_field"]["lab"].values():
        trials = lab["mobile_shots_per_bank"]
        readings = []
        for setting in ("source","uniform"):
            plus,minus,*_ = lab["mobile_impulse"][setting]["1"]["XY_plus_minus_wrong_address_refusal"]["Y"]
            readings.append((plus-minus)/trials)
        difference = readings[0]-readings[1]
        radius = 2*sqrt(2*log(2*2048/.01)/trials)
        if uniform_source and not (difference-radius <= 0 <= difference+radius):
            raise SystemExit(f"Uniform-source replacement rejected: signed Y difference {difference:.8f} ± {radius:.8f}.")
        assert difference+radius < 0


def main(uniform_source=False):
    data = json.loads((STUDY/"results.json").read_text())
    field = json.loads((STUDY/"field_records.json").read_text())
    field_readout(field,uniform_source)
    for cells in (1,20,80,320):
        incidence, route = board(cells)
        p = principal(data,cells,route)
        row = field[str(cells)]
        branched(row["branched_contact"],incidence)
        f = distributed(row["distributed_field"],incidence,route,matching_menu_size(incidence))
        s = f if cells == 1 else distributed(row["serial_schedule_control"],incidence,route,incidence.nnz//2)
        print(f"{cells:3d} cells, {len(route)-1:2d} host ports; maximum direct frequency errors {p:.6f}, {f:.6f}, {s:.6f}")
    sharp = np.exp(-1j*observed_angle(sqrt(2)))
    raw = (1+sharp)/2
    close(abs(1/(2*raw-1)),1)
    parked = 1 + 0j
    close(abs(1/(2*parked-1)),1)
    tail = 1/(2*sharp-1)
    print(f"Active tail |r|={abs(tail):.12f}, principal phase {np.angle(sharp**2*tail):.12f}; fair and parked tails have modulus one.")
    b,m = nominal_axis_leakage(data["labs"]["312389"]["setting"])
    print(f"Fixed nominal axes under lab 312389 have blank/mark leakage {b:.9g}, {m:.9g}.")


if __name__ == "__main__":
    opts=argparse.ArgumentParser(description=__doc__)
    opts.add_argument("--uniform-source",action="store_true",help="challenge moving Y difference with a uniform tag source")
    main(opts.parse_args().uniform_source)
