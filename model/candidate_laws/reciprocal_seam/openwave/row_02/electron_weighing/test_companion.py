"""Independent complete-word, pulse, phase and confidence checks for the companion."""

from fractions import Fraction as F
import json
from math import asin, atan2, ceil, cos, floor, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing import companion


HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/name).read_bytes())


def test_complete_neutral_custody_and_field_words():
    native, saved = read("native.json"), read("companion.json")
    route = saved["route"]
    sites, edges = native["sites"], native["edges"]
    target, ref = native["target_ring"], native["reference_ring"]
    stocks = native["connector"]["home"]["stocks"].copy()
    electric = list(map(F, native["connector"]["home"]["field"]))
    expected = [(ref[1],ref[0]), (target[0],ref[0]), (ref[0],ref[1]), (ref[1],ref[2])]
    assert [row["owners"] for row in route["setup"]] == list(map(list,expected))
    assert saved["sites"] == sites and saved["edges"] == edges
    assert saved["birth_rank"] == 49 and saved["birth_owners"] == native["birth"]["owners"]
    assert route["lower_spectator"] == ref[2]
    Q = (0,1,1,1,0,-3,-3)

    def verify_step(row):
        a,b = row["owners"]
        i,j = map(sites.index,(a,b))
        edge = edges.index(sorted((a,b)))
        orientation = 1 if a<b else -1
        before = orientation*electric[edge]
        change = Q[stocks[j]]-Q[stocks[i]]
        assert row["before"] == [stocks[i],stocks[j]]
        stocks[i], stocks[j] = stocks[j],stocks[i]
        electric[edge] += orientation*change
        after = orientation*electric[edge]
        assert row["after"] == [stocks[i],stocks[j]]
        assert row["amplitude_halves"] == 2 and list(map(F,row["outward_thirds"])) == [before,after]
        assert F(row["field_work_c4"]) == (after**2-before**2)/36
        residual = dict.fromkeys(sites, F(0))
        for (u,v),f in zip(edges,electric,strict=True):
            residual[u] += f
            residual[v] -= f
        assert [residual[u] for u in sites] == [Q[s] for s in stocks]

    def match(word):
        assert stocks == word["stocks"] and electric == list(map(F,word["field"]))
        assert [stocks.count(i) for i in range(7)] == [27,3,0,0,1,1,0]

    for row in route["setup"]:
        verify_step(row)
    assert sum(F(row["field_work_c4"]) for row in route["setup"]) == F(route["setup_field_work_c4"]) == F(1,4)
    assert route["max_gauss_residual_thirds"] == 0
    home, reserve = route["home"],route["reserve"]
    match(home)
    verify_step(route["outward"])
    match(reserve)
    verify_step(route["inward"])
    match(home)
    copies = set()
    for j,row in enumerate(route["complete_circuit"]):
        assert row["owners"] == [target[j],target[(j+1)%10]]
        copies.add(tuple(stocks))
        verify_step(row)
        assert electric == list(map(F,home["field"])) and row["before"] == [4,0]
    assert len(copies) == 10 and home["field"] == reserve["field"]
    match(home)


def test_partial_dressed_gates_uniform_line_and_alternating_control():
    receipt, native = read("companion.json"), read("native.json")
    target = native["target_ring"]
    # Ten target stock words and one parked reference word. Spectator phases
    # are common. The same field word occurs on every basis vector.
    iden = np.eye(11)
    upper = np.diag([1]*10+[0])
    hamiltonian = np.zeros((11,11))
    rotation = iden.astype(complex)
    load_gain = receipt["load_contrast_gain"]
    for j in range(10):
        k = (j+1)%10
        swap = iden.copy()
        swap[[j,k]] = swap[[k,j]]
        unequal = np.diag([int(i in (j,k)) for i in range(11)])
        hamiltonian += (iden-swap)/2 + load_gain*unequal
        if j == 9:
            continue
        pulse = receipt["uniform_preparation"][j]
        assert pulse["owners"] == [target[j],target[k]]
        alpha = np.arccos(sqrt(F(pulse["retained_probability"])))
        # Two calibrated stock phases and the conditional common phase turn
        # the physical e^(-i alpha(I-S)) into a real positive split.
        pre, post = iden.astype(complex), iden.astype(complex)
        pre[k,k] = 1j
        post[j,j], post[k,k] = np.exp(1j*alpha), -1j*np.exp(1j*alpha)
        rotation = post @ expm(-1j*alpha*(iden-swap)) @ pre @ rotation
    uniform = np.r_[np.ones(10)/sqrt(10), 0.]
    np.testing.assert_allclose(rotation[:,0], uniform, atol=9e-16)
    np.testing.assert_allclose(rotation[:,-1], iden[:,-1], atol=9e-16)
    np.testing.assert_allclose(rotation.conj().T @ rotation, iden, atol=2e-15)
    assert np.array_equal(hamiltonian @ iden[:,-1], np.zeros(11))
    assert np.allclose(hamiltonian @ uniform, 2*load_gain*uniform)
    assert np.linalg.eigvalsh(hamiltonian[:10,:10])[0] > 15.999999

    def tickets(t, launch):
        vals, vecs = eigh(hamiltonian)
        init = (launch[:,0]+iden[:,-1])/sqrt(2)
        after = launch.conj().T @ (vecs @ (np.exp(-1j*t*vals)*(vecs.T @ init)))
        x = [abs(after[-1]+s*after[0])**2/2 for s in (1,-1)]
        y = [abs(after[-1]-s*1j*after[0])**2/2 for s in (1,-1)]
        far = sum(abs(after[1:-1])**2)
        return [[round(receipt["observed"]["denominator"]*p) for p in (*axis,far)] for axis in (x,y)]

    weights = receipt["observed"]["neutral_probability_tickets"]
    assert [F(r["dwell"]) for r in weights] == [*[F(2**j,16) for j in range(15)],F(2,5)]
    for row in weights:
        assert tickets(float(F(row["dwell"])), rotation) == [row["x"],row["y"]]
    flip = np.diag([(-1.)**i for i in range(10)]+[1.])
    alternating = flip @ uniform
    assert np.allclose(hamiltonian @ alternating, (2*load_gain+2)*alternating)
    row = receipt["alternating_control"]
    assert tickets(float(F(row["dwell"])), flip @ rotation) == [row["x"],row["y"]]
    assert abs(row["x"][0]-next(r for r in weights if r["dwell"]=="1")["x"][0]) > 7_000_000

    # Adding a common tag energy to both active and bypass arms contributes
    # the same phase. Adding a target-only shift changes the measured line.
    assert np.array_equal(upper+np.diag([0]*10+[1]), iden)
    assert np.isclose(uniform @ (hamiltonian+upper) @ uniform, 2*load_gain+1)


def test_independent_statistical_reduction_and_deciding_readout():
    data = read("companion.json")["observed"]
    denom, clock_copies = data["denominator"], data["sampling"]["dimer_copies"]
    tickets = data["neutral_probability_tickets"]
    source = read("parking.json")
    # Sampling validity and acceptance are separate. Normalization, provenance
    # and deterministic controls do not depend on a particular random draw.
    for tag in ("charged","neutral"):
        laws = ([*source["processed"]["c4"]["local_hands"],source["processed"]["c4"]["held"]]
                if tag == "charged" else tickets)
        for actual,law in zip(data["counts"][tag],laws,strict=True):
            assert actual["dwell"] == law["dwell"]
            for axis in ("x","y"):
                assert sum(actual[axis]) == denom and min(actual[axis]) >= 0
                assert all(n == 0 for n,p in zip(actual[axis],law[axis]) if p == 0)
    signs = sum(2*len(rows) for rows in (*data["counts"].values(), *data["field_counts"].values()))
    assert signs == data["confidence"]["signed_means"] == 72
    box = sqrt(2*log(2*signs/.008)/denom)+1e-6
    clock_err = sqrt(log(2/.002)/(2*clock_copies))+.5/denom
    p = data["dimer_transfer_count"]/clock_copies
    clock = [2*asin(sqrt(p+s*clock_err)) for s in (-1,1)]
    assert np.allclose(data["calibrated_time_per_sixteen_bookings"],clock,atol=1.1e-7,rtol=0)

    def phase(row):
        means = [(row[a][0]-row[a][1])/denom for a in ("x","y")]
        return -atan2(means[1], means[0]), np.linalg.norm(means)

    def fit(rows, pure):
        low, high = (-1.,1.) if pure else (0.,36.)
        for row in rows:
            t = float(F(row["dwell"]))
            angle, length = phase(row)
            error = asin(sqrt(2)*box/length) if pure else .87
            # Enumerate feasible unwrapped intervals rather than choosing a
            # particular turn by rounding a reference frequency.
            choices = []
            for n in range(ceil((t*low-angle-error)/(2*pi)),floor((t*high-angle+error)/(2*pi))+1):
                a, b = (angle+2*pi*n-error)/t, (angle+2*pi*n+error)/t
                if max(a,low) <= min(b,high):
                    choices.append((max(a,low),min(b,high)))
            assert len(choices)==1
            low,high = choices[0]
        return low,high

    line = {tag:fit(rows[:-1],False) for tag,rows in data["counts"].items()}
    field = {tag:fit(rows,True) for tag,rows in data["field_counts"].items()}
    c,u,fc,fu = line["charged"],line["neutral"],field["charged"],field["neutral"]
    diffs = [(a-b-d+e)/t for a in c for b in u for d in fc for e in fu for t in clock]
    np.testing.assert_allclose(data["charged_minus_neutral"], [min(diffs),max(diffs)],rtol=0,atol=1.1e-7)
    for tag in ("charged", "neutral"):
        for key,bounds in (("raw_lines",line[tag]),("measured_connector_work",field[tag])):
            rates = [x/t for x in bounds for t in clock]
            np.testing.assert_allclose(data[key][tag],[min(rates),max(rates)],rtol=0,atol=1.1e-7)
        lo,hi = line[tag]
        held_t = F(data["counts"][tag][-1]["dwell"])
        weight = .58 if tag == "charged" else 1.
        centre, width = float(held_t)*(hi+lo)/2, float(held_t)*(hi-lo)/2
        for axis,mean in zip(("x","y"),(cos(centre),-sin(centre)),strict=True):
            bounds = [max(-1.,weight*(mean-width)-(1-weight)), min(1.,weight*(mean+width)+(1-weight))]
            np.testing.assert_allclose(data["held_signed_mean_forecasts"][tag][axis],bounds,rtol=0,atol=1.1e-7)

    # Decide distinguishability from the rounded law and all errors, without
    # requiring that a particular random interval cover the exact line.
    c_exact = source["processed"]["c4"]["certified_target_in_1e_minus_8"]
    true_excess = c_exact[0]*1e-8-16
    assert .2944 < true_excess < .2945
    # On a covered run each true raw line lands in a band of width at most
    # 2*.87/1024; both field bands have width <= asin(r/(1-r)) at t=2.
    r = sqrt(2)*box
    wiggle = 2*(2*.87/1024 + asin(r/(1-r)))
    assert true_excess - wiggle > .28 and abs(clock[0]-clock[1]) < .001


def test_counterfeit_held_field_signs_are_rejected():
    import pytest
    source = read("companion.json")["observed"]
    original = source["field_counts"]["charged"]
    wrong = [original[0], dict(original[1], y=[original[1]["y"][1],original[1]["y"][0],0])]
    with pytest.raises(ValueError):
        companion.field_band(wrong,source["confidence"]["signed_total_error_upper"])


def test_recoil_phase_plates_and_dressed_port_counts_on_both_partners():
    record = read("companion.json")
    recoil = record["recoil"]
    tickets = recoil["probability_ticket_denominator"]
    # Rebuild the charged winding words out to 42 steps in either direction
    # directly from the signed field increment at each physical contact.
    radius = 42
    potential = np.zeros(2*radius+1)
    for sign in (-1,1):
        field = [0]*10
        for distance in range(radius):
            n = sign*distance
            r = (n if sign == 1 else n-1)%10
            field[r] += 3*sign
            potential[radius+n+sign] = sum(v*v for v in field)/36
    h = np.diag(potential)-.5*(np.eye(2*radius+1,k=1)+np.eye(2*radius+1,k=-1))
    vals, vecs = eigh(h)
    g = vecs[:,0]
    for tag in ("charged","neutral"):
        if tag == "charged":
            index = np.arange(-radius,radius+1)
            ground = g
            bonds = [(j,j+1) for j in range(len(g)-1)]
        else:
            index = np.arange(10)
            ground = np.ones(10)/sqrt(10)
            bonds = [(j,(j+1)%10) for j in range(10)]
        for row in recoil["counters"][tag]:
            k = row["signed_bin"]
            q = 2*pi*k/10
            kicked = np.exp(1j*q*(index%10))*ground
            np.testing.assert_allclose(kicked,np.exp(1j*q*index)*ground,atol=2e-15)
            law = np.zeros((10,2))
            current = np.zeros((len(index),len(index)),dtype=complex)
            for a,b in bonds:
                j = index[a]%10
                current[a,b],current[b,a] = -0.5j,0.5j
                pop = abs(kicked[a])**2 + abs(kicked[b])**2
                cross = 2*(kicked[a].conjugate()*kicked[b]).imag
                law[j] += np.array([pop+cross,pop-cross])/4
            assert np.isclose(law.sum(),1)
            assert np.isclose(law[::2].sum(),.5) and np.isclose(law[1::2].sum(),.5)
            exact = np.vdot(kicked,current @ kicked).real
            coherence = 1 if tag == "neutral" else g[:-1]@g[1:]
            assert abs(exact - sin(q)*coherence) < 1e-13
            assert abs(exact - sum(law[:,0]-law[:,1])) < 1e-13
            np.testing.assert_allclose(companion.bond_tickets(tag,index,ground,k).reshape(10,2)/tickets,
                                       law,atol=1.1e-11,rtol=0)
            if tag == "neutral":
                # On a cycle this is a stationary mode with nonzero oriented
                # current. The derivative of the wrapped site label is zero.
                neutral_h = np.eye(10)-(np.roll(np.eye(10),1,0)+np.roll(np.eye(10),-1,0))/2
                np.testing.assert_allclose(neutral_h @ kicked,(1-cos(q))*kicked,atol=2e-15)
                x = np.diag(index)
                assert abs(np.vdot(kicked,1j*(neutral_h@x-x@neutral_h) @ kicked)) < 1e-14
                changed = np.exp(1j*pi*index)*kicked
                assert abs(np.vdot(changed,current@changed)+exact) < 1e-13
            else:
                x = np.diag(index)
                np.testing.assert_allclose(current,1j*(h@x-x@h),atol=1e-14)
                # A position or sharp-field read before the bond comparison
                # removes every charged winding coherence and the signed current.
                assert np.sum(abs(kicked)**2*current.diagonal()) == 0


def test_recoil_confidence_uses_signed_all_bond_scores_and_held_kicks():
    recoil = read("companion.json")["recoil"]
    n = recoil["copies_per_setting"]
    error = sqrt(2*log(2*8/.01)/n)+1e-8
    for tag in ("charged","neutral"):
        rows = recoil["counters"][tag]
        assert [r["signed_bin"] for r in rows] == [1,-1,2,-2]
        means = {}
        for r in rows:
            counts = np.asarray(r["bond_plus_minus"])
            assert counts.shape == (10,2) and (counts >= 0).all() and counts.sum() == n
            s = (counts[:,0].sum()-counts[:,1].sum())/n
            np.testing.assert_allclose(r["signed_current"],[s-error,s+error],rtol=0,atol=1.1e-7)
            means[r["signed_bin"]] = s
        for k in (1,2):
            signed = (means[k]-means[-k])/2
            np.testing.assert_allclose(recoil["antisymmetric_current"][tag][str(k)],
                                       [signed-error,signed+error],rtol=0,atol=1.1e-7)
        forecast = (sin(2*pi/5)/sin(pi/5))*np.array(recoil["antisymmetric_current"][tag]["1"])
        np.testing.assert_allclose(recoil["held_speed_magnitude_forecasts"][tag],forecast,rtol=0,atol=1.1e-7)
    a,b = recoil["antisymmetric_current"]["charged"]["1"]
    c,d = recoil["antisymmetric_current"]["neutral"]["1"]
    np.testing.assert_allclose(recoil["charged_over_neutral"],[a/d,b/c],rtol=0,atol=1.1e-7)
    np.testing.assert_allclose(recoil["neutral_over_charged"],[c/b,d/a],rtol=0,atol=1.1e-7)
