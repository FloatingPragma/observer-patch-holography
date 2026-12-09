"""Prepare a stationary ensemble on all five kept contacts and weigh its six outer switches."""

import itertools
import math

import numpy as np
import sympy as sp


def closed_source(words, h, base, nodes, cut):
    # A and B are invariant under either pair of indistinguishable side leaves.
    # Q has the (unnormalized) orbit sums as columns. B is h in these coordinates.
    groups = {}
    for i,(labels,_) in enumerate(words):
        key = labels[:2],tuple(sorted(labels[2:4])),tuple(sorted(labels[4:6]))
        groups.setdefault(key,[]).append(i)
    q = sp.zeros(len(words),len(groups))
    for j,indices in enumerate(groups.values()):
        for i in indices:
            q[i,j] = 1
    left = (q.T*q).inv()*q.T
    b = left*h*q
    assert h*q == q*b and len(groups) == 14
    # Register the 14 levels before reading the source preparation.
    poly = b.charpoly().as_poly()
    bands = poly.intervals(eps=sp.Rational(1,10**10))
    assert all(m == 1 for _,m in bands) and len(bands) == b.rows
    assert bands[-1][0][1]-bands[0][0][0] < 4
    gaps = [(high[0]-low[1],high[1]-low[0])
            for (low,_),(high,_) in itertools.combinations(bands,2)]
    assert len(gaps) == 91 and min(a for a,_ in gaps) > sp.Rational(6,100)

    # An unbiased choice between actions zero and pi/gap kills the matching
    # off-diagonal entry. All other factors have norm <=1. The approximate
    # table uses algebraic isolating intervals, not the planned energy readings.
    max_residual = max(math.pi*float((hi-lo)/(hi+lo))/2 for lo,hi in gaps)
    assert max_residual < 1e-8
    middle_gaps = [float((lo+hi)/2) for lo,hi in gaps]
    psi = q * left
    assert all(psi[i,i] == 1 for i in base)
    # Exact infinite/dephased limit: project onto the polynomial algebra of a
    # simple Hermitian matrix in the physical orbit space. Trace moments are
    # unchanged under every random waiting action, including for Delta rho.
    powers = [sp.eye(b.rows)]
    for _ in range(2*b.rows-2):
        powers.append(powers[-1]*(18*b))
    gram = sp.Matrix(b.rows,b.rows,lambda i,j:powers[i+j].trace())
    j0,j1 = [next(k for k in range(q.cols) if q[i,k]) for i in base]
    rhs = sp.Matrix([m[j0,j0]-m[j1,j1] for m in powers[:b.rows]])
    coef = gram.inv(method="DM")*rhs
    difference = sum((v*m for v,m in zip(coef,powers)), sp.zeros(b.rows))
    assert b*difference == difference*b and difference.trace() == 0
    assert (b*difference).trace() == sp.Rational(1,2)
    population = (q*difference*left).diagonal()

    # Adding the previously parked material bond with a sharp exterior stock
    # contributes its load work and the odd-exchange probability. Every outer
    # hop to a different exterior word has zero overlap with the prepared arm.
    # We commission all unresolved colour labels to colour 1 at these six sides.
    budget = []
    different = []
    sharp = {(0,0):0,(1,0):4,(1,1):1,(1,-3):5}
    for u,v,load,charge,flux in cut:
        outside = sharp[load,charge]
        j = nodes.index(u)
        distinct = [w[0][j] != outside for w in words]
        different.append(np.asarray(distinct, dtype=float))
        values = [8*(outside == 0) + sp.Rational(d,2) for d in distinct]
        assert all(w[0][j] != 0 for w in words)
        original = [values[i] for i in base]
        assert original[0] == original[1]
        delta = sum(p*c for p,c in zip(population,values))
        budget.append(dict(inside=u, outside=v, outer_stock=outside, opening_cost=str(original[0]),
                           steady_differential=round(float(delta),10)))
    total = sum(p * sum(8*(sharp[load,ch] == 0) + sp.Rational(w[0][nodes.index(u)] != sharp[load,ch],2)
                        for u,v,load,ch,_ in cut) for p,w in zip(population,words))

    # Independent numerical evaluation via orthonormal orbit eigenvectors.
    ortho = np.asarray(q,dtype=float)
    ortho = ortho / np.sqrt((ortho**2).sum(axis=0))
    eigen, vectors = np.linalg.eigh(ortho.T @ np.asarray(h,dtype=float) @ ortho)
    eigenvectors = ortho @ vectors
    weights = eigenvectors[base[0]]**2-eigenvectors[base[1]]**2
    stationary = eigenvectors @ np.diag(weights) @ eigenvectors.T
    assert np.max(np.abs(stationary-np.asarray(q*difference*left,dtype=float))) < 1e-12
    # Apply the explicit 91 random waiting choices in the energy basis instead
    # of preparing the analytic stationary density by a spectral projection.
    phases = eigen[:,None]-eigen[None,:]
    copies = 2**22
    rng = np.random.default_rng(2026120926)
    recorded = []
    for k in (0,1):
        amps = eigenvectors[base[k]]
        state = np.outer(amps,amps).astype(complex)
        for gap in middle_gaps:
            state *= (1 + np.exp(-1j*np.pi*phases/gap))/2
        assert np.linalg.norm(state-np.diag(amps**2),ord="fro") < 1e-8
        populations = np.real(np.diag(eigenvectors @ state @ eigenvectors.T))
        probabilities = np.array(different) @ populations
        assert np.all((probabilities >= -1e-12) & (probabilities <= 1+1e-12))
        recorded.append([int(rng.binomial(copies,float(np.clip(round(p,12),0,1))))
                         for p in probabilities])
    estimate = (sum(recorded[0])-sum(recorded[1]))/(2*copies)
    # Twelve independent binary banks with weights +/- 1/2. Permit the 14-D
    # trace-norm allowance for both rounded dwell protocols and rounded odds.
    error = math.sqrt(3*math.log(200)/(2*copies)) + 6*(math.sqrt(14)*1e-8+1e-12)
    assert estimate-error < float(total) < estimate+error < 0
    return dict(source_energy_A_minus_B="1/2", kept_contacts=5, parked_boundary=budget,
                total_opening_differential="0", total_steady_return_differential_exact=str(total),
                total_steady_return_differential=round(float(total),10),
                moment_gram_rank=b.rows, holding_actions=len(gaps),
                maximum_ideal_action=round(max(math.pi/g for g in middle_gaps),8),
                max_coherence_multiplier_bound=1e-8, virtual_copies_per_bank=copies,
                seed=2026120926, unequal_stock_counts_A_B=recorded, return_work_estimate=estimate,
                return_work_interval_99=[math.floor((estimate-error)*1e7)/1e7,
                                         math.ceil((estimate+error)*1e7)/1e7])
