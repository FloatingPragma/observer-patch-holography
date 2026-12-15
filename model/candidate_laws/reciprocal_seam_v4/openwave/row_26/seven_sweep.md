# How far can the seven observers predict from one set of signs?

**Through count nine with one setting at five. At ten the mark can arrive with certainty at B or at F after exactly the same sign statistics.** A second setting on separate copies suffices to predict all later sighting probabilities for the same one-mark preparation and known exchange sequence. The bound on propagation of measurement error is independent of the number of visits.

[One-setting detector and registration](seven_flow.md) · [Both sign tables and withheld readings](seven_sweep.json) · [Decoder](seven_sweep.py) · [Tests](test_seven_sweep.py) · [Contact and phase identities in Lean](RealSweep.lean)

## 2a · Keep the entire comparison

Use the same seven Level 202 holders A…G, equal charges and fixed exterior. Release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, [verified manifest and records](seven_registration.json). The measurement programme is a prepared follow-up. Use equivalent trials, include waits and keep every word. The only launch condition is exactly one mark on this guide. The question at five is terminal on its copy. To test a forecast let other copies reach their own later counts without any intermediate measurement.

At five each holder uses the tilted sign setting in [the two-write calculation](seven_flow.md), with angles φ=(0,3,0,2,3,1,2)π/4. Retain all 21 pair means as well as the seven individual means. Form a real symmetric table M with nᵢ on the diagonal and Cᵢⱼ off it, using the same formulas. One table comes from a shared batch. These are averages across trials, with each product taken inside one trial.

## 1 · A rule for any tree with the same equal-charge exchange

Use units of π/4 for the following angle calculation. Immediately before each active edge ij the two running angles must differ by 2 modulo 4. Write exp(i(φⱼ−φᵢ))=s i with s=±1, using radians inside the exponential. In the two indicated rows use the rotation

    (x,y) ↦ (x−s y, y+s x)/√2.

Apply this rotation to rows i,j of M and to the same columns. Decrement each active angle by one unit. A wait leaves the angle unchanged. The diagonal after each visit gives all predicted sighting probabilities.

**Derivation.** For amplitudes aᵢ write uᵢ=exp(−iφᵢ)aᵢ. The measured table is the real part of the products uᵢ conjugate(uⱼ). A half exchange (I+iS)/(1+i) has just the stated real rotation in these axes, with a common phase change of −π/4 at the two active holders. This calculation on pure preparations extends linearly to mixtures. Every diagonal prediction is taken from the measured table.

**Why the angle condition is necessary.** Fix one local binary setting per holder and keep the full joint distribution. Each local pair of effects E,I−E is real in some local phase convention. Thus conjugate one-mark inputs in that convention give identical outcome probabilities. A sighting effect from a unitary row must also be real in that frame to agree on every conjugate pair. This requires the row to be real up to a phase. If both participating rows have this form before the next turn, their real parts after phase removal are orthogonal. Combining them as x+i exp(iδ)y can have real component ratio only when cos δ=0. Equivalently the [conjugate input test](RealSweep.lean) gives a probability difference of −cos δ. This proves necessity when **every intermediate sighting probability** must be recovered. Sufficiency uses a detector that also gives the populations and real correlations, such as the stated tilt. The result does not bound multi-outcome instruments or adaptive choices of settings across trials.

**Choosing the phases.** Prescribe one ordered sweep covering each tree edge once, allowing disjoint contacts together. If i,j have already taken a,b active turns before their edge, assign the child's initial angle to be the parent's initial angle plus 2−a+b modulo 4. The tree has no cycle, so assignments propagate from any root. For the identical order repeated, the condition on an edge recurs precisely if its endpoint degrees agree modulo four. A connected finite tree of maximum degree three with more than two holders cannot satisfy this on every edge. It has both a leaf and a higher-degree vertex. This obstruction concerns reuse of one setting, not the existence of the motion.

## Why this guide stops at nine

| Count | Contacts | Running angles before the visit, modulo 4 |
|---|---|---|
| 6 | CD, BF | 0 3 0 2 3 1 2 |
| 7 | DE, AB | 0 2 3 1 3 0 2 |
| 8 | DG | 3 1 3 0 2 0 2 |
| 9 | BC | 3 1 3 3 2 0 1 |
| 10 | CD, BF | 3 0 2 3 2 0 1 |

The first four visits cover the whole tree. At ten B and F have equal phase modulo π, and C and D differ by only π/4. The test checks all 4⁶ assignments after fixing one common phase. The tree equations force this discrete form.

**A maximal failure.** Let U be the ordinary propagator from five to nine. At five prepare the inverse images under U of (|B⟩−i|F⟩)/√2 and (|B⟩+i|F⟩)/√2. Equivalently use their preimages at launch. This specifies the preparations. The release runs forward. At nine B and F have the same running angle modulo π, so in the real propagation frame the two inputs at five are conjugate up to common phase. All 128 sign probabilities agree. All sighting probabilities from five through nine agree. At ten one arm gives B with certainty and the other gives F. The receipt also contains two mixtures whose first-setting statistics agree with the uniform preparation. At ten their B frequencies are 1/7 ± 1/14.

## 2a · A second setting removes the ambiguity

Index A…G by i=0…6. At five on fresh copies shift each detector angle by iπ/7. Use the same tilt and form a second table N. For i<j set δ=(j−i)π/7. In the fixed first frame the off-diagonal product has real part Mᵢⱼ and imaginary part

    (Mᵢⱼ cos δ − Nᵢⱼ) / sin δ.

All six separations have nonzero sine. The opposite entries are complex conjugates. Use the measured populations on the diagonal. Restore the first chart's phases and propagate using the registered turns. Take the predicted diagonal at the requested stop. This is an inference from two batches of sign products. It requires no access to unpublished amplitudes or a particular launch decomposition. The tests compare all 49 Hermitian directions and eighteen preparations, including checks through visit 127. The algebra covers any later length of the same known evolution.

**Accuracy.** Assume normalized frequencies and simultaneous absolute error ε on the individual and product means in each setting. The population cost is at most ε, and the real correlation cost is at most 4ε/3. Put r=min(j−i,7−j+i). The complex entry error is at most (4ε/3)csc(rπ/14), by combining the real and imaginary errors in quadrature. The Hermitian error norm is bounded by the largest absolute row sum. Each row has two partners at each of r=1,2,3. The bound is therefore

    [1 + (8/3) Σ_{r=1…3} csc(rπ/14)] ε < 23.407 ε.

Unitary propagation preserves this norm, so the same bound applies to each later probability. With one real table through the first sweep the corresponding bound is 9ε. Both assume fixed preparation statistics and exact alignment, timing and propagation. They do not cover accumulating errors in the law, drift in the detectors or lost trial identity. The stored word probabilities use units of 10⁻¹². The tests include replay from rounded bins.

## 2b · What the observers share

The two teams can use these predictions for velocities and independent future sighting tests on the [same calibrated chart](seven_flow.md). They still have only two layers of sighting locations. Neither the projection to a larger three-dimensional population nor a gravitational change of that chart is inferred by this result.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.seven_sweep"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_seven_sweep"
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/RealSweep.lean
~~~
