# Does the ordered action fix the local stress?

**Within a specified class, the measured trace fixes the entire symmetric tensor.** On the five-holder colour guide even one locality requirement at one wall suffices. Two candidate tensors obeying the balances below can differ only by signals independent of the preparation. Subtract the same all-equal blank to remove them. The proof needs nineteen continuing visits and works from either phase.

[Local balances and measurements](stress_balance.md) · [Exact rank checks and changed-turn control](test_stress_unique.py) · [Site duration calibration](lapse_action.md)

## 1 and 2a · Which assumptions are used?

Use the same [Level 4 bridges](shared_relays.md) 291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use uninterrupted alternating A,B visits, fixed exterior and ordinary colours. Every participant counts waits. Measure each requested mean on fresh copies, with common electric terms subtracted. The [repeat measurements](live_source.md) give the odd probability p on each active pair.

Scale its duration infinitesimally by the mean of the two site variations f. At a single visit with operator U the ordered action derivative ⟨iU†∂U⟩ is (π/4) times the sum of p times the two adjacent f values on each active link. Consequently a reading in units π/8 coupling to **each** f has trace 2p at each participant, zero on a wait. This is a response to the stated exposure interpolation, measurable by signs at the unmodified contact. Its interpretation as a spacetime trace is a hypothesis.

Consider any two assignments to the five sites and six boundaries. Each mean must be an expectation of a fixed observable on the colours at that stop. The assignment may depend on the visit. Require on **all** colour inputs, using primes for the next record and L,R for adjacent boundaries,

    q′ − q = j_L − j_R,             m′ − m = k_L − k_R,
    m + m′ = j_L + j_R,             q + q′ − k_L − k_R = 4p.

These are energy and momentum balance, symmetry at cell midpoints and the trace calibration above. The cell entries are (q+q′)/2, (m+m′)/2, (k_L+k_R)/2. Both exterior energy currents vanish. Wall forces are free. Require only that the first site's q+m can be read without the colour at 480 at the same stop, as an operator on the first four sites tensored with identity. The [explicit construction](stress_balance.py) uses less support. Its [operator checks](test_stress_balance.py) establish existence. Neither the formula for q nor its sum Q is imposed in the uniqueness test.

## Why a traceless improvement cannot carry a signal

Take differences, so the right side 4p disappears. Put r=q+m and l=q−m for the differences. Adding and subtracting gives

    r = k_R+j_R,     r′ = k_L+j_L,
    l = k_L−j_L,     l′ = k_R−j_R.

Thus r moves right by one station per visit and l moves left. At the ends they reflect in one visit. The ten readings make a single cycle. Each reaches the outgoing left reading r₀ in at most nine visits, then reaches it again ten visits later.

Let G be the actual ten-visit colour operator. Following r₀ around the cycle implies

    G (X ⊗ I) = (Y ⊗ I) G

for two Hermitian observables on the first four holders, possibly different. Equality of the means on all inputs supplies the operator equation. The only solutions are X=Y=cI, as follows.

1. Block G on the last colour, writing Gₐᵦ for output a and input b, with colours 0,1,2. The blocks 10,12,20,21 all kill the four-site word 0000 by colour conservation. Their vertical stack has rank 80. Thus the common kernel is exactly that line. Since GₐᵦX=YGₐᵦ, X preserves the line. Call its eigenvalue c.
2. Apply every G block to this line, then every adjoint block to the resulting span, alternating. The eigenspaces of Y and X at c contain these successive spans by the intertwiner and its adjoint. The certified dimensions are **at least** 3, 8, 29, 77, 81 for either start. Hence Y=cI and unitarity gives X=cI.
3. The [integer check](test_stress_unique.py) drops nonzero common factors from T=(I+iS)/(1+i). It multiplies the Gaussian integer numerators, conjugating before reduction for adjoints. Reduction modulo 101 with i mapped to 10 preserves products and sums. Every nonzero minor there certifies the corresponding complex rank lower bound. The span calculation uses bases after each reduction and products of residues below 101 with at most 81 terms per entry.

Backward propagation sends a scalar to a scalar. All ten initial differences, hence also the currents and the cell entries, are independent of the input. This leaves arbitrary scalar offsets circulating on the ten slots if absolute zeros are free. For assignments repeating every two visits the scalar sequence alternates between two values. Their mean shifts both diagonal entries equally and the alternating difference cancels from the midpoint tensor. A common blank removes every such ambiguity in contrasts.

## What makes this a test

* Change all turns to whole exchanges. A single colour marker travels exactly around the reflecting cycle. Give its occupancy to q and multiply by the direction of its next move for m, counting the outward direction on a reflecting wait. The checks verify a nonzero local homogeneous solution on all five launches. This extra signal vanishes on a blank without the marker.
* Drop locality. On the original dynamics add the conserved Q to every q and every k, leaving j and m unchanged. This is a traceless improvement even after subtracting the equal-colour blank.
* Restrict the evidence to a stationary mixture, a fixed inventory or an integrated trace. The all-input operator equation or the local trace may then be unavailable. This proof bounds no errors for approximate Ward identities.

**2b · Scope.** Uniqueness fixes the longitudinal prediction of these discrete balances once symmetry, reflection, the cell convention and the local trace coupling are required. Deriving those requirements from measured spacetime variations, including transverse stresses, proper units and the other [Einstein premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293), remains open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_stress_unique" "$p.test_stress_balance"
~~~
