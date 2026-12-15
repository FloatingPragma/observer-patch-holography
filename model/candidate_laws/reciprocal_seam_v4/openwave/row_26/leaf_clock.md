# How many local reports certify a single exchange frequency?

**Three sweeps suffice without assuming a steady input. Two suffice when the phase is independently known to be in the registered spectrum.** Over two sweeps all four end observers can see a perfect half-turn even though no mode of this guide has that frequency.

[Clock rates](leaf_clock.json) · [Implementation](leaf_clock.py) · [Exact tests](test_leaf_clock.py) · [Local algebra in Lean](LeafClock.lean) · [Action and phase reference](edge_action.md) · [A detector for mixtures](guide_balance.md)

## What is measured

Use the [registered A…G guide](seven_flow.md), release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are follow-ups with one mark, equal charges, fixed exterior at G and equivalent preparations. No coherent phase reference is required here. In successive four-write periods starting at five, the leaves A,E,F,G take their turns with B,D,B,D at pre-turn counts 6,6,5,7 respectively, then four writes later and so on. Include waits. Use unprobed fresh trials for each terminal comparison.

* Measure the mark probabilities n and n′ just before and just after that leaf's turn. The leaf stays idle for the rest of the sweep.
* At the same pre-turn count measure the neighbour's probability m. On separate copies use the [four-basis comparison](one_visit.md) with that neighbour to measure the odd rate p.

For a pure preparation write a,b for the leaf and neighbour components just before the visit. The new leaf component c=(a+ib)/(1+i) remains unchanged until the next visit. The complex number recovered from the **four rates** is

    α = (n+n′−p)/2 + i(m−n′−p)/2 = mean(conj(a)c).

Indeed |c−a|²=p on a pure preparation and b=ia+(1−i)c. The identities are affine over mixtures. They recover the orientation even when n′ differs from n. For a steady single mode α/n is its relative phase z = exp(−iω) wherever n>0. The six nonzero solutions and the quiet solution give the [independent interference check](edge_action.md). In particular the last one rotates past π on the calibrated release branch.

## A test that also rejects hidden components

For any trial value |z|=1 compute

    R = n+n′−2 Re(conj(z) α) = mean |c−za|².

Use unnormalized R including leaves with zero counts. Add it over all four leaves on each of three consecutive sweeps. Call the sum J. Let F be the registered sweep. Let P select the four leaf rows. The exact test checks

    W = vertical stack of P, PF and PF²,       W†W > I/4.

The seven leading principal minors of W†W−I/4 are 57/32, 191/128, 9169/8192, 3015/16384, 10667/32768, 16507/32768 and 1073/4096. For each input component ψ the twelve differences are W(F−zI)ψ. Sum their squared magnitudes and average. With measured spectral weights wⱼ and phases zⱼ this proves

    Σⱼ wⱼ |zⱼ−z|² ≤ 4J.

Hence J=0 certifies exactly that single frequency. More generally the weight at chord distance at least d>0 is bounded by 4J/d². If each calibrated n,n′,m,p has absolute error at most ε, each residual error is at most 8ε by the triangle inequality. Use the measured sum plus 96ε before dividing. This coarse bound assumes exact settings, identical copies and correct clock alignment. It does not claim laboratory resolution.

## Why the third sweep matters

After only two sweeps the stacked rows P, PF miss h=(0,0,i,1,0,0,0)ᵀ. They miss exactly that line. The determinant with columns h,Fh,…,F⁶h is (1+i)/2048. Consequently every eigenmode has nonzero inner product with h and all eigenvalues are simple. For z in the spectrum, (F−zI)ψ is orthogonal to that mode, so it cannot be a nonzero multiple of h. In this case two sweeps suffice. One cannot suffice for this test because four rows cannot have rank six on the complement of the mode.

For an unrestricted proposed phase take z=−1. The action polynomial at x=0 is −5, so that phase is absent. Normalize the vector

    v = (F+I)⁻¹h = (3+11i, −11−23i, 13+23i, −13−11i, 11+3i, −7+9i, 9−7i)ᵀ/10.

Every leaf has a nonzero reading. All eight residuals on the first two sweeps vanish. The third sum is (9/8)/(1079/50) = 225/4316. This shows sharpness for this residual test. Comparing the proposed value with the spectrum would already exclude it.

The inferred frequency is relative to the uniform mode in the supplied sweep convention. It does not set an absolute rest energy, identify a proper second or locate a particle. The Lean file proves the local identities. The finite matrix certificate and the false signal are verified by exact arithmetic in Python.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.leaf_clock"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_leaf_clock"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/LeafClock.lean)
~~~
