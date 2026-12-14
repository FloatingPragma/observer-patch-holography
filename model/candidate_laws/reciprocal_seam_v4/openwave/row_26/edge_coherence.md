# What can a triple entropy slope miss?

**All 27 outcome probabilities and every first derivative can agree with a Gibbs reading while a later measurement exposes coherence.** On the same five-holder release, coefficients c = d = 1 pass this weaker entropy test on all three consecutive triples at both phases. A recorded but unread branch label raises the next odd probability from .26097064 to .26694722. A reference diagonal in those branches would show no change.

[Calibration with diagonality](edge_calibration.md) · [Preparation](edge_coherence.py) · [Rates](edge_coherence.json) · [Exact and numerical checks](test_edge_coherence.py)

## 2a · Two readings on fresh copies

Use the [Level 4 path](shared_relays.md) 291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. All five holders carry ordinary colours with a common exterior. Count continuing records from release including waits. The stationary preparation and terminal analysers are supplied follow-ups. Start at release or after one unmeasured A layer.

On any consecutive triple write a for its upcoming active contact and b for the other. With odd projector p and registered turn T = I−(1+i)p, use

    q = pₐ + 2Tₐ†p_b Tₐ,    H = q + pₐ + p_b,    M = q + 2(pₐ+p_b).

First read all 27 outcomes in an eigenbasis of H. For the control on other copies the active pair reads its odd sign with or without a preceding unread measurement of the four H branches, retaining every trial. Equivalently compare the [calibrated colour repeat](live_source.md) on the upcoming visit. The repeat decreases by more than .00149, so errors at most .0005 per rate suffice. No later stop uses a copy disturbed by these terminal controls.

## 1 · A faithful preparation invisible to the first comparison

Use g = 2s/7 with s from the [earlier calibration](patch_charge.md) as a supplied scale. Set

    L = exp(−3g/2),   H₊ = exp(−7g/2),   A₋ = exp(−5g),
    Z = 10 + 8(L+H₊) + A₋,   k = 5/(2√7).

The four target H readings have energies 0, 3/2, 7/2, 5 with multiplicities 10, 8, 8, 1. Instead prepare a triple diagonal in M, in increasing eigenvalue order, with individual weights

    1,    (L+H₊)/2 + (L−H₊)/(2k),    (L+H₊)/2 − (L−H₊)/(2k),    A₋

divided by Z. To verify the overlap, restrict to the 16 mixed channels outside the symmetric and alternating spaces. There X = H−5I/2 and Y = M−7I/2 obey

    X² = I,     Y² = 7I/4,     XY + YX = 5I/2.

Thus deleting blocks between the two X signs sends 2Y/√7 to kX. The [check](test_edge_coherence.py) verifies these identities in both orders by multiplying 27-dimensional matrices with dyadic entries. The unread H measurement therefore gives exactly exp(−gH)/Z, scalar inside each branch. Resolving any orthonormal basis within each branch preserves this conclusion. In particular the Shannon slope is g δ⟨H⟩ for every normalized local perturbation. The actual triple has nonzero blocks between the two signs. Using tr(pₐ X) = 2 and tr(pₐ Y) = 4 on the mixed channels gives the held increase **3(L−H₊)/(5Z) > .00597**.

## All five holders at once

Let F be the complete colour sweep with the common phase removed and P the projector onto the fully symmetric five-holder space. Use Herm for the Hermitian part. Define

    r = 4(L−H₊)/5,    α = A₋ + r,    β = r + i[2(L+H₊)−4α]/3,
    Zρ = (α/9) I + Herm[β F/(2−i)²] + (10/21)(1−α−r) P.

This commutes with F. Tracing out two leaves multiplies the identity by nine, the sweep by (2−i)² and sends P to 21/10 times the triple symmetric projector by rotation invariance and trace. Each remaining triple sweep is +1 on the symmetric part, −1 on the alternating part and (−2Y−3iI)/4 on the mixed part. Substitution gives the desired weights. After A the sweep order reverses and the same argument applies. The [rational bounds](test_edge_coherence.py) use alternating exponential sums through orders 13 and 14. They give 1−α−r > 0 and α/9−|β|/5 > .03222, hence every eigenvalue of ρ exceeds .00150. There is no restriction to a colour plane.

Only the measurement entropy has been matched. Requiring the full register's von Neumann entropy derivative on all directions fixes its logarithm up to a constant. Requiring an actual diagonal reference even at one origin of a unitarily transported triple also suffices when both measured diagonals have the same spectrum. The first purity is then the sum of the squared probabilities, and equal purity at the next origin leaves no room for off-diagonal terms. Those stronger hypotheses exclude this example. No proper metric or gravitational stress is inferred.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.edge_coherence"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_edge_coherence"
~~~
