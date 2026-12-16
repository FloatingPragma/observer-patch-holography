# Which alternatives stay coherent until Q can tell them apart?

**2a · The ordinary four-visit release tests both pairs with one final histogram.**
On the AD preparation the five frequencies bound the weight outside the two
predicted superpositions at visit two by 0.000203, given the four possible
orders there. An earlier identifying record puts half the weight outside.
On a fresh copy an isolated pair of final contacts reads the unwanted weight
exactly, including leakage.

[Release and addresses](q_release.md) · [Frequencies](q_edge.json) ·
[Replay](q_edge.py) · [Independent checks](test_q_edge.py) ·
[Finite algebra](QEdge.lean) · [Conserved letters](q_gauss.md)

## What the observers compare

Use the simulated Level 202 r3000 follow-up of release
`20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Count continuing material records, including waits. Each two visits
compare BC, then AB and CD together. After the chosen stop the holders
record the full order and electric readings. On that sharp branch hold
the charges. On its first free field record Q compares 1597177412 →
1597177456. Keep every trial. Absolute error below 1/9 resolves all five
outcomes. These are predictions from the registered dynamics with the
supplied preparation, matched stops and sharp handoff.

At two, AD, AC, BD, BC denote the sites carrying the two lowers. Each
letter pair includes the electric readings fixed by that order. For
input α AD + β BC, the two balanced exchanges give amplitudes

    (a,b,c,d) = (α−β, i(α+β), i(α+β), β−α)/2

up to common phase. Thus the release lies in the span of AD−BC and
AC+BD. Write p = |b|²+|c|². A sharp comparison at this stop loses the
phase information needed to test the signs within the two pairs.
Use fresh copies for the following two tests.

## Test without changing the schedule

Continue unmarked through four. Let Z, S, J, K be the frequencies of
0, either sign of 2/9, +4/9 and −4/9 respectively. The third visit can
take AC to AB or BD to CD. Their [stay amplitudes](q_overlap.md) u,v
relative to AD include a common factor exp(−iπ/4). Set r=|u|, t=|v|,
γ=rt=.5011903165 and φ=arg(u v*). The last balanced visits give

    Z = (|a−d|² + |ub+vc|²)/2,       S = (|a+d|² + |ub−vc|²)/2,
    J = (1−r²)|b|²,                  K = (1−t²)|c|².

Thus p = J/(1−r²) + K/(1−t²). Define D₋ = |a+d|²/2 and
Dφ = |exp(iφ)b−c|²/2. By expansion,

    Δ = [1−Z+S−(1−γ)p]/2 = D₋ + γ Dφ.

All identities extend linearly to mixtures, including unknown phases
and unequal probabilities within each pair. The only support assumption
is at two. A separate closure there tests it by looking for either 4/9
magnitude. The [six-order comparison](q_support.md) gives a correction
when there is leakage and two controlled ways to measure both signs.
The [Lean identities](QEdge.lean) use the two Cartesian components after
absorbing the calibrated phases. The tests check the detector and all
sixteen independent Hermitian inputs on the stated support.

The wrong weight W in the original phase convention is D₋ + D₀.
The two rank-one projectors defining Dφ and D₀ differ in operator
norm by |sin(φ/2)|, as seen by diagonalizing their two by two
difference. Apply the triangle inequality to their action on the input,
including an ensemble label for mixtures. This gives

    √W ≤ √(Δ/γ) + √p |sin(φ/2)|.

The following probabilities are computed from amplitudes. They have
no sampling error assigned. The last column uses the supplied control
described below.

| AD trial at two | Z at four | Δ | W by isolated contacts |
| --- | ---: | ---: | ---: |
| No mark | .750570 | .00002533 | 0 |
| Copy only the pair label | .750570 | .00002533 | 0 |
| Copy X alone | .625298 | .125298 | .25 |
| Copy Y alone | .500570 | .250025 | .25 |
| Copy the whole word | .375298 | .375298 | .5 |

For an observed histogram within total variation ε of a prediction,
allow 1.001 ε in Δ and 2.009 ε in p. These are the ranges of the
linear coefficients rounded up. Use upper endpoints for the W bound.
A separate error in u,v or the input support needs its own allowance.
An ordinary four-visit measurement on this preparation with exact
rates gives W ≤ .00020220. This tests coherence within each pair.
On the predicted two-launch span the five frequencies cannot distinguish
a coherent sum of the two pairs from their incoherent mixture. On
arbitrary four-word inputs this blindness holds for the grouped answers
Z, S, J and K. The signs inside S may separate a superposition from a
mixture. A [later question at Q](q_algebra.md) also separates the two
initial sharp launches.

## An exact second test

On another copy omit BC at the next visit and compare AB and CD
together once more. This is a supplied choice of detector schedule.
Each crossing exchange is (I+i swap)/√2 up to a common phase.
AB and CD as **lower pairs** stay put. With input amplitudes e,f
for those two extra orders the very next Q reading therefore gives

    1 − P(0) = |a+d|²/2 + |b−c|²/2 + |e|² + |f|².

Thus zero error is equivalent to support on the two desired
superpositions, even if all six orders were allowed. The test suite
checks the full six by six projector. Copying a label means keeping
a distinct orthogonal record for each of its values and ignoring its
result. A coarse copy here preserves coherence within each value.
Grouping already resolved outcomes would implement the full mark.

## What follows for the entropy argument?

Use the **material comparison registers before the sharp handoff**.
Group the two endpoints A,C against B,D. On these four words each
team has four orthogonal stock patterns. Each determines the opposite
team's pattern and the two variable crossing fluxes. The BC flux stays
fixed at this stop. The register embedding
therefore sends word w to |left(w)⟩|right(w)⟩ without an independent
third copy distinguishing the order. This is a specified factorization
of the material code. The sharp field records later sent to Q and BK
cannot by themselves realize that pair.

The two [electric cuts](q_gauss.md) read X=(0,1,−1,0) and
Y=(1,0,0,−1). Start with the two-launch span and close it under the
spectral projections of X. The result has one vector per letter.
The middle vector is (AD−BC)/√2. Each outer vector is a single word.
Equivalently, adding the supplied pulse exp[−iπ(E_AB+E_CD)/8] to the
available preparations spans this same space. The pulse keeps the
middle pair and reverses the relative sign on the outer words.
Spanning a space gives an algebraic test, without assuming arbitrary
coherent preparations are available.

Each team can read the trit. Partial trace over either team kills every
off-diagonal logical matrix unit. The three diagonal units have reduced
spectra (1), (½,½), (1) after dropping zeros. Hence for **any** input
in that code the entropy on either side equals H(X) + P(X=0) ln 2.
This realizes the [finite sector formula](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean)
with one-dimensional logical blocks. On the original releases,

    H(X) = h(p) + p ln 2,        edge = (1−p) ln 2,
    side entropy = h(p) + ln 2,

where h is binary entropy. At AD the total is stationary to first
order. The [first-law identity](SurfaceBalance.lean) and
[incoming energy](q_implication.md) now have a coherent material
realization for that choice of comparison. Swapping to AD against BC
and using Y alone exchanges p and 1−p. Its middle pair is (AC+BD)/√2.
This construction uses the finite [code interpretation of the entropy
formula](https://arxiv.org/abs/1607.03901) and assumes no AdS background.

**2b · Which comparison defines a physical region?** On the smaller
two-launch space, either pair has two equal extensions. The common
pair label gives a constant edge ln 2. Including both trits opens all
four orders. Together they specify the word, with zero unresolved
entropy. All these choices give the same total side entropy on the
original preparations. They assign different amounts to the edge.
A physical identification needs independent evidence selecting the
region and its algebra, a proper area at fixed volume and the same
source in the spacetime comparison. The observed stationarity on this
code alone leaves OW-26 open.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_edge`
from the repository root.
