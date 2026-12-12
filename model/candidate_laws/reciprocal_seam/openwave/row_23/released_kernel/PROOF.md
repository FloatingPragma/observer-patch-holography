# Eliminating the released address

## Why a writer acts as two independent phase changes

Use the [registered chart and lift](../../../SPEC.md#electric-seams)
and [strict-birth reduction](../released_onset/PROOF.md). Between
preparation and the two terminal observations, neither M nor B can
change address. Ordinary service leaves both occupied words unchanged.
Let r be their two binary address labels, with the singlet sign absorbed
in the moved basis, and d(r) the sum of their signed seam shifts.
Use the change-from-blank convention throughout.

Let U be the free step, W(d) a sharp electric shift, and t=0,…,T−1.
For a specified history of the writer let j(t) be the actual increment
on its seam before step t. The product of U W(j(t)) in chronological
order can be written D Uᵀ, where D is the ordered product of

    U^(T−t) W(j(t)) U^−(T−t).

Here the superscript T counts steps. Including the two preparations
and the inverse displacements at readout gives W(−d(r)) D Uᵀ W(d(r)).
Each factor of D is a propagated translation. Commuting it through
the terminal W(−d(r)) gives a scalar phase. On the transverse
oscillators this follows from the Weyl commutator, since the step is
linear. On a static flux the step phase is quadratic in that flux,
so its second difference is also a scalar. The
[single-shift identity](../pair_response/README.md#an-actual-transferred-charge-and-a-held-phase)
gives the cross phase for one such factor in terms of the observed
outward electric readings. Commutators with the same W multiply,
even if the factors of D have phases among themselves. Thus the
writer-dependent evolution of each receiver word is exactly

    exp(−i r·Y) D [W(−d(r)) Uᵀ W(d(r))],
    Yᵢ = (h/κ) Σₜ Σₖ dᵢᵀ E(j(t),k),      0 ≤ k < T−t.

E(j,k) is the free field after k steps of the single launch j. Use
the first measured phase θ=9h/(2κ) to infer h/κ. This statement uses
a fixed field chart, the common c4 lift, prescribed sharp writer
changes independent of the receivers and no intervening exchange
of their words. It holds for every such finite list, including a
classically recorded choice whose arms are compared separately.

D is common to all words and drops out of field inner products.
Consequently each coherence r,r′ changes by exp(−i(r−r′)·Y).
The two receivers can be correlated before these phase changes.
Summing over the target sets its two indices equal and removes its
writer phase. The remaining receiver's coherence acquires only its
own propagated phase. The same argument eliminates any finite number
of such unread fixed-address spectators. It does not assume a
classical mixture at formation or require a particular radiation
visibility. It does require the same initial receiver and field
preparation in the compared arms.

## What the two returns count

The [producer](measure.py) evolves every charge word, including all
writer swaps, one record at a time. It applies the two c1 matrices
to each history, retaining the full 3 by 3 table for each of 16
pairs of terminal phases. Four phases per pair allow either role to
supply the two quadratures. The [reader](read.py) starts independently
from the earlier [optical readings](../pair_response/modes.json).
Write F for the [accumulated phase matrix](../released_onset/PROOF.md#prediction-without-the-terminal-data)
and L for the displacement loss matrix Σ Gⱼ(1−cos(Tφⱼ)).
For receivers r,s put a=Fᵣᵣ+Yᵣ, b=Fₛₛ+Yₛ, g=Fᵣₛ. The two individual and
two joint coherences are

    zᵣ = cos(g) exp(−Lᵣᵣ−i(a+g)),     zₛ = cos(g) exp(−Lₛₛ−i(b+g)),
    z₊ = exp(−Lᵣᵣ−Lₛₛ−2Lᵣₛ−i(a+b+2g)),
    z₋ = exp(−Lᵣᵣ−Lₛₛ+2Lᵣₛ−i(a−b)).

These follow by taking the four amplitude differences 10−00,
01−00 with the other bit averaged, 11−00 and 10−01. The joint
blank probability at masks u,v is

    [1+Re(u zᵣ+v zₛ+(uv z₊+u conjugate(v) z₋)/2)]/4.

Each surviving address receives half the corresponding nonblank
weight. Marking one receiver deletes every term with its phase.
For a second check, the measured joint blank as a function of the
two angles has Fourier indices only 0, ±1 per receiver. Rotating the
quiet table by −Y therefore predicts the full table without using the
optical loss model or any driven outcome.

Holding v fixed and dividing the two blank contrasts by the actual
target success probability instead measures a conditional coherence.
It contains terms rotating with **both** Y's. Their relative phases
change with the incident waveform. This explains why the selected
gain can reverse when the inclusive interaction stays fixed.

## Terminal work on fresh copies

After T steps read both receiver addresses, then swap B once. Its
signed electric change is 3σ with σ=1−2b. Multiply the observed
price by σ before averaging over addresses. For the electric
quadratic E²/18 the signed price is σ/2+E_B(T)/3. For the complete
conserved Q/18 it is σ/2+[E_B(T)+E_B(T−1)]/6 because the mixed term
contributes −h(CB)_B/6, with B here the face field. The last electric
step has no new writer launch between its entrance and exit. The two
ages in this expression must therefore be computed **for each pulse**
at lags T−t and T−t−1. The [producer](work.py) instead subtracts total
quadratics immediately before and after the real dressed exchange.
A displacement has a linear energy difference plus a constant, so
unread field fluctuations cancel in this expectation.

Both formulas leave only the independently calibrated writer field
after comparing complementary histories at fixed terminal addresses.
The reader verifies the difference separately for every word before
averaging. The price normalization is a convention for the meter.
Neither the free radiation gain nor an extra polarization coefficient
is adjusted to the price data.
