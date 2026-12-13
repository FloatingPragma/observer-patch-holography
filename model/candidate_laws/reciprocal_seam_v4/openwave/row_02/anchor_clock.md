# One endpoint can read a stationary sweep phase

**Holder 0 and its nearest neighbour recover the relative phase of every
stationary line in five simulated preparations.** They need three frequencies
at one contact, even on the 25-holder guide with six counts per sweep.
The largest angular error allowance is 0.000696 radians per sweep.
A fresh interference measurement three sweeps later tests the phase sign.

[Counts](anchor_clock.json) · [Reader](anchor_clock.py) · [Checks](test_anchor_clock.py) · [Registered visit](../../SPEC.md#the-local-comparison)

## Sources and calibration

Keep the [three-holder markers](../consensus/STEADY.md) on 0–16–12,
with charge differences 0, +1 and −3 in thirds. Also use the
[25-holder path](STAGGERED.md) with one negative lower on vacancies,
backgrounds f = 0 and −1. The first edge there is 0–4. Both use the
Level 1 wiring and priority, release 20261203-electric-seams-v1,
seed 2026120113, manifest SHA-256
af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3.
Keep the indicated electric writes, common held exterior and matching order.
Each holder counts its own continuing records including waits. A sweep
takes two counts on the short path and six on the longer path.

The calculation supplies stationary preparations of the registered sweep
on fresh copies. It uses the matrix eigenvectors to make the inputs, and
the eigenvalues to check the answer. **The decoder receives no eigenvectors
or eigenvalues.** It uses the calibrated local visit, the relative electric
price on the two placements, and records from the two holders. Preparing
an unknown catalogue excitation as a stationary line is a separate premise.

## Why a local reader suffices

Suppose one distinguishable marker moves among identical spectators on a
connected tree. Each edge is visited once per repeating sweep, with only
disjoint contacts simultaneous. At a chosen cut in that sweep take a
stationary mode, so the next sweep multiplies its amplitudes by λ.

Remove an edge. The total marker probability on either side changes only
during that edge's visit. It returns to its initial value by stationarity.
Thus each edge transports zero **net** probability and each holder's marker
probability stays fixed at every count. This permits nonzero exchanges.
The statement concerns the discrete visit boundaries. It requires neither
a trajectory nor a claim about intermediate fractional durations.

If a holder has zero probability, its amplitude vanishes before and after
each visit. A nonzero transfer coefficient then forces its neighbour's
amplitude to vanish. Propagating on the tree contradicts normalization.
Every holder therefore sees every stationary line with positive probability.
The spectrum is simple since a degenerate eigenspace would contain a
nonzero vector vanishing at that holder. This extends the
[path endpoint argument](../rest_reference/ends.md) to such trees.

## The three frequencies

Take i at the end, j its neighbour. Just before their one contact,
at the end of count one here, read three probabilities on separate copies.
Retain all misses.

* p and q give the marker frequencies at i and j.
* O is the odd frequency of the calibrated full exchange, including its
  electric write. If the marker is elsewhere the two spectators are
  identical and contribute zero odd weight.

Let Eᵢ and Eⱼ be the internal squared electric sums divided by 108 with
the marker in the corresponding place. Only their common link differs.
Set d = (Eⱼ−Eᵢ)/2, g = π/4, w = √(g²+d²), c = cos w and s = sin(w)/w.
After taking out exp(−i(Eᵢ+g+d)), the first row of the visit on i,j is
(c+i d s, i g s). Write x+i y for the pre-visit amplitude at j times
the conjugate amplitude at i. The exchange sign gives x. Equating the
outgoing probability at i to p gives y.

    x = (p+q)/2 − O
    y = s [g(q−p)+2d x]/(2c)
    Z = exp(−i(g+d)) [c p − g s y + i s(d p + g x)]

Every other count multiplies the endpoint amplitude by exp(−i Eᵢ).
Thus for L counts in a sweep,

    Z/p = exp(i L Eᵢ) λ.

The ratio removes the same electric origin on every line of that guide.
Only differences between angles on that common convention carry the
interference prediction. For an internal anchor multiply the analogous
ratios over its incident contacts, always using that contact's own data.
Each factor gives the change of the anchor amplitude after stripping its
one-count electric factor. The tests check all three leaves and the centre
on a branching tree. A most probable anchor has p at least the reciprocal
of the number of sites, though finding it can require a wider survey.

The reconstruction requires a transfer with c g s nonzero. For integer
fields d is rational, so neither sin w nor cos w can vanish at g = π/4.
Either can be too small for a particular instrument. A complete swap in
place of the registered visit is a blind control. On a two-holder neutral
edge the even and odd modes have the same sharp probabilities, 1/2
each, but multipliers 1 and −i. This is why position alone is insufficient.

## Which orientation is measured?

The odd frequency is unchanged across the contact itself. The local
generator mean is conserved during its visit, the two electric weights
are unchanged, and the remaining exchange mean fixes O. Equivalently,
other disjoint edges commute with this pair's generator. Reversing the
order of the layers gives the transposed sweep because each layer is
symmetric. The conjugated mode has the same multiplier and encounters
the conjugated post-visit data in reverse order. The reader therefore
agrees at that contact. Changing which end or direction labels the same
bond only changes the stated reference convention.

Reversing **all generator signs** instead conjugates the measured
multiplier in the conjugated preparation. Sharp probabilities and odd
weights alone cannot calibrate that convention. The held interference
test supplies a relative phase sign independently. A common extra
per-marker phase per count also leaves every reported probability
unchanged. The comparison supplies no absolute rest price.

## A purity control and a held prediction

For a stationary mixture of lines with weights rₐ, linearity gives

    Z/p = exp(i L Eᵢ) Σₐ rₐ pₐ λₐ / Σₐ rₐ pₐ.

Since every pₐ is positive and the multipliers are distinct, modulus one
is equivalent to a single line **under the stationarity premise**.
Finite precision cannot rule out arbitrarily small mixtures. In all
five uniform mixture controls the upper modulus bound is below 0.708.
The single-line intervals all include one. Within each guide every pair
of angular intervals is separated by more than 0.00596 radians.

Use the inferred endpoint amplitudes aₖ = √pₖ exp(3i arg Zₖ). Select the
two lines j,k maximizing |Im(conj(aⱼ) aₖ)|. On a fresh copy prepare
their equal sum with relative factor i, using phases that make their
individual initial endpoint amplitudes positive. Holder 0 asks after
three sweeps whether the marker is back there. The prediction is
|aⱼ+i aₖ|²/2. A copy of the line label erases the cross term.
Conjugating the inferred phases alone reverses it.

| Preparation | Predicted | Simulated | Marked | Reversed sign |
|---|---:|---:|---:|---:|
| 3 holders, 0 | 0.620377–0.620389 | 0.620383 | 0.333333 | 0.046284 |
| 3 holders, +1 | 0.608029–0.608041 | 0.608035 | 0.326706 | 0.045376 |
| 3 holders, −3 | 0.507775–0.507788 | 0.507781 | 0.273424 | 0.039067 |
| 25 holders, 0 | 0.010032–0.010036 | 0.010034 | 0.103116 | 0.196198 |
| 25 holders, −1 | 0.002774–0.002777 | 0.002775 | 0.081166 | 0.159556 |

The receipt samples binary totals for 2⁴⁶ independent copies per bank.
Hoeffding and a union bound give simultaneous 99% coverage over three
rates for each of 59 lines and five mixtures plus five held returns.
Input probabilities are rounded to ten decimals with 10⁻¹⁰ extra
allowance. Since Z is real-linear in the rates, its maximum error on
the error box occurs at a corner. A disk of radius r about the inferred
Z gives angular error asin(r/|Z|) when r < |Z|. The code rejects an
unresolved denominator. For each held amplitude add the square-root
probability error to three times the angular error times √p. Combine
both radii before squaring. These bounds assume the stated isolation,
calibration and preparations. The stationarity and relative phase controls
were simulated, with no claim they were recorded in the original archive.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
.venv/bin/python -B -W error -m "$m.anchor_clock" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_anchor_clock"
~~~
