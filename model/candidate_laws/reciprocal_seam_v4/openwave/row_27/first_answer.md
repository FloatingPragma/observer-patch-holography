# The first matching answer changes time at fixed measured stress

**291 can distinguish two releases by when a tag is recognized.** On the same Level 4 contacts the mean time to the first match changes by .13642 local records between ψ and its complex conjugate. Their unmonitored pair-sign means agree at **every** count, even after the tag is sent. Omitting the earlier searches still distinguishes the two releases at count five. The time of recognition therefore carries information beyond these stress readings.

[Experiment](first_answer.py) · [Rates](first_answer.json) · [Native checks and integer proof](test_first_answer.py) · [Stationary sources](../row_26/stationary_pair.md) · [Independent beats](word_beat.md)

## 2a · One emission and an answer time

Use the same Level 4 follow-up on 291–290–481–483–480, fixed exterior, alignment and A origin. The receipt gives the chart, manifest and source digest. A serves 01,23 and B serves 12,34. The prepared copies, single-address sends, four agreed bases and continuing records including waits are supplied. No one changes the contact turns.

At release choose one of the twelve rays uniformly. On 290 replace the colour by that ray. On blank trials replace it by the uniform colour instead. On 291 ask whether the same ray is present at counts 1,3,5,… after A. Keep all outcomes. After a miss preserve coherence on the two-dimensional complement. Stop at the first yes or at the specified deadline.

The first check succeeds with probability 2/3 on the tag and 1/3 on the blank, for every preparation. In fact averaging the ray against the original receiver gives 1/3, while its overlap with the new tag is one. The balanced contact averages these two contributions and the commutator drops out. A single yes cannot identify the signal. The difference between trials establishes influence of the emission.

| Source | First yes at 3 | First yes at 5 | Mean first-yes count |
|---|---:|---:|---:|
| Correlated reference | .111574 | .044451 | 4.18683 |
| Uniform colours | .111111 | .043981 | 4.20988 |
| Random odd pair | .112500 | .046586 | 4.04927 |
| Y | .114583 | .051172 | 3.81303 |
| ψ | .114583 | .027067 | 4.00505 |
| Conjugate ψ | .114583 | .040598 | 3.86862 |

The displayed means use the deadline below, within .000018 of the unlimited means before display rounding. The two conjugate launches differ at count five by over .01353 in probability per trial despite identical first two bins. This already excludes explaining either by adding an independent nonnegative whole-bin delay to the other. Since the first probability is positive and unchanged, such a delay would have to vanish with certainty.

### No earlier measurements required

On a separate set of tagged releases read 291 **only once**, at count five. The ψ hit probability minus its conjugate is exactly −√11/256. At counts one through four this difference is zero. The blank gives 1/3 at every single stop since the chosen ray is then independent of the entire evolution.

For the proof use the integer vectors X,Y of the [launch table](../row_26/score_clock.md), before normalization. The two inputs differ by i√11(YXᵀ−XYᵀ)/60. Trace out 290. For a single reading after the reset, one copy of the chosen projector enters the send and one enters the receiver. Their mean tensor square is (I+Swap)/12 by the [four bases](../row_26/mechanical.md). The identity term has zero contrast. The test propagates the nine matrix-unit terms of Swap through all simultaneous contacts with Gaussian integers. Two turns per count cost a denominator four for the density update. The test checks the resulting integer identity at five.

**Why the stress comparison misses it.** Before sending, both preparations are stationary with o=1/3 and i=2/3. For unmonitored sign comparisons after the send the colour ray averages to I/3 at 290. The experiment still uses the same tag. Only the test of a sign is independent of its name. Track the difference d(P) of expectations of all 120 permutations P. One contact S updates it by

    2 d_new(P) = d(P)+d(SPS)+i[d(PS)−d(SP)].

For each of 120 A origins the integer test checks every pair swap before A and before B, and after any one extra isolated neighbouring turn at either origin. Every difference is zero. The sweep acts on a space of dimension at most 120. Cayley–Hamilton extends these zeros to all later origins. This covers the [eight sign means](../row_26/contact_tensor.md) on fresh unmonitored copies. Other correlations can differ. Selecting a ray or conditioning on a previous miss does not preserve this equality.

### Finite time budget

Let U=BA and T=QU with Q the receiver miss projector. B commutes with Q, so checking immediately after A gives the same survival. The space with no copy of the chosen colour anywhere is invariant. On its complement the test verifies

    ‖T¹²⁸‖² ≤ ‖T¹²⁸‖²_F < .016

by squaring the Gaussian integer blocks of 4T in each colour inventory. The tag lies entirely in this complement. Hence a hit eventually occurs with probability one. The chance of missing 512 checks is below .016⁴.

With N=512, choose K uniformly from 1 through N. Record the probability q of still missing after K checks. The first-yes count with a timeout valued at 2N+1 has mean 1+2Nq by summing survival probabilities. The code doubles the survival sum rather than sampling a long tail. The excess of the unlimited tag mean over this mean is at most 256·.016⁴/(1−.016) < .000018 by grouping the remaining stops in blocks of 128. Each raw rate is stored in units of 10⁻¹⁰. Absolute error 10⁻⁶ on q plus rounding and tail costs less than .001043 count per arm. The archive supplies the contacts. The stated precision and observation horizon are requirements on the replay.

### A sign reversal and an independent control

Mix a fraction t of either alternative into the correlated reference. One alternative is 1/16 ψ plus 15/16 reference, the other 1/16 ψ plus 15/16 uniform. Forget all labels. Both have the **same** eight sign readings and directional stress slopes, with δo=0 and δi=1/48. Thus the two equal shell means change by M=1. Yet the mean first-yes count has slope **−.01136** in one case and **+.01024** in the other. The stated errors preserve both signs.

As a control without replacement, have 290 phase the same ray by −π/6 or +π/6 instead. Subtract the two timeout means in this order. The fraction with no chosen colour may now be nonzero but is unchanged by the pulse sign. It cancels exactly, including at finite deadline. The signed timing difference changes by +.13652 counts for Y minus random odd and −.36483 for ψ minus reference, both at positive M. The four-rate error is below .00418. Phase choice and contact dynamics can alter **when** an answer occurs even with identical ultimate success probabilities.

## 2b · What this tests

If the [equal-shell conditions](equal_shells.md) hold, the two M=1 directions predict the same change in log spacing κ/2 and the same change in bend κ(√15−2√3). A common nonzero conversion from either of these to the first-match slope fails. The colour send can disturb the source, repeated searches intervene, and recognition is distinct from an identified first light arrival. Neither a proper duration per count nor a bearing has been measured here. Any use of this clock needs an independent way to remove the material and detector contributions.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.first_answer"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_first_answer"
~~~
