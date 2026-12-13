# Can observers detect the earlier alternative without writing down its charge?

**Yes. Changing the sign of a phase pulse at one holder changes the probability of finding the three groups one sweep later by over 5.1 percentage points.** A second test addresses a particular charge arrangement. Its later response is stronger for the selected arrangement than for the other five combined. These are responses to an intervention. A calculation treating the unobserved alternative as a definite earlier event can give a negative answer.

[Simulated frequencies](group_pulse.json) · [Calculation](group_pulse.py) · [Independent input pulse checks](test_group_pulse.py) · [Two recorded tags](recorded_groups.md)

## Two ways to ask

Use the same [four lines](low_four.md) on ten holders from 1557806147 to 1557806862. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the contacts. Keep all electric writes, zero exterior and parked faces. Choose any initial count on the matched continuing records. Apply a supplied phase at that boundary, including erasure of any temporary comparison. Allow four further counts of ordinary motion including waits. Read once. Use fresh copies for the two signs.

The final detector asks for three consecutive groups of three, each with two positives and an even exchange sign. Call this T. An ordered triple of charges j specifies Tⱼ. Before the sign test the same three charge totals alone specify Bⱼ. Each total in thirds is +2 or −1. On three occupied seats either total forces exactly two positives. The six j are the orders of (2,−1,−1) or (2,2,−1).

1. At the last holder apply +i or −i whenever it holds either weak label U or L. Leave all three positive labels alone. The final T rate with +i exceeds that with −i by **more than .051**. Copy the weak versus positive bit before applying the pulse and the difference is exactly zero.
2. Choose one of the six j uniformly, independently of the release. Apply +i or −i to Bⱼ. This takes a coherent comparison of group charges, with no colour sign asked at the first time. The difference for Tⱼ exceeds **.0064** per attempt. Subtract the difference for the other five T results combined and the remainder exceeds **.0052**. Keeping the earlier [thirteen-outcome record](recorded_groups.md) makes both differences zero.

A replacement by an independent second trial unaware of the sign also gives zero. The pulse changes no initial position, charge or exchange-sign frequencies. A perfect mark kills the effect because every retained branch then gets a common phase. The two controls use different marks. In the second test a failure of the layout is one branch, which need not fix the last holder's label in the first test.

## Which correlation is measured?

For pulse projector P, final effect Q and free sweep U, put b = Uv and c = UPv. The observed rate is the squared norm of Q[b + (exp(iθ)−1)c] for these projectors. Subtract the rate at −θ. The difference is

    −4 sin(θ) Im ⟨b, Qc⟩.

The two pulse signs recover twice the slope at zero by taking θ = π/2. The same response scales down continuously for weaker pulses. The pulse apparatus and phase reference are supplied. The claim assumes no other influence of the setting on the final detector.

**Why the real part is not a repeat probability.** Choose j uniformly again, now with the stronger projector P = Q = Tⱼ at both times. Let r be the probability of actually recording the selected Tⱼ twice, and p₀, pπ the final rates of that selected answer with no first record and either no pulse or a phase reversal. Expanding the norm gives

    Σⱼ Re ⟨Uv, Tⱼ U Tⱼ v⟩ = 6 [r + (p₀ − pπ)/4].

At each of the four offsets the left side can be below −.0069 or above .027 depending on input. The actual sum of repeat probabilities 6r stays positive. Thus the response requires interference between the alternatives, and the two-record trial includes the disturbance of making a record. Neither measurement certifies retention of a particular unobserved constituent history.

## Checks

Each row contains billionth-unit frequencies on the four columns and the normalized sums of each pair at relative phases 1 and i. The [reconstruction](spare_rank.md) bounds the effects for every input, including mixtures. Whole sweeps before the pulse rotate inputs within the four lines. After it the full guide is used. Allow .00001 per reconstructed effect as in the [four-line checks](low_four.md), twice this for simple differences, four times for their difference and nine times for the real sum. This assumes calibrated turns and readout. Pulse settings were explored on this apparatus.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_group_pulse"
~~~
