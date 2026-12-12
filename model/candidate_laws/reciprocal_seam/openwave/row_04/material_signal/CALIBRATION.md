# Can the three pairs read their own stationary prices?

**Yes.** On fresh copies of the ordinary three-opening experiment the owners compare two charge signs and what one pair pays to exchange its upper and lower. The third pair gives no report. A random delay of at most 320 continuing records separates the steady part from the passing waves. The six price estimates predict the first mixed half turns at **383, 645 and 459**. A useful delivery may require a later odd half turn.

[Signed bills](calibration.json) · [Exact acquisition](calibration.py) · [Independent checks](test_calibration.py) · [Signal comparison](README.md#keep-the-third-birth)

Use the three contacts from observer 0’s complete Level 1 enrolment, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Their locations and orientations are archived. The readings below are simulated follow-ups. Use [c2–c6](../../../SPEC.md#declared-construction), both coins, all eight charge words and the [change from zero field](../../row_23/released_onset/PROOF.md). The initial mean electric change and face flux are zero. This reference concerns changes at the openings. It makes no assertion that the absolute pre-existing charges vanish.

## How to read a price

Number 1–3, 10–11 and 25–66 as contacts 1, 2 and 3, lower owner number first. The first endpoint started with the double. Write xᵢ = 1 if its lower moved and 0 otherwise. At release the three independent fair choices write 3xᵢ on their respective seams. Charges are in thirds. The [quiet rule](../WeakRelease.lean) preserves each sign Zᵢ = 1−2xᵢ. No intermediate pulse, charge marking or further strict service occurs.

Choose K by 80 fair tosses on a separate controller. At count 4K, holders i and j read Zᵢ and Zⱼ. On the diagonal only j participates. The reader at j now books one full swap. Its shift is 3Zⱼ. Measure the field work Bⱼ of this terminal operation. To obtain the mean bill, difference the average field work just after and just before the operation on matched fresh copies, keeping the same charge signs. No joint measurement of incompatible fields is needed. Equivalently use signed means on seam j and its incident faces on separate matched copies. The [complete field square](../../row_13/gradient_release/README.md) gives the local formula

    V = E − C A⁻¹ Φ / 6,
    Bⱼ = 1/2 + Zⱼ Vⱼ / 3.

Here E is the signed electric reading, Φ is magnetic flux, C the oriented face boundary and A the diagonal area matrix. The formula follows by differencing (EᵀE + ΦᵀA⁻¹Φ − EᵀCA⁻¹Φ/3)/18 under the known shift. Unchanged terms and the vacuum cost cancel. Engineering the swap, clocks and charging the reader are outside this field bill. The work test is destructive and uses different copies from the signal comparison.

Keep a sum of Bⱼ−1/2 in each sign bin divided by **all attempts**, including those in the other bins. Brackets denote this average over signs and chosen delays. Compute

    Ĝᵢⱼ = −2 ⟨Zᵢ Zⱼ (Bⱼ−1/2)⟩,
    bⱼ = ⟨Zⱼ (Bⱼ−1/2)⟩,
    ĥⱼ = bⱼ − (1/2) Σᵢ≠ⱼ Ĝᵢⱼ.

Use the diagonal trial for bⱼ. Every receipt bank has zero-based i,j followed by the ++,+−,−+,−− bin contributions. Divide those, G, h, immediate and errors by `unit`. The production calculation reads the prior receipt only for provenance and contact identification. No stationary price, response frequency, delivery score or preferred appointment is read from it.

| Receiving pair | Mean bill | ĥ | Ĝ with 1–3 | Ĝ with 10–11 | Ĝ with 25–66 |
|---|---:|---:|---:|---:|---:|
| 1–3 | .082879641 | .417120359 | .834240719 | .049267437 | .029231937 |
| 10–11 | .130779673 | .369220327 | .049267437 | .738440653 | −.041110391 |
| 25–66 | .138259159 | .361740841 | .029231937 | −.041110391 | .723481682 |

## Why the delay isolates stationary work

On the whole chart let P project the electric seams onto gradients, and e be an optional fixed incident gradient. The steady field is e plus 3P applied to the three writes of unit size xᵢ. Restrict P to the three contact indices to obtain G. Subtracting the work at x = 0, the steady price is

    W(x) − W(0) = Σ hᵢ xᵢ + Σᵢ<ⱼ Gᵢⱼ xᵢ xⱼ,     hᵢ = eᵢ/3 + Gᵢᵢ/2.

This follows by squaring the gradient and using P² = P. In the comparison here e = 0. In either case the cross price and each single change are independent quantities the reader can check.

For one optical mode with squared frequency parameter λ of C A⁻¹ Cᵀ, the c2 recurrence has cos θ = 1−λ/18. Given zero initial mean flux, Eₙ = E₀ cos((n+1/2)θ)/cos(θ/2). For n ≥ 1, Vₙ = (Eₙ+Eₙ₋₁)/2. Consequently Vₙ = E₀ cos(nθ) including n = 0. The binomial choice averages each cosine to the real part of [(1+exp(4iθ))/2]⁸⁰. Its absolute value is at most |cos(2θ)|⁸⁰.

The [exact chart bound](../released_memory/PROOF.md#a-chart-certificate-with-one-positive-calibration-wait) gives 1 < λ < 9 on the optical subspace. The replay rechecks the rational LDL pivots. Therefore 1/2 < cos θ < 17/18 and |cos 2θ| ≤ 127/162. All gradients pass unchanged. By orthogonal decomposition the averaged map is P+R with operator norm of R bounded by

    ε = (127/162)⁸⁰ < 3.5 × 10⁻⁹.

Write M for the restriction of P+R to the contacts. The averaged Vⱼ/3 for a fixed word is eⱼ/3 + Σ Mⱼᵢ xᵢ. Since ⟨Zᵢ xₖ⟩ is −1/2 for i = k and zero otherwise, the reported Ĝ equals M before rounding. Likewise bⱼ equals eⱼ/3 plus half of the row sum of M. Thus ĥ differs from h by Rⱼⱼ/2. The third choice disappears by averaging, without discovering it.

Use exact toss probabilities and assume each unconditioned bin contribution is accurate to 10⁻¹⁰ before rounding to 10⁻¹². Put η = 1.005 × 10⁻¹⁰. The G error is at most ε + 8η and the h error at most ε/2 + 10η. The latter uses the two possible diagonal bins for b and half of each of two off-diagonal errors. Both are below **10⁻⁸**. The exact recurrence scales the seam and flux integers together by three times the least common multiple of all corner counts per step. It sums the binomial weights as integers and only rounds the final bin values. No physical sampling accuracy is claimed. The work means are unbounded and would need their own calibrated uncertainty.

## Controls and scope

At zero wait the same reader returns the identity for Ĝ. No cross price is then visible. With the actual weighted appointments, the three rounded 6π/|Gᵢⱼ| values above remain fixed throughout the 10⁻⁸ price intervals. A changed background is a different test. Keep the three doubles and three vacancies but add compensating colours at 0, 2, 4, 5, 6, 7, 8, 9 and 12, uppers elsewhere, and use the balanced stationary gradient. The independent calculation changes all three h estimates by more than .24 while preserving all mixed prices. Using Gᵢᵢ/2 alone to predict a single turn presupposes the zero reference. With an unknown gradient use the separately read h.

A permanent location mark would give all the same prices and destroy a coherent return. The field measurement needs the [separate phase comparison](README.md) to test delivery. The same distinction applies to the [charged work clock](../../row_23/charge_clock/README.md). A field price can predict a response scale on the specified stationary phase convention. These bills do not identify a change of intrinsic strength or free travel of a lower.

From the research root, omit `--mounted` for the bundled chart.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_04.material_signal
.venv/bin/python -B -W error -m "$p.calibration" --mounted
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$p.test_calibration"
~~~
