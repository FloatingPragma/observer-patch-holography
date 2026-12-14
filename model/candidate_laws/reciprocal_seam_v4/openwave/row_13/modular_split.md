# What does it cost to agree that a mobile group has split?

**One end contact can bound the change in a conserved response caused by leaving a split record.** The bound uses the modular charge of a binary reading, calibrated on an unmarked copy. Even all three pointer reports together can miss part of the change. Neither comparison fixes an absolute rest energy.

[New readings](modular_split.json) · [Replay](modular_split.py) · [Tests](test_modular_split.py) · [End contact](split_mark.md) · [Conserved response](slot_floor.md#what-does-leaving-a-record-change)

## Release and recording rule

Use the [two mobile lines](../row_14/mobile_charge.md) on each of N and P, including all mixtures and superpositions, after any free number of sweeps and at any of the four offsets. These are prepared simulations on the ten active holders from 1557806147 to 1557806862, with companion 1557806145 parked. The Level 202 guide of radius 7,904 comes from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep the electric writes and waits and the same fixed exterior and faces. No intervening measurement is made before the chosen stop.

Ask the [binary question S](singlet_cuts.md#an-extra-question-for-the-holders) of whether the nine can be divided into two contiguous colour singlets. This is a supplied coherent apparatus. At the chosen count it couples only to S and leaves alternatives inside each answer untouched. With Q = I−S, its action is

    ψ → Qψ ⊗ a + Sψ ⊗ b.

The unit pointer vectors include every exterior record and environment. Use fresh trials. Randomly interchange a,b on half of them and retain the setting for interpreting pointer reports. Average over both settings and all outcomes when reading the guide. Compare with the identical release without the pointer.

Tracing the pointer multiplies the off-diagonal terms between S and Q by the real part of ⟨a,b⟩ after that average. Define λ = 1−Re⟨a,b⟩ in [0,2]. **Every subsequent guide mean changes by λ times its change under a perfect unread copy** with orthogonal a,b. This identity follows by expanding the two terms. For λ>1 it is a linear identity, not a probabilistic interpolation. Omitting the random interchange requires a real overlap or separate control of its phase.

## A modular charge at the end

At the next scheduled exchange of 1557806850 and 1557806862, including the current visit if due, read the odd frequency immediately before exchange. Use the unmarked frequency p from the matched launch as a faithful reference. Its two modular values are −log p on odd and −log(1−p) otherwise. With q the new odd frequency, the mean change is

    ΔK = (q−p) log((1−p)/p)  nats.

This is exactly the entropy derivative of the end record at the blank under admixture of the marked trials. Both signs of sufficiently small *probability* variations are allowed at p. The physical admixture fraction itself is nonnegative. The reading omits the rest of the guide and the controller. Choosing an unrelated fair reference gives zero modular charge change for the same data.

Measure F on separate copies by the [stationary duration comparison](steady_floor.md#what-the-observers-measure) over the four matched continuing counts. The calibrated lower bounds below use the [full inventory calculation](slot_floor.md) with its numerical spectral allowances. Any additive constant per inventory cancels.

| Mobile release | Blank p | Odd increase for perfect copy | ΔF for perfect copy, radians | Bound from the end alone |
|---|---:|---:|---:|---:|
| N | .061 to .102 | .120 to .168 | > .109 | ΔF ≥ .216 ΔK |
| P | .061 to .102 | .138 to .273 | > .077 | ΔF ≥ .094 ΔK |

For every listed blank the log odds lie between 2 and 3. Thus e.g. ΔK ≤ 3 × .168 λ on N, while ΔF ≥ .109 λ. This proves the last column including λ=0. The [frequency replay](split_mark.json) uses the two pure lines and their equal sums with relative phases 1 and i. The new checks bound both sides of each range by the two principal minors on the line span. They allow .00002 absolute error per reported probability, four times that for a reconstructed matrix and twice again for a difference. For an additional measured pair p,q at this precision, clip the estimated p to the stated interval. The inferred ΔK has error below .00034 since the log odds derivative has magnitude below 20 and |q−p| ≤ .546. Deduct this error before applying the lower bound.

A control with a certain split undergoes no such change. At the recording instant S itself and every simultaneous sharp placement and electric report commute with S. Their entire joint distribution, and every entropy computed only from that distribution, stays unchanged even on the low launches. The subsequent exchange sign supplies a different question.

## What agreement alone forces

Calibrate the two pointer output distributions by supplying definite alternatives, at a fixed setting. Let T denote their total variation distance, half the sum of absolute probability differences. Any pointer measurement obeys

    T ≤ √(1−|⟨a,b⟩|²),    λ ≥ 1−√(1−T²).

Indeed the difference of the two rank-one projectors has just two possible nonzero eigenvalues, ±√(1−|⟨a,b⟩|²). The sum over outcomes favouring the first defines one effect bounded by the identity. Thus distinguishability costs at least this much loss of coherence on the specified instrument. More copies of an existing classical record need not cost more on the guide.

With the full conditional output distributions p₀,p₁ there is a stronger bound. Resolve the inner product ⟨a,b⟩ into a sum over the detector effects. Cauchy–Schwarz for each effect gives

    λ ≥ 1 − Σᵧ √(p₀(y)p₁(y)).

This is sharp from the classical table alone. Take pointer amplitudes equal to the positive square roots of those probabilities. The opposite signs on one entire vector attain the corresponding upper bound with a plus.

For three classical reports A,B,C suppose A and C are conditionally independent given B and the binary answer S. Work at one fixed setting or include the setting in the conditioning. The classical joint law with S is available because the two material sectors are orthogonal. Then

    I(A:C|B) ≤ I(S:A|B) ≤ I(S:ABC) ≤ T H(S) ≤ T log 2.

The first step expands I(A:SC|B) in two orders. For the last bound, the two output distributions share mass 1−T. A coin independent of S can choose that common output or, with probability T, the remaining distribution. Revealing the coin can only increase information. Thus the conditional mutual information divided by log 2 is a conservative substitute for T. This is a statement about classical pointer records, separate from a quantum thermal-buffer identity.

### Controls that separate the readings

Use three fresh binary pointers, each right with probability .9 given S, and amplitudes equal to the positive square roots of these conditional probabilities. Then T=.944, forcing λ>.67 and ΔF>.0730 on N or >.0515 on P. The product overlap is .6³=.216. Thus the full conditional table guarantees λ ≥ .784, giving **ΔF > .08545 on N and > .06036 on P** even without pointer phase information. Giving the second vector an overall minus sign leaves **every joint pointer probability unchanged** but takes λ from .784 to 1.216. On the first line at offset zero the predicted contrasts are

| Guide | I(A:C given B), nats | Odd frequency, positive / negative overlap | ΔK, nats, positive / negative overlap |
|---|---:|---:|---:|
| N | .061905 | .186189 / .249913 | .298191 / .462500 |
| P | .060749 | .239157 / .316117 | .307677 / .477213 |

If all three receive a perfect copy, B already knows S and the conditional mutual information vanishes despite λ=1. Conversely, give A and C the same independent fair coin and B another fair coin, without coupling to the guide. This violates the conditional-independence hypothesis, gives log 2 nats and changes no guide reading. Agreement has to concern a verified common answer.

The [separation floor](slot_floor.md) concerns inputs wholly in the split space. An unread pointer leaves both outcomes present. This detector bounds a disturbance of the stationary mean, without identifying a breakup work, a modular temperature, the stress of a proper region or a mass in physical units.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$p.modular_split"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_modular_split" "$p.test_split_mark" "$p.test_slot_floor"
~~~
