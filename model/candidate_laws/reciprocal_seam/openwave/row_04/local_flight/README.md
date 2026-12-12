# Can one distant electric contact count the packet?

**[Which end sent the packet?](../source_resolve/README.md)** Three contacts give the same radiation count. With the balancing charges fixed, observers 52 and 56 use three yes-or-no readings and one scheduled exchange to identify all six launch directions. On successful trials the packet test gives at least 96.45% probability of just the predicted quantum. Changing the balancing charges can make two launches indistinguishable again.

**Yes, if it can keep a coherent pointer through a long local readout.** On fresh simulated Level 1 copies, owners 52 and 56 use only their shared electric reading. After each nominated launch the two sign averages give at least **95.10%** probability of exactly one quantum in the predicted packet and none elsewhere. A thirteen-record stop gives at most **41.73%**.

[Design](DESIGN.md) · [Predictions](result.json) · [Replay](local.py) · [Independent checks](test_local.py)

## Which records?

Take the [catalogue receiver](https://ldc.floatingpragma.ai/catalogue.html#memory) from the [three-source test](../charge_release/README.md). This time use one [equal-visit preparation](../equal_visit/PROOF.md) per trial. The three strict contacts and 80-owner chart come from release `20261203-electric-seams-v1`, Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. All pointer readings are calculated follow-ups.

The source owners compare the nonblank stay flag. Every failure counts against launch rate. Every success enters the detector bank. After the flag no drive acts for 0, 1, 13, 150, 151 or 1,024 continuing local comparisons under [c3 and c6](../../../SPEC.md#declared-construction). The receiver then takes **52 pulses through another 1,019 records**. It measures an observable of the field at the start of this detector window. The couplings disturb subsequent evolution. Even a wait of zero requires the entire detector window.

| Source | Minimum distance in contacts | Flag rate | Packet alone, lower | Stop for 13, upper | Other strict source, upper |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1–3 | 9 | 0.06778% | 0.96466 | 0.19223 | 0.05257 |
| 10–11 | 7 | 0.12276% | 0.95469 | 0.23724 | 0.05203 |
| 25–66 | 7 | 0.15319% | 0.95106 | 0.41724 | 0.00283 |

The stop control skips only the specified wait, then resumes detector dynamics. A single missed comparison is inconclusive. For source substitution use the actual steady background with the programme for the nominated packet. **Contacts 0–3 and 0–4 are tied with 1–3** on these packet readings. Their face rows agree up to sign. A separate source report matters. Replacement by an identical packet remains invisible.

## Why one seam suffices

The [oscillator proof](../quantum_flight/PROOF.md) gives 26 lines. For contact j subtract the steady local background of the preparation. Then

    E(t) = Σ A(t,k) bₖ + conjugate terms,
    A(t,k) = Uⱼₖ √(κ/(2νₖ)) Rₖᵗ.

Every one of the **101 nonbridge contacts sees every line**. For the rational face operator L = area⁻¹ CᵀC, the [energy polynomial](../../row_13/radiation_exchange/PROOF.md) in x for the eigenvalues x² of 4L−L²/9 is irreducible of degree 52 after removing the null line. The replay checks the reduction at 331. Its polynomial in x² is therefore irreducible of degree 26. Each nonzero eigenvalue of L maps to a root of degree 26 and itself has degree at most 26. Thus all 26 nonzero eigenvalues are conjugate and distinct. A rational face row Cⱼ killing one eigenline would kill all its conjugates and also the constant line, making it zero. The four bridge rows are zero.

Hence 52 consecutive times give full real rank by the Vandermonde determinant on the distinct rotations and conjugates. Fewer times cannot span all linear quadratures. With a fixed smaller menu, displacing in a real direction perpendicular to its rows preserves every pointer statistic. This minimum concerns full linear access on one menu. Other charts require their own test. A repeated frequency can leave a dark combination.

Consecutive times are ill conditioned. We fixed [52 spaced instants](result.json) by pivoted QR on simulated vacuum quadratures, independently of the launches. The same choice can use successive largest residual diagonal pivots of the vacuum Gram matrix. This sampler's minimum singular value is 0.04886.

## Calibrate a local probe

At the chosen times couple the same pointer by exp(−i wₜ E(t) Z/2), starting in +X. Do not read it until the end. The electric commutators are scalars and Z² = I, so time ordering adds only a common phase. The terminal X sign has mean ⟨cos(Σ wₜ E(t))⟩.

On separate vacuum copies measure G = Re AA† and J = Im AA†, and Cₙ with entries G(t+n,u). For lag l write v(l) = ⟨E(l)E(0)⟩. A single weight ¼ gives contrast B = exp(−v(0)/32). Two such weights give D = exp(−(v(0)+Re v(l))/16), so Re v(l) = 32 log B − 16 log D. A deterministic kick exp(−i E(0)/4) shifts the later mean by Im v(l)/2 by the commutator. Negative lags use conjugation. Stationarity reduces the calibration to lags through 2,043.

Separately prepare the two definite histories a,b by a booked exchange of lower and upper stocks and its return around interval one or two respectively. Record the contrast h of the two electric means at the 52 instants starting at release. The first differences occur after 2, 1 and 1 records respectively, at −73943/237202020, 1/891 and 209/82620 in thirds. These are ensemble means on separate copies. The forecast Cₙ G⁻¹ h agrees with held sharp traces from direct real field evolution to better than 10⁻¹⁰.

Let V take real pulse weights to A†w, using real inner products. Then G = VᵀV, h = 2Vᵀ(a−b), Cₙ = VᵀRⁿV and −J = Vᵀ i V. Choose W with WGWᵀ = I and form

    x = unit(W Cₙ Wᵀ W h),      y = unit(−W J Wᵀ x).

Thus V Wᵀ maps x and y to f = Rⁿ(a−b)/‖a−b‖ and i times f. This is the [source theorem's](../equal_visit/PROOF.md) one-quantum direction. Only the three local matrices and h enter `calibration`. No spatial waveform, inter-copy mixing or source qubit is needed.

## Two binary averages

Choose a uniform real unit vector u in the x,y plane on the first bank, in its 50-dimensional orthogonal complement on the second. Set w = √t Wᵀu. Draw t ≥ 0 with densities proportional to exp(−t/2)|1−t| and exp(−t/2) respectively. Flip the first sign when t > 1. Above 40 skip the coupling and score a fair sign. Call the averages S₁ and S₀.

Without the cap, (8 exp(−½)−2) S₁ is the probability p of one quantum in f, allowing other radiation. Similarly 2 S₀ is the mean vacuum probability q in a uniformly random orthogonal complex mode. Uniform phase gives exp(−t/2)Lₘ(t) on occupation m. The radial integrals then project onto m = 1 and 0 by Laguerre orthogonality. The [number check](test_local.py) integrates the pointer signs directly. The replay uses the equivalent projector formulas. Both coherent branches have the same displacement g outside f. Its squared projection onto a random mode is ‖g‖² times a Beta(1,24) variable.

For **any input** complete f to a random orthonormal basis. Each of the other 25 modes has the same mean vacuum probability q. A union bound in each basis and averaging give

    p − 25(1−q) ≤ Pr(exactly one in f and none elsewhere) ≤ p.

Adding an orthogonal quantum to a perfect packet keeps p = 1 but gives q = 24/25 and a zero lower bound. Any classical mixture of coherent signals has p ≤ 1/e. Marking the charge path gives p below 0.019 including errors. These are ensemble inferences.

## Resolution and scope

Allow each sign mean 0.00020 error plus 0.00016 for calibration. The cap costs at most 82 exp(−20) on p and 2 exp(−20) on q by integrating the absolute weights. Each also loses 10⁻⁸ for numerical comparison. The displayed endpoints apply these tolerances around the predictions. Hoeffding and a union bound suffice with 444,091,816 successful copies per bank for 99% coverage across the 36 nominal means alone. No such trial bank was collected. Calibration and controls cost extra.

A sufficient calibration condition assumes each G,J,Cₙ and h entry within 10⁻¹², preserving symmetry and skew symmetry, stable background subtraction and ideal couplings. Assume mean total occupation ≤ 2 for this error extension. The three calculated means are below 1.031. Exact calibration needs no occupation bound. This demanding precision concerns the reconstructed entries.

Pass to physical real coordinates by V⁻¹. Matrix errors have norm at most α = 52·10⁻¹²/0.047² < 2.5·10⁻⁸. The contrast norm exceeds 0.14, hence its relative error is at most √52·10⁻¹²/(0.047·0.14) < α. Up to a common orthogonal convention whitening now uses B = (I+ΔG)⁻¹ᐟ² with ‖B−I‖ ≤ α. The unnormalized first vector is B(Rⁿ+ΔC)B² times the perturbed contrast. Its relative change is at most (1+α)⁵−1 < 8α. Normalizing costs at most a factor two. The second uses B(i−ΔJ)B and the first unit vector, giving normalized error at most 42α. Rotate the first vector to its perturbed version and then rotate the second while fixing the first. The operator change is at most 16α+(16+42)α. Including the final whitening factor, uniform draws couple within 80α before multiplication by √t.

For a Weyl argument error δ, the expectation changes by at most ‖δ‖(√10+√t). The first term follows from Cauchy and the quadrature square bound 4⟨N⟩+2. The second is the Weyl product phase. Thus the worst change is below 80α(√400+40) < 0.00016. Extra invisible channels or drift beyond the assumptions require separate tests.

This strengthens local detection of **freely evolving radiation**. It relies on c1–c6, matched trials and a supplied long coherent local probe. Free material motion and independent physical calibration remain open. No forecast change follows.

From the research root use the model environment. Add `--archive` to the first command for a mounted check.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.local_flight
python -B -m "$m.local"
python -B -m pytest -q --pyargs "$m.test_local"
~~~
