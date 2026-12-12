# Can two releases calibrate each other?

**[Can one distant contact count the travelling packet?](../local_flight/README.md)** After a successful launch, observers 52 and 56 sample their shared contact 52 times over 1,019 more records. Across three sources and six waits, the calculated chance of exactly one quantum in the expected packet and none elsewhere is at least 95.10%. A packet stopped for thirteen records gives at most 41.73%. The test needs precise calibration and many successful copies. Several origins give the same packet reading. The charge stays home.

**Yes, within a calibrated passive receiver.** On all 8,605 launching contacts, four yes/no cells and independent copies suffice to predict at least **94.46%** probability in one common single-quantum direction with nothing elsewhere. No receiver needs the waveform, a coherent input or a relative phase setting. When one release precedes the other by thirteen continuing comparisons, the squared overlap of the inferred directions falls below **0.886**. This second test matters. Two identical stopped packets would pass the first.

[Exploratory plan](DESIGN.md) · [Calculated readings](result.json) · [Replay](reference.py) · [Number checks](test_reference.py)

## Source, clocks and costs

Use the two source owners, the nonblank stay flag and all failed trials of [the source](../equal_visit/PROOF.md) and [its trials](../equal_visit/trials.json). A fresh source is prepared on each copy. The receiver compares corresponding radiative ports of complete components. Its appointment is specified by the number of continuing free comparisons since each source's own flag. For each n, use independent trials at ages (0,0), (n,n) and (0,n). Launch earlier for the older input and read both together once. Keep the first eligible flags in predeclared copy order. No click may select a source. Clock matching, repeated preparation, inter-copy alignment, balanced lossless mixing over all modes, vacuum in unused inputs, full collection and ideal threshold cells are supplied.

The two sharp amplitudes are a = Rd and b = d. Write s for their common squared norm, L = a†b, x = s − Re L and D = 1 − Re exp(L−s). The flag probability is D/4 and the conditional vector is the coherent difference (|a⟩−|b⟩)/√(2D). Its vacuum cancels. Its one-quantum part is along f = (a−b)/√(2x) with weight exp(−s)x/D. At age n each arm rotates by Rⁿ. Reversing the current negates both. The replay rebuilds all four charts, checks the original archive and manifest pins, and checks both predicted weights against the previous receipt.

Of 8,974 contacts, 369 bridges never launch. Uniform over all addresses, the mean flag probability is 0.00151171 and the mean probability of two independent flags on the same contact is 0.000002713. For a nonbridge with flag rate r, taking ceil(4/r) copies in parallel gives at least 90.84% chance of two flags by the binomial law. Two staggered batches give at least 96.37% chance of at least one in each. This costs 1,563 to 30,460 copies **per batch**, and requires prompt flag routing or matched common delays. Serial reuse with storage is a separate assumption. The probabilities below are predictions for new trials. No such copy bank or readings are present in the archive.

## Four threshold cells and no reference wave

Mix two independent flagged inputs equally into sum and difference ports. Divide each again equally to two cells. Also run each input separately through the same four cells with vacuum opposite. For the paired trial let A mean exactly one cell clicks, B two on the same side, C exactly one on each side and M any remaining two-sided pattern. Form S = 3A − B − C + M from their frequencies.

For N positive quanta on one side, the chance of one click is 2^(1−N). For both sides occupied, the chance of C is 2^(2−N). Hence the expected score at given output occupations is (2^(3−N)−1) times +1 for all on one side and −1 for both occupied. Vacuum scores zero. **Every three-quantum contribution cancels**, irrespective of phase or mode. N ≥ 4 contributes at most its probability in absolute value.

For N = 2 this is exactly the parity of the difference port. Conjugating that parity through the balanced mixer swaps the two inputs. Write ρ₁ and σ₁ for the unnormalized one-particle blocks. Independence gives the total-two score as T = Tr(ρ₁σ₁) plus cross terms between the (0,2) and (2,0) sectors. Positivity bounds their absolute sum by P₀₂+P₂₀. The total-one contribution is 3(P₀₁+P₁₀). With v the sum of both single-input vacuum probabilities and H an upper bound on P(N ≥ 4),

    S − H − 3v ≤ T ≤ S + H + v.

Obtain H from the two single-input histograms. For one input let rⱼ denote j of four cells clicking. With m positive quanta, r₁ = 4^(1−m) and r₂ = 6(2^m−2)/4^m. Two or more quanta click at least two cells with probability ≥ 3/4. Three or more click at least three with probability ≥ 3/8. Thus with b₂ = 4r≥₂/3 and b₃ = 8r≥₃/3 use

    H = b₃(ρ) + b₃(σ) + b₂(ρ)b₂(σ).

The one-quantum probability q of the second input satisfies

    r₁ − r₂/3 ≤ q ≤ r₁ − r₂/3 + (r₃+r₄)/3.

Substitute the occupancy formulas above. For m ≥ 3 the lower expression is nonpositive and the upper is (2^m−4)(2^m−8)/(3·4^m) ≥ 0. For m = 0,1,2 both are exact. With total variation ε = 0.0005 per histogram, widen S by 4ε, each tail event by ε, v upward by 2ε and q endpoints by 4ε/3. Use adverse endpoints. The raw interval for T divided by q measures the probability in the calibrated reference direction when σ₁ is rank one. Its upper bound is also capped by the signal's nonvacuum fraction.

**Even without a calibrated direction**, T/q cannot exceed the largest eigenvalue of ρ₁. This follows by averaging over the orthogonal directions in σ₁/q. Thus the matched comparisons alone certify one dominant direction at each age. In staggered trials T is at least the product of those two dominant weights times the squared overlap of their directions. Divide the staggered upper endpoint for T by both matched lower bounds to constrain this overlap. This requires reproducible marginals across all three settings. A fixed unknown rotation common to both detectors is invisible. Identifying the direction with the specific predicted f additionally uses the source derivation.

For the prediction, the replay sums all sixteen coherent products. Each dark cell contributes only its vacuum factor. Each clicked cell adds exp(z)−1 with z the inner product of the two corresponding cell amplitudes. An independent number expansion checks this sum. For an arbitrary relative phase, the total-two score remains T and no input has vacuum. The exact higher-sector mass is 1−p₁²−2p₁p₂ with pⱼ = exp(−s)(sʲ−Re Lʲ)/(D j!). Apply the interval above to both extremes of S = T ± this mass. This covers arbitrary global phase changes of either input across trials. Mode-dependent changes or correlated sources require fresh checks.

## A separate one-power receiver built from sharp histories

Start with sharp single stocks (5,4) or the reverse and the same stationary background. A booked exchange and return write ±3 and undo it. Place the exchange pair around interval one on one fresh copy and interval two on another. These give precisely a and b after two intervals. Balanced differencing gives (a−b)/√2 = √x f. Combine M such ports in a balanced binary tree, choosing each sign by reversing input order. For sign sum ℓ the selected amplitude is ℓ√(x/M) f. A final balanced mixer with the signal gives retained reference intensity t = xℓ²/(2M). This costs **256 to 4,096 sharp histories** per reference, before calibration overhead. No amplifier or variable transmission is used.

Double M from two until the all-positive pilot dark frequency with no signal is at most exp(−0.447). For pilot frequency C₀ choose ℓ = 2 floor[(M/2)√(0.447/(−log C₀))]. The replay uses pilot means rounded to 0.0001. Independently measure the final dark probability C with vacuum signal and use t = −log C. Proceed only if the entire error interval lies in (0,√6−2). Pilot precision affects efficiency alone. The actual retained intensities range from 0.43459 to 0.44706. Cancellation of identical sharp copies can supply a vacuum port. This design requires phase-coherent preparation throughout the tree and a uniform choice among twelve equally spaced phases at its output.

Let P be the final dark probability with signal, P₀ the corresponding frequency with reference off and v₀ the unattenuated vacuum frequency. Under continuous phase averaging, Q = P/C has weights for n in f and k outside

    w(n,k) = 2^(−n−k) Σⱼ binom(n,j) tʲ/j!.

This follows by binomial loss and vacuum projection after displacement. Vacuum has weight one, the target (1,0) has (1+t)/2 and all others have at most 1/2. Indeed w(2,0) = (1+2t+t²/2)/4 ≤ 1/2 and Pascal's rule gives w(n+1,0) ≤ (1+t)w(n,0)/2. With twelve phases only coherences separated by multiples of twelve survive. As in equal_visit/BINARY.md, Cauchy bounds their total by E = 2u/(1−u), u = t⁶/√(12!). The constant term in Q is P₀ and the target contributes t/2 beyond that term. Hence the target probability p satisfies

    [2(Q−E)−1−v₀]/t ≤ p ≤ 2(Q+E−P₀)/t.

Use adverse endpoints with 0.0005 absolute error per probability. The dark calibration measures power. Its direction follows separately from the sharp preparation and mixing.

## Comparisons and limits

| Comparison across launching contacts | Sharp histories | Two flags |
| --- | ---: | ---: |
| Smallest matched lower bound under nominal phases | 0.948398 | 0.946476 |
| Smallest matched lower bound under arbitrary relative phase | requires phase control | 0.944616 |
| Largest upper bound at ages 0 and 13 against calibrated direction | 0.861777 | 0.829726 even under arbitrary relative phase |
| Largest squared overlap of principal directions inferred without a known reference, ages 0 and 13 | requires calibrated direction | 0.885203 |
| Largest upper bound with disjoint signal modes, nominal phases | 0.007621 | 0.009973 |
| Largest upper bound with a private path mark on the signal | 0.026601 | 0.026601 |

A private mark removes the coherent cross term. The signal vacuum frequency alone excludes the benchmark in that case. At a one-count stagger neither receiver excludes 94% on any tested contact. At 13, 150, 151 and 1,024 every contact is excluded. A common freeze after release predicts the matched score even at a stagger. Histories with identical measured overlaps remain indistinguishable. The comparison uses the complete radiative input and shows no spatial trajectory by itself. A native inter-copy mixer and free massive motion remain open.

The tolerances describe required precision around model probabilities. At one appointment and one contact a conservative 99% Hoeffding guarantee for the three histograms uses ceil(log(2(512+32+32)/0.01)/(2ε²)) independent successes per setting, by a union bound over all subsets. Actual noisy frequencies may still fail the threshold. No simultaneous coverage across the sweep is implied.

From the RER root, set d to this directory and run in the model environment.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_04/paired_receiver
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.paired_receiver.reference
python -B -m pytest -q "$d/test_reference.py"
~~~
