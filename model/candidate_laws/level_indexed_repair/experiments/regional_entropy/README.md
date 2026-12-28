# A four-reading test for the area term in the gravity proof

Two bystanders received five paid entries apiece after a held bounded-Level-202 experiment. Each can distinguish all four messages about a common probe. Ask station 18 just **“were both source clocks one tick high?”** and let station 52 keep its full two-bit reading. At a uniform exposure, a “no” leaves three possible outside reports and a “yes” leaves one. This gives an exact prediction for the **sign and size of a four-area comparison** if that particular entropy is the one entering fixed-volume stationarity. Changing the question while keeping the same records can reverse the sign. Choosing the physical regional entropy is an experimentally consequential premise.

## What was actually observed?

The joint alternatives 00, 01, 10 and 11 were read on four separate preparations of the same six-unit source and probe apparatus. Both bystanders independently decoded each one from their own post-flight book. The first bit describes the extra tick at 7's calibrated reception; the second describes the extra tick at 9's. The funded mail carried those two readings after the free flight. Each bystander's complete four-way code was available before the new retrospective coarse analysis. The changed-message trial calibrated what the reader receives and is excluded from the four truthful source histories. [Four original messages and bystander readings](mail_readings.json) · [The two paid words in each trial](records.json)

Write θ for the probability that the two source choices agree. Give 00 and 11 probability θ/2 each and 01 and 10 probability (1−θ)/2 each. Both individual source bits remain fair for every θ. The exposure weights are supplied. At θ=1/2 each of the four joint reports occurs equally often in this ensemble. This is the full-stock reference **for this four-alternative report menu**.

| Question at 18, full pair retained at 52 | Probability of “yes” | Outside alternatives after no / yes | Entropy slope at θ=1/2 (nats per unit θ) |
| --- | ---: | ---: | ---: |
| Both clocks high (11)? | θ/2 | 3 / 1 | +ln(3)/2 |
| First high and second low (10)? | (1−θ)/2 | 3 / 1 | −ln(3)/2 |
| Equal offsets? | θ | 2 / 2 | 0 |

The full four-way report also has zero entropy slope at the reference. For the first row the coarse binary entropy is h(θ/2) and its mean log number of remaining alternatives is (1−θ/2) ln 3. Their slopes cancel exactly. The finite stock identity S+K=ln 4−D(p∥p*) applies to the coarse probability and its full-stock marginal. The eight recorded words identify the completion multiplicities, and the registered exposures give p. The alternate 10 question was added as an independent audit control after the first analysis. [Finite stock identity](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2292) · [Arithmetic replay](verify.py)

## Which physical measurement would decide the claim?

Measure an independent area Aᵢⱼ on each of the four preparations for the **same matched region**, at independently fixed proper volume. Suppose its reading under this change of exposure is the ensemble mean of those four branch readings. Write C_A = A₀₀ + A₁₁ − A₀₁ − A₁₀. Its derivative with respect to θ is exactly C_A/2. If the region uses the first row’s entropy and obeys stationary S+ηA at the uniform reference, then necessarily

    η C_A = −ln 3.

This is a prospective signed contrast among four area readings in the same calibrated instrument. It needs no fitted absolute area offset. Additive terms depending on either source separately cancel. For a residual bound ε on |dS/dθ + η dA/dθ|, a measured contrast Ĉ_A and per-branch absolute measurement errors eᵢⱼ, the check is |η Ĉ_A + ln 3| ≤ 2ε + |η|∑eᵢⱼ. The experiment supplies no value of η in physical area units. A nonlinear reconstruction of the area of a mixed state need not equal the mean of four reconstructed areas. It requires a separate calibration.

The existing post-clearance probe has exactly the same route and local clock advances throughout all four preparations. Any fixed area reader restricted to those data gives C_A=0. Even an additive function of the two absolute clock readings gives zero. Neither class can satisfy the nonzero first-row prediction for this proposed entropy. A geometry with an independent transverse response remains possible. The 10 question would require the opposite sign for the same four areas. Thus a single area cannot obey exact stationarity for both freely chosen coarse questions of this same region. A physically selected regional algebra or independently calibrated entropy instrument is required. The two coarse questions alone do not identify a physical matter entropy or active stress. [Conditional implication](Contrast.lean) · [Fixed-volume theorem and saturation hypotheses](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)

The measured source comparison closes the finite completion-count premise on this named menu. Saturation of a geometric bound on the chosen physical region, independent proper-volume preservation, its proper-area readout and stress normalization are still open. In particular the completion identity at its maximum is insufficient to equate K with ηA. The test concerns OW-19, OW-26 and OW-27. None changes grade.

Run `python3 -I -S -B verify.py` here and use the repository's mathlib environment for `lake env lean /absolute/path/to/Contrast.lean`.
