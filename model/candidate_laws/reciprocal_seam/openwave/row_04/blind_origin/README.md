# Can the observers recover a launch without knowing the compensators?

**[Can an ordinary opening launch a clean packet?](../passive_origin/README.md)** An ordinary opening alone gives less than a 1.78% chance of one quantum per attempt. Calibrate one angle on matched copies and try to undo the opening after one comparison. No exchange is needed. Only about one to three attempts in a thousand give the release flag. Among flagged trials the predicted probability of one quantum in the travelling packet and none elsewhere exceeds 96.56% across all 228,228 placements. The return and the detector still require apparatus.

**Yes on repeated preparations of one hidden ordered contact.** The [distant receiver](https://ldc.floatingpragma.ai/catalogue.html#memory) distinguishes the two directions statistically. Three further electric comparisons from holders 7, 18 and 25 locate the contact. No exchange follows release and no compensator address enters the decoder. All three additional links touch the candidate source region. Even monitoring every link whose **two** ends lie outside leaves exact ties.

[Exploratory design](DESIGN.md) · [Results](result.json) · [Replay](blind.py) · [Checks](test_blind.py)

## What the observers do

Use release `20261203-electric-seams-v1`, Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The enrolled chart and strict contact 1–3 come from the archive. These alternative preparations and measurements are calculated follow-ups.

Use the [equal visit](../equal_visit/PROOF.md) on x→y, one of the six directed neighbours along 4–0–3–1. Give the double to x and vacancy to y. The three different colour stocks can now occupy **any** three other holders, changing even between trials. All other stocks are upper. Supply the balanced steady gradient and radiation vacuum. The source keeps its address log hidden and reports only the nonblank stay flag and comparison count. Count every attempt. A stay occurs with probability 0.0006777797, leaving the lower at x and upper at y. Each path visits the shifted branch once, so the charge background adds the same phase to both.

Under [c1–c6](../../../SPEC.md#declared-construction), after 0, 1, 13, 150, 151 or 1,024 free comparisons, owners 52 and 56 use separate copies for the [packet test](../source_resolve/README.md) and the direction test below. Both use the same 1,019-record detector window and the same subtraction of a constant by a zero-sum pulse programme. No source operation occurs during or after flight. Keep all packet signs. After the detector sign, the four stationary comparisons can be taken serially on a single stay. Only then compare the decoded launch with the source log.

## Direction from a different sign

The three forward writes have identical oriented face rows. Reversal negates both coherent amplitudes a,b. The counted packet is f = unit(a−b), so its projector and the earlier count signs cannot tell the directions apart. Yet

    g = a − f(f†a) = b − f(f†b),     ‖g‖ = 0.0237518367.

Both alternatives have the same coherent displacement g outside f, so this part factors out of the difference of coherent vectors on a stay. At free count n the packet and g rotate by the same unitary Rⁿ. All the following probabilities persist for every available count by the [oscillator theorem](../quantum_flight/PROOF.md).

Calibrate with the [local matrices](../local_flight/README.md#calibrate-a-local-probe) G,J,Cₙ and sharp contrast h at 52–56. Add the mean trace of the first sharp history alone relative to its unshifted reference, t = 2 Re(Aa). The simulator supplies these calibration expectations. For WG Wᵀ = I the real vector W Cₙ Wᵀ W t / 2 represents Rⁿa in whitened coordinates. Remove both previously calibrated packet axes, normalize and multiply by Wᵀ to get the pulse weights. The replay compares the resulting quadrature to Rⁿg/‖g‖. It requires neither a spatial receiver nor an address announced by the source.

Read Y instead of X on the +X pointer after the same Z couplings. The mean is the imaginary part of the quadrature characteristic function,

    ± exp(−1/2) sin(2‖g‖) = ±0.028801599.

Assign positive to 4→0→3→1. A balanced random reversal erases the sign. The common displacement alone produces this sign even without the packet. Conversely a perfect one-quantum copy with empty orthogonal modes gives zero. **The direction comes from accompanying radiation.** The packet comparison remains necessary and separate. Under its [previous allowances](../source_resolve/README.md#resolution-and-controls) at least 0.9645102965 of stays have just one quantum in f and none elsewhere. A thirteen-count stop gives below 0.193. No individual launch is certified by selecting a favourable pointer outcome.

Allow absolute error 0.0038 in the odd expectation, leaving margin 0.025. For mean occupation ≤2 a sufficient quadrature-vector error is 0.0009, since 0.0009(√10+1) < 0.0038 by the [Weyl bound](../local_flight/README.md#resolution-and-scope). This is a separate calibration requirement. Hoeffding's one-sided bound gives at most 1% direction error with 14,737 independent successful stays at one appointment. No such sample was collected.

There is a genuine one-copy obstruction. Take 0→4 and 0→3 with the same guards outside the path. Their stationary readings agree everywhere after stay and the two radiation alternatives differ by parity. For s = a†a and L = a†b their normalized overlap in absolute value is

    |exp(−s) − Re exp(−L)| / (exp(s) − Re exp(L)) = 0.9675954782.

Diagonalizing the equal-prior difference of their two rank-one projectors gives minimum error (1−√(1−overlap²))/2 above 0.37374 even with all released radiation. This concerns passive access after the flag, excluding records of the source itself.

## Location from stationary readings

After direction is known, compare four outward readings oriented 52→56, 4→7, 1→18 and 1→25. The last three can be recorded by the exterior holders with the sign reversed. None requires reading a source stock. For each link use the [53-pulse comparison](../source_resolve/README.md#a-local-comparison-that-removes-all-radiation). Its polynomial cancels every moving line on every seam, including after detector disturbance. A probe takes 104 counts from first to last pulse.

For an analog read, use a pointer [Q,P]=i with couplings exp(−i λⱼ Eⱼ P). In time order the net unitary is exp(−i G₀ P−i c P²/2), where G₀ is the stationary term and c = Σ(j>k) λⱼλₖ [Eⱼ,Eₖ]/i sums ordered pairs. The scalar commutators can be calibrated by the earlier kick response. Read Q−cP at exit, obtaining the initial Q plus G₀. With exact pulses and shear calibration, independent centred Gaussian pointer spreads 0.0005 give probability below 0.000254 that any of the four errors exceeds 0.002. This is a supplied detector and a required resolution.

For divergence D the test signatures are the four rows of Dᵀ(DDᵀ)⁺q with q equal to −3 at x, +1 at three unknown guards. Compare the four measured numbers with the entire menu for the inferred direction. Return the route with least maximum absolute residual over all guards. An error above tolerance can cause a failure and never removes a packet trial.

* There are 76,076 placements per route. Reversal adds a common vector to the three forward signatures for the same respective guards. Indeed Dᵀ(DDᵀ)⁺D is identity minus the projection onto face circulations. On links outside the three path edges the identity term vanishes and the projected oriented rows agree. Thus one scan covers all 456,456 preparations.
* Exact grounded elimination gives each response coefficient. Flooring at 10⁻¹² changes one signature component by at most three units because the positive and negative weights each sum in magnitude to three. The closest cross-route separation in maximum norm exceeds 0.00446875 after allowing six units. The tree uses exact integer differences within binary64 range. A second calculation uses a different grounding convention, adjacent boxes and direct comparisons, verifying separation above 0.00446. Both suffice for errors of 0.002 per component.
* At 52–56 alone there are 964 equal pairs across different forward routes. Among the 101 further links outside the three path edges, **every fixed pair** leaves at least one of those exact coincidences. Three are minimal in this menu of supplemental stationary link readings. With both ends required outside the path, even all such links leave 225 ties. For instance 4→0 with guards 1,2,16 and 0→3 with guards 2,18,25 coincide. Their oriented moving responses agree too. The tests follow one sharp visit on each route in both directions. An endpoint comparison breaks the tie.

This removes specified balancing addresses and the post-flight exchange. It still requires the repeated hidden contact, three balancing colours, the declared dynamics and action scale, long calibrated pointers and access to links incident on the candidate region. It establishes neither freely moving matter nor an address encoded in the single quantum. The OW04 forecast stays unchanged.

From the research root with the model environment, omit `--archive` without the mounted release.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.blind_origin
python -B -m "$m.blind" --archive
python -B -m pytest -q --pyargs "$m.test_blind"
~~~
