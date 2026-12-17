# What one fixed receiver can prove about the change of area

**The local first variation closes for a specified detector. The physical Einstein inference is open.** From one of three outcomes on a surface fork, a receiver can report a regional entropy whose derivative cancels the independent angular area derivative at equal reconstructed volume. Neither the source strength nor a gravitational field enters the angular measurement. The reporting rule is supplied. Other reports on the same opening give different answers.

[Reader and proof](TANGENT.md) · [Metric and clock](METRIC.md) · [Entropy and Einstein](STATIONARITY.md) · [OW-26](../../../../../openwave/row_26/README.md) · [OW-27](../../../../../openwave/row_27/README.md)

**[Ten directions in the same patch](../scopes/README.md).** The [overlap calculation](../scopes/OVERLAP.md) recovers the de Sitter coefficients from intrinsic lengths, angular signs and first-return offsets under an explicit matching premise. The [held test](../scopes/HELD.md) compares sharp BD changes with the independent tilted area. The [exposure theorem](../scopes/Exposure.lean) states the remaining proper-time and source assumptions.

## The shortest chain

1. **2a · Read the surface.** On [Level 202 fork 204](METRIC.md), A and C distinguish a signed outcome or a blank. D and B recover its three signed means on separate preparations. Observer 0 and six other receivers distinguish all six home names in every registered projection. The [direction proof](directions.md) gives arbitrarily accurate settings by finite releases. The archive provides the opening. The following experiments use simulated continuations.
2. **2b · Survey the ball.** At admission $q$, with signed means $u$ and contrast $r=|u|$, the maximum Fisher information per primary gives a three-dimensional ball of radius coordinate $\chi=\arcsin r$ and scale $a=L\sqrt q$. Its angular area is $A=4\pi L^2q r^2$. The [clock](../skytime/README.md) gives relative rate $\sqrt{1-r^2}$. With the log likelihood distance as optical distance the line element is exactly the [static de Sitter metric](METRIC.md). The [running-clock control](../skyflight/SHARED.md) separates that distance from a raw elapsed-time difference.
3. **2a → 2b · Compare independent records.** At $q_0=1/2$, $u_0=(0,0,3/4)$ the [fixed receiver](TANGENT.md) R counts 19 answers with 64 possible joint completions. Let $C$ be the mean log multiplicity of the exterior record in nats. The variable part of $C/\ln2$ lies below $A/(4\pi L^2)$ by **exactly** $q|u-u_0|^2$. The sum of R's entropy and $C$ is maximal at the reference. Hence $\delta S_R+\ln2\,\delta A/(4\pi L^2)=0$ there. [Lean proof](Tangent.lean). The stronger claim that $S_R+\eta A$ itself has a maximum fails on this family.
4. **2b · Mechanical interpretation.** Increasing the BD fraction $p=1-q$ gives $dA/dp=-1.21729579L^2$ and $dS_R/dp=0.06714470$ nats at the middle reference at fixed volume. At fixed radial distance the volume instead decreases. [Derivation and tensor hypotheses](STATIONARITY.md). These statements concern the detector metric. The operation shifts the probabilities of the same stock. It has no independent calibration as adding a mass.

## Measurements

Fix the volume from the angular model **before** testing the return. Put $B(\chi)=\chi-\sin\chi\cos\chi$. Choose $q=(B(\arcsin(3/4))/B(\chi))^{2/3}/2$. The common volume is $0.781911206L^3$. The [matched echo](../echoport/README.md) uses a different word at each radius. The last column is a separate unconditional return count for that word. The [fixed reader](TANGENT.md) requires no word change and measures a local derivative instead.

| Word | $r$ | $q$ | Sampled $V/L^3$ | Predicted $A/L^2$ | Sampled $A/L^2$ | Simultaneous interval | Angular prediction for return | Clock prediction | Measured return |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|
| 0101001 | 19/32 | .853043 | .782456 | 3.779096 | 3.780679 | [3.7427, 3.8190] | .300857 | .299500 | .300623 |
| 01 | 3/4 | .500000 | .781590 | 3.534292 | 3.533620 | [3.4811, 3.5868] | .281197 | .280989 | .281282 |
| 0001011 | 7/8 | .334996 | .781490 | 3.223036 | 3.221818 | [3.1564, 3.2884] | .256384 | .256777 | .256446 |

[Survey counts](balls.json) · [Clocks, returns and receiver](report.json) · [Fixed reader counts](tangent.json) · [Interval checks](test_sky.py). Each angular or return setting uses $2^{25}$ simulated trials. Bound every relevant angular and return frequency by ±0.0008, using at most 110 entries. The simultaneous failure bound is $220\exp(-2\cdot2^{25}\cdot0.0008^2)<6\times10^{-17}$ under independent trials within each setting. Propagate the bright-port extremes and polar ratio monotonically with exact dark ports and a constant blank probability. The intervals separate the areas and admit the same volume. They cover sampling only. The clock column is a separate [renewal experiment](../skytime/README.md) with its own errors. Neither calculation estimates uncertainty about calling these results proper distances or times.

## Which premises are still missing?

* **Common ruler and clock.** Physical light, stationary records and freely carried probes must agree on the metric. A [prepared differential delay](../skyflight/README.md) and a [subdivision experiment](../skyflight/SUBDIVIDE.md) recover optical length under particular retry rules. The home maps establish event identity. Neither a free light path nor a common proper clock follows yet.
* **Same source.** The [normal source test](../skystress/README.md) gives an action. Identifying its proper duration and its energy density on the same ball is open. [Record fluctuations](../skyvariance/README.md) rule out equating all modular readings with a single weighted sharp activation. The derivative-only claim survives.
* **Stress and coverage.** The [switch work](../skystress/BANK.md) balances exactly. A [reversible disclosure](../skystress/SORTER.md) changes which cell volume varies. The transported AC trials and source BD trials are disjoint. Establish physical strain and allocation of that source, plus local symmetries, or obtain the same source and survey in [ten independent frames](Response.lean). The latter route directly invokes stationarity. No measured pressure, universal coupling, localized attraction, or equivalence to the observed universe follows from this instrument alone.

**One extra clock separates the alternatives.** [With admission held fixed](../../../../../openwave/row_26/CLOCK.md), the squared rate ratio at $3/4$ and $7/8$ was 0.538392. The exact clock law gives $15/28$, requiring zero excess Schwarzschild mass if the inner value is a matched rim and the outer value a static vacuum station. This is an exclusion for that physical interpretation. It explains why fitting a curved metric alone does not supply localized gravity.

## Replay

From the root of reverse-engineering-reality, with the project's Python environment and Lean toolchain installed, use

~~~sh
d=model/candidate_laws/reciprocal_seam_v5
s=$d/research/holography/common/settled
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.sky
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$s"/sky* "$d"/openwave/row_26 "$d"/openwave/row_27
.venv/bin/python -B -m "$m.verify"
.venv/bin/python -B -m "$m.verify_tangent"
~~~

The Python tests regenerate the [analyzers](sky.py), [equal-volume measurements](balls.py), [receiver](report.py) and [fixed readout](tangent.py). The two Lean drivers combine the local proofs with the relevant unmodified OPH proof bodies in temporary files and use narrower imports. They check [the entropy derivative](Sky.lean), [the tensor implication](Response.lean), [the fixed capacity](Tangent.lean) and [the combined finite error bound](Fixed.lean). They do not certify the simulator inputs or the physical identifications.
