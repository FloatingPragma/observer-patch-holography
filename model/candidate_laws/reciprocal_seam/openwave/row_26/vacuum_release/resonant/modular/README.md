# Weighing one excitation from local motion, shared records and two echoes

**On the neutral five-owner rim three readings give the same change in material energy.** The observers can kick the vacancy and the lower separately, compare exchange records with their neighbours, or send one turn of a light pulse and then two. A change of **0.00835461** exchange units is invisible in the weak magnetic mean for a single exchange. A second pulse strength or a [second exchange on the same contact](../../../../row_27/phase_source/stationary/revisit/NOTE.md) resolves it.

[Design](DESIGN.md) · [Simulated observations](readings.json) · [Replay](measure.py) · [Independent checks](test_records.py) · [Finite implications in Lean](Records.lean) · [Field calculation](LIGHT.md)

Two further tests separate the gravity premises. [Retaining every outside charge](partition/NOTE.md) gives the same entropy balance. In a symmetric additive area model only two independent differences in area cost need calibration. [Two equal changes of material energy](virial/NOTE.md) give different local motion. Only the collective contrast stays fixed at every contact in the reduced release. Neither test identifies a proper area by counting records.

**[Which Einstein premises are established?](calibration/NOTE.md)** Two preparations separate the response to exposure from the response to field overlap. They determine two independent tests of a proposed stress and boundary calibration on that span. The measured record balance still requires a proper boundary interpretation.

## The observers' five answers

Take owners 0, 256, 512, 768 and 1024 in that order, on the fully enrolled Level 4 sphere. They share the [ten alternatives](../RELEASE.md) with three colours in their symmetric sum, one lower and one vacancy. The lower is two or three places from the vacancy. Give each alternative its minimum field and c5 vacuum. Relative phases survive an arbitrary parked wait. The simulated banks use the release, seed and manifest in the [design](DESIGN.md). The archive supplies the wiring. The preparation and instruments are commissioned.

Choose one rim seam on a fresh copy. For 0–256 its ends compare the physical dressed swap, even or odd. Owners 1024 and 512, one step beyond each end, report how many of those two places carry colours. Repeat at the other four settings by rotation. Never select a final word. Never ask which of the ten was present before a coherent test.

| Number of colours beyond the ends | Alternatives at the uniform incoherent opening | Even probability | Odd probability |
|---:|---:|---:|---:|
| 0 | 2, the end colours exchange quietly | 1/5 | 0 |
| 1 | 4, the exchange leaves the ten | 1/5 | 1/5 |
| 2 | 4, the exchange joins two alternatives | 1/5 | 1/5 |

These are joint probabilities per setting. The odd outcome at zero colours is impossible throughout this domain. The five nonempty records have equal probabilities. Observers can check that condition at the reference directly. The reference is a chosen preparation. The law does not need to thermalize to perform this comparison.

## A source identity for all 99 independent changes

For edge $e$ let $Q_e$ be the probability of the quiet pair. Each word has exactly one such edge. Each of the two possible resonant moves on that edge joins a pair $i,j$. Write $x_{eq}=2 F_q\operatorname{Re}\rho_{ij}$ for its signed exchange reading, with $q=1$ if the vacancy moves and $q=4$ if the lower moves. The input matrix $\rho$ is a compact way to predict all the readings. The experiment below measures their sums without using its entries. Write $x_q=\sum_e x_{eq}$. Then

$$
 p_e=\Pr(\text{odd at }e)=(1-Q_e-x_{e1}-x_{e4})/2,
 \qquad E=50+\sum_e p_e=52-(x_1+x_4)/2.
$$

Four outward occupied contacts contribute 34. Two rim load costs contribute 16. The five rim parities give the rest. Those constants apply to the specified material generator. The common minimum electric term, supports and preparation work are outside this energy comparison.

Use natural logs. Write $S$ for the sum of the five binary entropies of the parity readings and $C$ for the sum of the five conditional entropies of the neighbour counts given parity. These are five settings on separate copies. With a uniformly sampled setting, the per-copy conditional entropies are $S/5,C/5$. There is no joint measurement of five incompatible swaps on one copy. At the reference the odd probability is $2/5$ in every setting. The binary entropy derivative there is $\log(3/2)$. The joint entropy derivative vanishes at a uniform five-letter distribution on every normalized path. Thus

$$
 \boxed{\dot S = \log(3/2)\dot E = -\dot C.}
$$

The reference also defines a linear modular reading on a finite change. Weight even by $-\log(3/5)$ and odd by $-\log(2/5)$, with reference means subtracted. Its sum equals $\log(3/2)\Delta E$ exactly. The finite entropy change itself has a relative-entropy remainder. The [Lean file](Records.lean) proves the derivatives, energy sum, response ambiguity and two-reading inversion. The assignment of the five records and the commutator calculation below are analytic. An [independent enumeration](test_records.py) checks the operators and a basis of all 99 real traceless Hermitian changes.

**A detector that can disagree.** If the count is two and the result odd, let the opposite owner also say whether it holds the vacancy. At the reference this splits just one letter into equal halves. The added joint entropy derivative is $\log 2$ times the derivative of that letter's probability. The one-colour odd probabilities sum to a constant over edges because each word has two exits on the rim. Summed over settings the joint entropy derivative now equals $\log 2\,\dot E$. This is why the exact edge record matters. Neither grouping establishes a proper area by counting labels.

## Measure the energy from motion

On matched copies at each owner let $P$ mark a vacancy, then a lower. Apply $\exp(\pm i\pi P/2)$, release all material contacts and read the probability of the same mark there after a short interval of the unit-gap hand. Take half the difference of the two initial rates. The kick and readout are local. Sum over owners separately for each mark.

At zero exposure the derivative is the expectation of $i[B,P]$ in the kicked preparation, with $B$ the [ten-word generator](../RELEASE.md). This is exact at first order because $P$ preserves the prepared subspace. In the half-difference an exchange $i\leftrightarrow j$ changing the mark contributes $F_q\operatorname{Re}\rho_{ij}$ at each endpoint. Every other entry contributes zero. Thus the two rates summed over owners are precisely $x_1,x_4$. A one-label meter misses part of the energy.

The simulated release uses total exposure $t=0.01$ over $2^{32}$ appointments. For real preparations opposite kicks exchange the roles of $t$ and $-t$ under the reduced dynamics. The third derivative is bounded by $(2\|B\|)^3\le8$. The finite release bound adds at most 0.000001226 in probability for either kick. Thus the error on energy is at most $5(8t^2/6+0.000001226/t)<0.00129$ exchange units, including a margin for reported rounding. The numerical values use ideal mean probabilities, with no sampling error included. The derivative identity holds also on complex inputs. The finite bound here uses real inputs.

| Simulated preparation | Exchange energy | From short motion | From the two echoes | Modular change |
|---|---:|---:|---:|---:|
| Uniform incoherent | 52 | 52 | 52 | 0 |
| Uniform even | 51.020164 | 51.020183 | 51.020164 | −0.397289 |
| Alternating sign | 52.979836 | 52.979817 | 52.979836 | +0.397289 |
| Unchanged energy | 52 | 51.999999 | 52.000000 | 0 |
| Unchanged weak light | 52.008355 | 52.008353 | 52.008355 | +0.003388 |

The last two controls commute with $B$. They have identical charge populations at every owner and zero initial currents before the kicks. [How two finite signals distinguish them](LIGHT.md).

## Exactly what this supplies for gravity

* **Source.** In the [stationary comparison](virial/total/NOTE.md) the extra work survives while its first derivative with respect to the Gaussian overlap vanishes on every contact. The equal-work control changes that derivative. [Passive receivers](passive/NOTE.md) recover the work from colour returns without sending in a pulse. Their raw return entropies also change at fixed work. The entropy of all unconditioned transverse radiation has zero first derivative in both comparisons.
* **Boundary.** At fixed word frequencies even [one neighbour's colour report](partition/bit/NOTE.md) suffices for first-order entropy balance. A [compatible electric reading](electric/NOTE.md) can add information while preserving that slope. Agreement on the slope leaves the physical boundary cost undetermined.
* **Propagation.** After two exchanges the work affects the weak optical phase. [Comparing the two receivers](../../../../row_27/phase_source/stationary/revisit/transfer/NOTE.md) removes the unknown emission from the active contact. The calibrated transmission still accounts for all six simulated pairs. A changed source signal alone cannot establish a gravitational delay.

This is a local modular response to the energy governing the material motion and an equal conditional information loss in the same record. The [regional theorem](../../../../experiments/static_exterior/README.md) needs the ball-weighted action stress, its clock and length calibration and a calibrated boundary term at fixed proper volume. An entropy derivative per internal exchange unit alone gives none of those calibrations. The kicks resolve internal motion. They do not translate the entire excitation relative to a surveyed station. Its invariant rest mass and the gravitational coupling remain open. The two echoes are a source meter. A common weak metric interpreted solely from the specified linear field response would miss the last row of the table.

## How to conclude gravity without detecting the area change

The [rest-frame theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean) **derives** the contraction from fixed-volume stationarity and the stress identification on a matched small ball. Its third line is the small-ball geometric identity. No measurement of the contraction produced by the test source enters that proof. The [direct application](Transfer.lean) connects the derivatives above to the theorem and exposes the assumptions in its type.

1. **Temporal stress.** The [contact calculation](stress/README.md) establishes a stronger identity than the total work sum. At fixed vacancy probabilities the entropy derivative follows the derivative of the material generator for *any* common set of contact weights. Unequal weights are resolved by independent kick measurements. When vacancy probabilities move, the observed extra load and outgoing terms are necessary. For the regional theorem the weights, clock conversion, field and support contributions must give the normalized ball stress in the observers' proper units. An exchange exposure alone does not fix that normalization.
2. **Fixed-volume stationarity.** The full reference words saturate the five-outcome bound. An independent geometric interpretation of their completion counts would turn it into stationarity on proper balls. For example, suppose the proper area costs of the two and three continuations are additive on independent patches and ordered by lossless encoding. Let the ordinary binary patch have surplus area $a$. The [block proof](capacity/README.md) forces the ternary cost $b=a\log 3/\log 2$. Therefore at fixed volume $\delta A=(a-b)\sum_e\delta p_e$ and $\eta\delta A=-\delta S$ with $\eta=\log 2/a$. This is a sufficient structural route. The count alone does not establish the physical gluing or the ordering of proper patches.
3. **Feed the tower.** For the same calibrated region set $C_\ell=4\pi\ell^4/15$. Geometry gives $\delta A=-C_\ell\delta G_{uu}$. With $\delta S=2\pi C_\ell\delta T_{uu}$, the relation is $\delta G_{uu}=8\pi G_N\delta T_{uu}$ and $G_N=a/(4\log 2)$. The theorem consumes no measured force. Applying the [static exterior result](../../../../experiments/static_exterior/README.md) also requires a calibrated mass integral and the required exterior frame comparisons. It predicts the range acceleration and clock and bearing records on that domain.

The memory reserved by an apparatus is a useful control. With three slots physically reserved for both parities, the same five letters and the same measured work can coexist with constant reserved area. Counting reachable continuations distinguishes this reader from one counting installed slots. Establish which count, if either, represents the proper boundary by an independent structural argument or a calibration on ordinary material. The area change in the weighed experiment can lie below resolution.

To check the composition from RER with the repository Lean project and mathlib available, run

~~~sh
root="$PWD"
d="$root/model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular"
cd Lean
lake build ObserverPatchHolography.EinsteinBranch.SmallBall
tmp=$(mktemp -d)
mkdir -p "$tmp/capacity"
export LEAN_PATH="$tmp:$(lake env printenv LEAN_PATH)"
leanexe=$(lake env which lean)
cd "$d"
"$leanexe" -o "$tmp/Records.olean" Records.lean
"$leanexe" -o "$tmp/capacity/Sandwich.olean" capacity/Sandwich.lean
"$leanexe" -DwarningAsError=true Transfer.lean
~~~

[Three transition thermometers](balance/README.md) · [How much of a field record can neighbours recover?](aperture/README.md) · [Two exterior frequencies](../../../../row_27/phase_source/stationary/clock/README.md) · [Mass standards](../../../mass_gravity/README.md)

From RER with the sibling large-defect-collider checkout run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.resonant.modular
python -B -m "$m.measure" --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular
~~~
