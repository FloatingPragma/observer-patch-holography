# Unison Tide

**Can two observers use the same history to predict what their clocks and field detectors will report?** Yes, on these finite comparisons. Their positions, rates and clock signs resolve a spatial pattern on the larger spheres. The simplest interpretation that turns the hand into proper time and the readings into a minimally coupled scalar fails an independent drift test. No particle species, universal gravitational response or expanding de Sitter geometry is established. [Arc](../unison/round_screen/README.md) remains the reference.

[Downloads](https://floatingpragma.ai/experiments/lss202-data.html#data-tide) · [First eight](records/) · [Next eight](repeat/) · [Shared order and a two-contact example](ORDER.md) · [Clock and field](METRIC.md) · [Drift with free overall scale](DIRECTION.md)

## 1 · Repair and memory

Keep the [Unison comparison](../unison/candidate.py), independently randomized opening with weights \(1,5,1\) on loads \(0,1,2\), and [Arc chart and meters](../unison/round_screen/law.py). No launches. Each triangular home records its opening, then three contacts and one set of detector readings per active write. A pair balances its total and assigns any odd remainder by comparing simultaneous reports of the same quantity. The common signal cancels. The resulting signed load transfer drives a separate reading. Repair stops once vacancies and doubles no longer coexist. Home 0 and the last home receive the active journals, verify each other's copies and keep distinct local receipts.

[Tide](law.py) retains one average per corner. On opening put the standardized indicator \(S=(7(\mathrm{load}-1)^2-2)/\sqrt{10}\) on each face, then average its incident contributions at every corner. With the resulting u and the active write number j starting at one,

1. Set the available fraction \(d=1/(1+\exp(\sqrt j\,u))\) at each corner.
2. Scale the momentum drift by d and the edge restoring term by the arithmetic mean of its endpoint fractions. Leave Arc's pin, meter strengths and recoil unchanged.
3. Advance each active hand by \(\pi/6\) times the mean of the three corner values of \(\sqrt d\). Measure on a load change and reset after the sign. Average u with its neighbours once before the next write.

The normalization compensates dilution of a random opening in two dimensions. The link function, pin, hand reference, rounding convention and chart are choices. The clock phase setting is known from the opening and count. Actual outcomes are the measured signs. The [modular reference](../unison/versions.py) with odds 3 to 1 represents a phase increment as that angle divided by \(\log 3\) in modular parameter. No common proper second or Planck conversion is inferred. The hand is paused during final delivery in this experiment.

The [duration result](../unison_dwell/DURATION.md) shows why long records are available. The previous [Counter memory saturates](../unison_dwell/SATURATION.md) on late windows. Tide retains spatial variation in a specified earlier scaling limit. It does so by tracking the **opening**. It cannot track a later change in source location by this memory alone.

## 2a · What the instruments resolve

| Preparation | Homes | Runs | Active writes summed per origin | Strict repairs | Hand signs |
|---|---:|---:|---:|---:|---:|
| First L1 | 80 | 4 | 74 | 33 | 1,095 |
| First L2 | 320 | 4 | 326 | 170 | 9,494 |
| Further L2 | 320 | 8 | 944 | 332 | 18,966 |

All 16 stopped under repair. Counts cover every booking. The comparison uses the two inboxes at homes 0 and 79 or 0 and 319. A delivered tape includes each origin's readings. A statement about that information after settlement need not hold for an isolated home while repair is active.

**First comparison.** The [plan](PLAN.md) uses the last half of each initial L2 run, retaining earlier data in the forecast. There are 164 writes per origin summed across these tails and 3,007 hand outcomes. The [reader](read.py) takes the delivered opening, measured transfers and chart, integrates out the Gaussian motion and separately scores the signs. A position forecast discards all rate outcomes and hand outcomes, retaining their physical disturbances. A rate forecast discards positions. The joint forecast accounts for their correlations. The seed locates an archive and is absent from the inferred inputs. The [independent calculation](test_read.py) factors the dense covariance of the raw readings in a small reference problem.

| Alternative | Signs | Positions | Rates | Joint field |
|---|---:|---:|---:|---:|
| Area mean every write | 111.72 | 670.38 | 683.79 | 669.13 |
| Antipodal shares | 311.39 | 2,534.13 | 2,589.48 | 2,597.87 |
| Omit square root of age | 201.53 | 4,407.67 | 4,363.54 | 4,615.23 |
| Use signed initial deviations | 577.46 | 16,720.39 | 16,625.91 | 17,970.89 |
| Hand linear in d | 277.79 | — | — | — |
| Multiply pin stiffness by d | — | 1.20 | 6.69 | 9.93 |
| Zero pin stiffness | — | 16.03 | 34.58 | 44.30 |

Entries are [nominal minus alternative log probabilities or densities](scores.json), in nats. The columns overlap. Positive values favour the nominal prescription. The L1 sign grid selected a source multiplier of 1.1, only 0.325 nats ahead of 1. The transferred multiplier beat the spatial mean by 616.68 nats on late L2 positions, yet lost 53.70 to the nominal rule. At L1 the full sign comparison against a spatial mean was −0.007 nats. The first L2 pin distinction was weak and split two wins each on the primary instrument.

**New openings.** [Before the further eight](REPEAT_PLAN.md) we added a control with identical spatial mean pin stiffness on each write. All pin alternatives preserve the pin detector and its noise. [All 944 writes](repeat.json) enter the position forecast. The longest trial is L2-861257, with 247 writes.

| Alternative | Positions, nats | Tide wins | Without longest, nats | Joint field, nats |
|---|---:|---:|---:|---:|
| Uniform exposure | 1,581.08 | 8/8 | 1,394.91 | 1,700.26 |
| Multiplier 1.1 from L1 signs | 1,797.51 | 7/8 | 1,419.04 | 1,828.30 |
| Zero pin stiffness | 226.90 | 6/8 | 163.32 | 437.69 |
| Multiply pin stiffness by d | 31.14 | 6/8 | 21.35 | 50.99 |
| Multiply by d divided by its area mean | **−0.32** | **4/8** | **−0.53** | **0.19** |

The transferred multiplier now loses even to the spatial mean on aggregate positions. The nominal hand prediction beats the spatial mean in all eight runs by 159.85 nats total. A restoring term helps. Its spatial dependence is unresolved after matching its mean strength. A line at the declared pin scale would be insufficient to infer a particle.

**Three separate field results.** [Opening diffusion](HEAT.md) gives a nonconstant smooth random exposure at age \(r^2\) on distances of order r for \(r^2=o(2^L)\). [Propagation](WAVE.md) gives the corresponding 2+1D massless scalar transfer on a patch over \(O(r)\) writes. [Measured contrasts](CONTRAST.md) cancel the arbitrary incoming motion and give an exact conditional Gaussian law and a continuum covariance for every fixed smooth finite menu of these contrasts. On the actual small spheres, the full L2 detector separates this response from a uniform one. Four broad angular projections leave it unresolved. No quantitative continuum error at these small levels, reconstruction of every measurement or vacuum identification is claimed.

## 2b · What could be shared about spacetime?

The [causal comparison](ORDER.md) found 1,146 two-contact transfers invisible to a graph retaining only dependencies between consecutive journal versions. The two receivers agree on their order once contacts are matched. A version interval counts repair records. The [transport test](MOTION.md) found 50.04% and 49.37% of solitary differences ending on the slower side in the two panels. Both stopped intervals include 50%. No individual identity survives all ambiguous contacts in this reader.

The [metric comparison](METRIC.md) asks whether the same scalar explains the clock, cone and canonical drift with the specified gains. The simple hand account misses the drift even after [allowing a new common factor on every write](DIRECTION.md). The spatial comparison survives removing the longest trial. A fixed screen with this local controller predicts the same reports. Independent depth, a free probe and a change in the source with a calibrated gravitational consequence remain open.

## Scope of the construction

* **Fairness, settlement and comparison.** The [load proof](../unison/PREMISES.md) transfers because the two simultaneous reports share their signal. Fix the ballots and allocation signs when comparing legal contact orders. Float ties abort. Same-copy delivery and the [shared order](ORDER.md) have explicit checks. No all-instrument quantum confluence claim follows from hashes.
* **Sharp conditioning and randomness.** The hand has the prescribed binary projective branch before reset. Gaussian pointers are unsharp. The opening entropy comparison at a fixed reference carries over. Later memory and clock choices remain supplied. The unconstrained maximum-randomness selection of this law is open.
* **Quantum memory and gauge.** A [capped finite instrument](MEMORY.md) suffices at stated resolution. No binary hand sign can distinguish the [unprogrammed five-level extension](../unison/ports/INTEGRATION.md) from a two-level realization with the same phase. No complete set of faithful reversible port responses has been measured here.
* **Holography and the physical targets.** [Arc's two channels](../unison/channels/LIMIT.md) require further ordered correlations and calibration on this instrument. The [physical measurement guide](../unison_dwell/GUIDE.md) sets out dependencies of the 31 tests. This study supplies no new grade and no evidence of a Standard Model spectrum. A negative comparison concerns the detector and hypotheses stated above.

## Replay

Run from the theory repository root with Python, NumPy, SciPy and pytest. The two first commands check the [first manifest](manifest.json) and [repeat manifest](repeat_manifest.json). Add \(\texttt{--regenerate}\) to either to also repeat its entire simulation in a temporary directory and compare hashes. Exact binary regeneration depends on the numerical environment.

~~~sh
python -m model.candidate_laws.unison_tide.law
python -m model.candidate_laws.unison_tide.repeat
python -m model.candidate_laws.unison_tide.read
python -m model.candidate_laws.unison_tide.repeat --score
python -m model.candidate_laws.unison_tide.residual
python -m model.candidate_laws.unison_tide.metric
python -m model.candidate_laws.unison_tide.direction
python -m model.candidate_laws.unison_tide.motion
python -m model.candidate_laws.unison_tide.order
python -m pytest -q model/candidate_laws/unison_tide
~~~

The analysis commands rewrite their own JSON reports. The recorded arrays include no latent oscillator trajectory. Each run contains the repair log, comparison tape and version journal. The [experiment downloads](https://floatingpragma.ai/experiments/lss202-data.html#data-tide) contain exactly those records with the two manifests.
