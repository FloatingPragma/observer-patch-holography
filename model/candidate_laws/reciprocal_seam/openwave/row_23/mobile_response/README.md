# When does a moving charge screen another circuit?

**Two charges on the same ten-link guide read a weaker electric interaction on slow probes.** At inverse rise times 0.2 and 1.2 the charged receiver records **0.845830 and 0.958425** times the direct work. Its independently clocked first transition predicts where half the screening is lost. Writing one extra turn before preparation moves that transition. The same drive and receiver then give **0.619501 and 0.948740**. Holding the charge in its original distribution gives 1 throughout. A second colour circuit reads the same normalized effect without asking where the charge ended.

This is a frequency-dependent **effective electric interaction in a specified mobile charge sector**. The direct price of crossing two circuits stays fixed. The change comes from motion of the charge between writing and reading. The [published test](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127) asks for a scale dependence and onset. [Issue 783](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) allows a different mechanism. The onset here is a charged excitation frequency on a calibrated exchange clock. Its identification with a physical core radius, a vacuum charge threshold or a universal running gauge coupling remains open.

[Initial design](DESIGN.md) · [Second design](RAMP_DESIGN.md) · [Proof and bounds](PROOF.md) · [Pulsed readings](records.json) · [Rising inputs](ramps.json) · [Two work readers](ramp_comparison.json) · [Frequency comparison](comparison.json)

## How the observers compare work

Take the [original rank-49 birth and loader](../../row_02/charged_recoil_grating/README.md) of the Level 202 radius-7904 archive. The manifest for release 20261203-electric-seams-v1 has SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Select the lower stock at 1557806150 and neutral at 1557806151, probability 1/2. The registered dressed transfers load them at 1557806850 and 1557806862. The three colour compensators ensure Gauss balance. Use the [stationary ground filter](../../row_02/stationary_recoil_lines/README.md) of the occupied guide at zero applied turns or with [one fixed turn](../../row_12/flux_period/README.md) already written. All ten target exchanges then run continuously during dwells. Other exchanges and faces are parked. There is no filter on the final distribution.

At 1557806904 the writer sends its colour stock around the ring and back. The neutral at 1557806862 then makes the reverse tour. The [exact swap checks](circuits.py) cover every target holder. On entry the writer displaces whatever was at the starting site and on retreat restores it. Each other stock moved one edge during the first tour and retraces that edge in the reverse tour. Each of its electric writes cancels. The only net change is **−1 electric third on every oriented rim seam**, or +1 on the reverse command. Every stock returns. This is a coherent operation on arbitrary position and winding superpositions because the full swaps have amplitude one. It also works with the second colour at 1557806171. Both access routes, all ring links and the neutral route have recorded enrollments.

At the end the holders measure their reciprocal seam readings in thirds. They can take the work of another full tour by subtracting the sums of squared readings divided by 18 before and after it. Use half the difference between forward and reverse work on copies. The tagged lower itself makes that tour starting at its measured holder. An independent alternative sends the second colour with the same neutral return. Reading the holder once the drive has ended cannot affect the distribution of these diagonal work measurements. For n signed hops of the lower including complete windings, and j net colour turns, the sum of the ten readings is 3n−10j. The two odd work readings and their direct changes per additional colour turn are

| Terminal tour | Odd work W | Direct change D |
| --- | ---: | ---: |
| Lower itself | n−10j/3 | −10/3 |
| Second colour | (10j−3n)/9 | 10/9 |

These prices follow independently by adding +3 or −1 on each seam and squaring. The [terminal records](ramps.json) retain both work signs for each lower holder and winding from −48 through 48. The [colour records](records.json) include biases −2 to 3. The first experiment has two active charged bodies when the lower reads its own work. The second colour test uses three. The neutral, compensators and enrollment remain fixed.

## A finite comparison including the direct term

Use opposite drives on matched copies. Throughout each interval of length d the writer applies a signed whole turn for a short centred dwell and then undoes it. This changes electric energy while allowing the charged tag to move. Dwell clocks are neutral-vacancy exchange comparisons with bright probability sin²(t/2) on the first branch. On the calibrated exposure axis, an ideal dressed swap is a discrete operation between evolutions with no extra dwell. Common switch times, a reversible loader, an ideal filter and the exposure convention are supplied. The clock measures exchange action, with no conversion to seconds.

For an exponential input use the same sign on every pulse and commanded dwell ε d exp(−su) at remaining midpoint time u. The inverse rise time s is determined by the ratio of two dimer-calibrated doses one action apart. Every setting covers 64 actions. The [acquisition](ramp.py) uses the durations read back at the stated clock division and omits unresolved zero durations. Use ε = 1/2000.

**Immediately before the odd work comparison**, in the positive arm add a whole forward writer tour with probability ε, otherwise none. In the negative arm use a reverse tour with the same probability. This terminal comparison was specified during review of the first data. It needs no fractional turn. The coin is independent of the incoming pulse history and all outcomes count. A terminal turn has zero additional dwell. In each final word W moves by exactly ±D. The [mixture](mixed.py) therefore predicts the actual two means from the recorded basis prices. The ramp also propagated the extra forward-write arm on both drive signs. Reflecting that price through the unshifted one checks the reverse branch. For either receiver the total coefficient is

    C = (mean positive mixed work − mean negative mixed work) / (2 ε D).

It is one for a frozen target, including on the initial profile of the mobile comparison. With no target on the guide the colour reader also gives one. For the unbiased s = 0.5 trial the two lower means are −0.001484016717 and +0.001484016717, giving 0.890410. The colour means are +0.000494672236 and −0.000494672236. Their factor and signs cancel against the independently calibrated prices.

| Inverse rise time | C, no bias | C, one turn |
| ---: | ---: | ---: |
| 0.20 | 0.845830 | 0.619501 |
| 0.35 | 0.867077 | 0.727825 |
| 0.50 | 0.890410 | 0.809958 |
| 0.80 | 0.928680 | 0.900037 |
| 1.20 | 0.958425 | 0.948740 |

At spacing 1/8, the 0.5 trial retains more than half the static reduction before bias and less than half after. The proof predicts a **unique half-screening rate within 0.689622–0.692301 or 0.397403–0.424296** in the weak continuous comparison. The intervals apply to that response function. Directly sampled rates bracket the crossings more coarsely. The held 0.8 and 1.2 readings and the biased bank were forecast without fitting a response. At both tested spacings, 1/4 and 1/8, the two receivers agree within 7 × 10⁻⁹ and all discrepancies from the weak continuous prediction are below 0.000225. The weak prediction on the actual finite grid is within 0.00000059. The first charge profile alone gives no such forecast.

## Changing the incident frequency

On separate copies set the real and imaginary drive to the two components of exp(−iωu). Each pulse duration is εd times the absolute component with orientation given by its sign. Run the opposite preparation too. Only the real component has a direct terminal turn since the imaginary component ends at zero. The weights and spacing are independently clocked. For 64 actions at unit spacing and ε = 1/2000, the **induced** magnitude |C−1| is

| Radians per action | 0.2 | 0.4 | 0.7 | 1.1 |
| --- | ---: | ---: | ---: | ---: |
| No bias | .035200 | .096048 | **3.575169** | .103261 |
| One turn | .059712 | **5.662005** | .434702 | .054665 |

The peak moves with the independently measured transition. Both winners persist at double duration, double pulse widths and half spacing. The exact bound in [PROOF.md](PROOF.md) predicts the winners on the weak limit of all three schedules using only the isolated first line, its strength and a bound on everything above it. Peak heights depend on duration in this lossless guide. One should not infer a finite steady gain at resonance.

## Scope, counterexamples and replay

This experiment measures polarization of a mobile lower stock in the [registered controlled apparatus](../../../SPEC.md). The enrolments, rank and service are archived. The pulse and detector results are calculated expectations on commissioned copies. The tagged sector, the ten simultaneously active bonds, common electric and exchange action, parking of the other terms, pulse durations and balancing preparation are supplied. A fixed ground profile with no motion, a constant direct interaction alone, and changes in observation duration cannot reproduce both banks at fixed geometry. A separately installed oscillator with the same transition frequencies, matrix elements and circuit work could reproduce the weak readings. A controller told the entire waveform could synthesize the result. A constant microscopic charge combined with the measured motion already accounts for it. The conditional ground selection and empty-guide alternative are important limits on its physical interpretation.

From the research repository with Python, NumPy, SciPy and SymPy run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_23/mobile_response
m=model.candidate_laws.reciprocal_seam.openwave.row_23.mobile_response
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B -m "$m.drive"
python3 -B -m "$m.ramp"
python3 -B -m "$m.decode" | diff - "$d/comparison.json"
python3 -B -m "$m.read_ramps" | diff - "$d/ramp_comparison.json"
python3 -B -m unittest -v "$m.test_response"
~~~

The first two commands reconstruct all circuits and finite histories. The other commands recheck the receipts and independently reconstruct the linear response, bounds and negative controls. The study uses committed RER comparisons. It has no dependency on the Collider's separate pair-coupling study.
