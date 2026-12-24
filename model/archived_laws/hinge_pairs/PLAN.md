# Can repair change the clock and the transport by one measured factor?

This is a test of Hinge Pairs. The final law remains open. On [Hinge Corners](../hinge_corners/FREQUENCY.md#changing-the-source) changing the opening changes the launch but all aligned transfers agree. [Hinge Return](../hinge_return/RATES.md) stores one word per reversal, with different changes in the two rates. We want a change of **one coefficient** in the measured relation between an external signal and the local oscillation. The test must distinguish that coefficient from elapsed time.

## 1 · A constraint on retained words

Eliminating the lanes requires that reversing a signed delivery twice negate the word. To preserve this identity on new real memory, its local transport $J$ must have $J^2=-I$. Its dimension must be even by determinants. A signed pair $(a,b)\mapsto(-b,a)$ works. Its contributions to the signed sum of an equal launch cancel. Keep one such pair per reversal at **each** corner of a home. Among signed permutations without a link to another home, two is the least positive number of words with this property. The number of pairs per reversal and the way they couple are design choices.

Retain the [corner correspondence, internal exchanges and launch](../hinge_corners/PLAN.md). At a home with $r$ incident reversals each corner now reflects its $d=5+2r$ inputs about their mean, including the pairs. Use the same initial value on all inputs of a corner. Advance the pair exactly once per local receipt group. There is no separate oscillator frequency, random update, duration or distance in the operation.

**A1–A3.** Test the accessibility of the retained comparisons, with all openings settled by the actual tree repair. This neither constructs the full port current nor checks refinement. Orthogonality leaves a relative entropy rule open. As in the [earlier laws](../../candidate_laws/README.md), private randomness or a measurement update supplied separately would leave the quantum premise open.

## 2a and 2b · Reserve two readers on ordinary releases

Write $m$ for the five or more inputs averaged at each corner after undoing the integer gain. Let $L$ be the incoming signed external sum with endpoint transport. Let $K$ take the previous corner minus the next. The [elimination](../hinge_corners/FREQUENCY.md#eliminate-the-individual-lanes) predicts

$$
m_{t+1}-m_{t-1}=\frac{2}{d}(Lm_t+Km_t).
$$

Infer the coefficient twice, without giving either reader the counts. First use only the sum across corners. Then use only corner differences, eliminating the external contribution by taking a determinant against it. Preserve all absent or parallel comparisons. Calibrate the reply gain on the first two deliveries and recover the means by the external reports. The contacts, orientation and matching by ordinal are supplied.

Start on Level 0 with seed 14130248 and root 0. Check every lane of 25 deliveries against independent execution. Require nontrivial agreement and a change of coefficient before going further. Continue on Level 2 with 14130249 and Level 3 with 14130250. Use root 7 and reversed priority on Level 3. Include the unchanged Hinge Corners as control on the same openings.

* Use only means 1 through 8 to estimate both coefficients at every home. Count the homes with an informative reading and retain all failures. Check whether each estimate agrees with the number of reversal marks recovered independently from initial returns.
* From sums alone predict the two differences at every home for 16 more arrivals. Use just the two final initial contrast readings as initial conditions. Test the reverse prediction too. Recurse without refitting. Report incomplete coverage if a required coefficient is absent.
* For the two-step response also test the mixed term where the coefficient changes across a link. Deleting it leaves both the sum prediction and the predictions in a uniform region unchanged. Use the measured rate field from sums for this comparison.

No clock identification follows from fitting a common finite difference. Compare principal phase frequencies and first arrivals separately. A measured change in local storage would still admit a surface apparatus explanation. Neither a source of stress nor gravity follows.

## 2a and 2b · Reserve a signal which crosses a change of memory

The first estimates agree across all homes of the three Hinge Pairs runs. The control lacks a separate difference estimate at home 1274 of Level 3. Test the travelling response independently. Select the following route using only the graph, tree and contact lengths. The upper row gives the ordered homes. Each lower home is off the path and shares a tree side with the one above it.

~~~text
193 204 198 199 196 240 216 219 217 222 210 211 208 656
258 207 265 197 264 243 292 218 294 223 289 209 288 659
~~~

Use the [threefold apparatus](../hinge_return/BEAM.md) on Level 3, with Hinge Pairs pilot 14130251 and root 0. Put the same changes on all three copies of the path before repair. Mark both ends by reversing their listed sides. In the interior reverse the listed sides at positions in each of the following sets, counting from zero.

~~~text
{}   {5}   {6}   {5,6}   {4,6}   {5,7}
~~~

Negate the three opening signs of the first emitter on copy zero and the last emitter on copy one. Keep the third path for the reference. On a separate release leave the two emitter changes out at setting {5}. Execute all 15 arrivals of each release including the return reports for reading the fourteenth mean. Use fresh records for Hinge Corners, with the same pilot seed and apparatus. Use the scalar estimates on the reference copy from means 1 to 8. Retain unidentified rates.

**Predictions before the signals.** Write $b_h$ for the coefficient of the centered first difference, expected to equal $2/d_h$. In each direction take the difference between the reference mean and the probe mean at the receiver, divided by two after calibration. No difference should arrive before 13. At 13 expect the initial triple carried along the unique route with the product of its signs and the factor $\tfrac12\prod_{j=1}^{13}b_j$ in route order. The extra response at 14 should be $K$ applied to this triple times

$$
\sum_{j=0}^{13}(-1)^{13-j} b_j.
$$

For the forward probe expect respectively $0,-4/35,4/35,0,8/35,-8/35$. Reverse the direction and all six signs should reverse. On Hinge Corners all six coefficients should vanish. The two single changes should have the same attenuation, and the sum over corners should miss their distinction at 14. The extra reading concerns polarization of a delivered contrast. It need not be a change of the first possible arrival or of physical duration.

## 2a · Can one home read two phases and transfer their rate?

The two estimates on ordinary releases concern the centered difference. Test **elapsed phase** separately. A [two-frequency theorem](../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean) needs two zero mean phase deficits with an irrational frequency ratio under one elapsed-time distribution. A [Hinge clock](../hinge/PHASE_READOUT.md) uses globally identified bands on twenty homes. Here ask whether a single home can identify both frequencies and its elapsed interval without external reports, given a regular preparation.

Use the [six disjoint disks](../hinge_return/RATES.md) of radius 30 on Level 5. On 14130252 leave the first three with zero incident reversals and give the last three one. On 14130253 swap roles. Use the same opening procedure on Hinge Corners for the first setting. Start from the first incoming signs on the corresponding pilot and restore the regular frames. On the first half of each chart put $a=\lfloor x/2\rfloor$, $b=\lfloor y/2\rfloor$. Give every site the frame factor $(-1)^{a+b}$. At sites of even $x$ and $y$ negate that factor unless $a-b$ is divisible by three. Make no further change on the second half. Count this as a supplied periodic preparation, valid only within the tested horizon.

Predict that each centre's nine external words **summed there** have five temporal components on the even arrivals. In the regular signed comparison the square of $B=A^2+3I$ acts as six minus the triangular sum after the alternating frame change. The constant pattern gives $B=0$. The modulation of period three gives $B^2=9I$. Thus $-A^2$ has settings 3, 0 and 6 on this launch. Expect two cosines $1-6/d^2,1-12/d^2$ and a constant from the zero setting, after gain correction.

* Fit a monic order-five recurrence to the first ten even sums with **no** input gain, contacts, setting, repair count, addresses or later data. Require full rank and positive real gain. Predict the last five even sums. Reject a missing component or any other frequency. Fit the control separately.
* Give the reader an unnumbered window of five consecutive even sums and the first window as reference. Allow an unknown nonzero common multiplier on the second window. Measure the two phases, infer the start within 0 to 10 paired intervals and test all eleven windows. A window averaging adjacent alignments should fail the exact common phase test. Quantify a finite range for rounded readout after calibration.
* Compare the two separately measured principal rates between settings. Test a common affine conversion with fixed detector scale. Distinguish the sampled interval on this preparation from proper duration.
