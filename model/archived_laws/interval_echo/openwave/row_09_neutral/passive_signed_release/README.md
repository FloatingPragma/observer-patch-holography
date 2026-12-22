# A light, charge-balanced release under static native evolution

On the six- and eight-dimer strands, a local observer confirmed the upper heavy core before flight. At the later appointment, the core observer recorded a lower remnant and the receiving observer recorded a positive ordinary energy loss with zero signed material charge. The strand's generator was fixed between launch and readout. A contact-power measurement accounts for the receiving material's energy gain. [Protocol](PROTOCOL.md) · [All records](results.json)

| Probability or energy per original launch | Six dimers | Eight dimers |
| --- | ---: | ---: |
| Lower remnant, zero charge and light clock, probability | 0.012871947 | 0.011724368 |
| Lower bound on pre-opening light excess over the same remnant in controls | 0.010407627 | 0.009732879 |
| Lower bound over all parent outcomes in the controls | 0.007474770 | 0.007042503 |
| Pulse-induced gain in the receiving strand's ordinary energy | 0.640892 | 0.656059 |
| Independent integral of power through the source contact | 0.640893 | 0.656059 |

The first source read admits 0.999999960 of the original launches on either strand. The terminal timing range is positive and below 0.934006 exchange units. That ceiling is the lower endpoint of the independently clocked smaller upper-to-lower transition, whose interval is [0.934006, 0.934198]. The upper core's formation interval is [33.605988, 33.606084]. The calibrated receiving lines are 0.61887 and 0.83440 on six dimers, and 0.57050, 0.72282 and 0.89651 on eight. Their 99 percent Ramsey half-width is 0.000048. All are below one tenth of the initial heavy formation energy. They cost between 61 and 96 percent of the available smaller transition. [Source clock](../passive_decay/calibration.json) · [Strand clock](../extended_decay/strand_lines.json)

## Compare the two charge meters

The aperture starts at the 75–80 seam on six dimers and at 193–200 on eight. The late short blank-seam exchange admits both nonzero signs on these same trials. With the initially upper source, their overall probabilities are 0.0001774 and 0.0001621 on six dimers and 0.0001484 and 0.0001477 on eight. The complementary meter reads the opposite sign in each case. Both pointers conserve their own loads and read the dimer on their side via separate restored native routes. Every other dimer retains its prepared total. Comparing the two pointers with an independent physical inventory census gives the whole aperture and its complement. The decoder refuses an unbalanced pair. The same final phase and coherent clock distinguish reference transitions on either signed stock. On six dimers these signed standards read 1.04857 and 0.85464 with respective resolved-bin probabilities 0.34329 and 0.28937. On eight they read 1.00000 and 1.41421 with probabilities 1.00000 and 0.49024. [Native routed operations and full outcome channels](measure.py)

An external neutral two-rail reference also gives the relative electrical response. The refocused native plate interaction has diagonal cost $8(n-r)^2+\mathbf1_{n\ne r}/2$, where $r=0,2$ is the reference arm. Their difference is $65(1-n)/2$. At the independently specified contact dwell $8\pi/31$, the common quadratic phase is an integer turn. The relative rotation with respect to the balanced 01 stock therefore changes by opposite signed phases on 00 and 11. The complete ternary circuit preserves the same amplitude on the two balanced orientations and yields identical reference output for every stock when its contact plates are disconnected. Since each material rail carries either 0 or 1 and its memory contribution is fixed, exact balance also gives zero change in any uniform additive load-and-memory charge. The neutral reading concerns the excitation on this material and the recorded response to this external reference. [Independent reference design](../../../../../experiments/material_inertia/pair_spectrum/native_source_probe/README.md) · [Complete quadrature records](results.json)

## Why the early light signal survives the read

For an unchanged-inventory outcome the opening gate acts as $K_0=I-(1-\cos(\pi/128))D$, with $D$ the unlike-rail projector. Write $L$ for the calibrated low-band absorption part and $B$ for all other inputs to the same clock label. Then

$$
\|(L+B)K_0\psi-L\psi\|
\leq \bigl(\|B\|+(1-\cos(\pi/128))\|L\|\bigr)\|\psi\|.
$$

The bound counts interference from all non-light frequencies and the biggest light amplitude the opening could create in the measured charge-zero branch. It uses the norm of each recorded parent cohort. The end detector timing is coupled to an inverse native preparation of the cold strand, with a separate calibrated reference on each signed branch. All complement and refusal outcomes enter the denominator. The matched source cut has an active receiver and no pulse-induced marginal excess. The raw parent-plus-light coincidence on the cut stays in the archive. Both primary lower bounds also survive comparison to the full control marginals, which grants that every background hit might occur with a lower remnant. [Lean bound](ReceiverBound.lean) · [Independent timing comparison](test_measure.py)

The parent launch adds about 33.505 energy units. During flight a C,D power read on separate cohorts gives the three probabilities for power −1/2, 0 and +1/2 from a C rail and D quadrature. The integral agrees with the ordinary receiver energy gain within the certified midpoint quadrature radius 0.02344 per arm. This ties the gain to the registered crossing before the aperture or clock acts. In the separately recorded readout intervention, parking both physical C,D heads changes the energy by −47.25 and −47.19 in the excited cohorts when their full head energies are included. The phase operation and reference preparations used for the read have their own supplied controls. The recorded lower-remnant/light probabilities use the same early material, and the clock bounds address the effect of opening on the measured light amplitude. The power integral is a comparison between cohorts.

## Changed flight laws

Doubling the dimer exchange keeps both signs readable and preserves an independently injected distal orientation difference of −0.03196 and −0.03446. All positive lines of all three charge sectors lie outside the fixed affordable window in this arm. With the charge-crossing seam continuously open during flight, the matched cold receiver is in surplus with probability 0.999969 on both mounts. Its neutral light window gives no resolved pulse excess. The passive release result concerns the commissioned weak strands with the specified late charge boundary. The source, triangle heads and original strand design took Row 9 as input. A common-candidate inference requires its own source and detector evidence.

The continuous-opening cold preference also has a finite bound independent of diagonalization. On six and eight dimers the minimum Gershgorin floors of the non-surplus block are 611 and 765 in the common absolute energy convention. A single sharp surplus word gives an upper bound of 537 and 689 on the cold energy. The whole off-block norm is at most one half by its maximum absolute row and column sums. Projecting the ground eigen-equation gives a non-surplus probability at most $1/(1+4G^2)$ for gaps $G=74,76$. These bounds cover all non-surplus outcomes and rule out a cold balanced starting guide on this continuous native mouth. [Checked half-integer blocks](test_measure.py) · [Bound calculation](ReceiverBound.lean)

The machine receipt gives signed floating centers, their sum error and nonnegative intervals around the complete physically nonnegative receiver laws. The numerical radius of $4\times10^{-10}$ is separate from the simulated Ramsey count intervals. Tiny signed subtraction residuals are retained with the centers. The replay verifies against the archived laws. It can acquire to a distinct path with `--acquire PATH`.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
scope=model/candidate_laws/interval_echo/openwave/row_09_neutral/passive_signed_release
pkg=model.candidate_laws.interval_echo.openwave.row_09_neutral.passive_signed_release
.venv/bin/python -B -W error -m "$pkg.measure"
.venv/bin/python -B -m pytest -q "$scope"
(cd Lean && lake env lean -j1 "../$scope/ReceiverBound.lean")
```

## Independent check on the powered short echo

A separate three-dimer native oracle multiplies every vacuum-analyzer gate on all 64 rail words. It builds the coherent finite clock from the 8,189 distinct summed delays in four 2,048-label registers. On the unopened material its vacuum-and-clock acceptance agrees with the long-guide covariance reduction within $1.74\times10^{-12}$ across the cold and excited sources, both source readings and omission of the source read. The prepared reservoir and the terminal vacuum are both even under the product of the exchange signs. The direct vacuum-and-clock acceptance on the cold source is below $6.5\times10^{-30}$. [Native oracle](short_echo_audit.py) · [Audit output](short_echo_audit.json) · [Powered calendar](../../row_20_electric/guard_echo/short/PROTOCOL.md)

```sh
.venv/bin/python -B -W error -m "$pkg.short_echo_audit"
```
