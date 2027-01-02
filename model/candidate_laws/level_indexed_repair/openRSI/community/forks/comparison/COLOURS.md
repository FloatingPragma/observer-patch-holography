# Can two identical emitter books keep their frequency ratio?

**2a and 2b · A test of the angular calibration at 33.** Change only the replacement decisions at 7. Observers 96 and 38 retain identical local payment histories across the two runs and 33 counts the same ratio of their replies. Can their frequencies also keep that ratio in a spatial survey after a change of frame? **No, under the contact and optical interpretations below.** Even allowing every orientation of the three arms, the smallest factor by which the ratio must change exceeds 1.00557920.

There is a sign test. Grant that 38 and 0 are less than a right angle apart in the D2 survey. If the frequency ratio in the survey frame can change by a factor at most 1.02, **all three angles must be acute in both**. This is a conditional comparison of clocks and bearings. No frequency stability, clock rate or light propagation law has been measured by assigning units to a payment.

[New books](colours.gz) · [Native run and exact replay](colours.py) · [D2 comparison](CALLS.md) · [Two spatial completions](HULL.md) · [Law](../../../../SPEC.md)

## What was measured

Use the settled [CALLS opening](CALLS.md#local-decisions-and-the-comparison-at-33) on level-indexed repair v0.1, Level 2 seed 1492 after 14 million units at 58. Each new trial admits one unit at 33. Continue the leaf replacements until a collection without replacement. Use D2 or, on a separate copy called D0, disable all replacements at 7. Keep those at 1 and 37 unchanged, on their own collector counts.

Before the D0 run we predicted the following branch periods and reply counts from the earlier doors and the local rule. The 0 and 7 branch on D0 gives `10100100` by the [two collector issues at 7](HISTORY.md#which-schedules-pass-the-twelve-trial-tests).

| Schedule | Periods in calls to 96, 38, 0 | Returns in those periods | Trials in the implied joint cycle |
|---|---|---|---:|
| D0 | 123, 703, 8 | 48, 329, 3 | 1,222,161 |
| D2 | 123, 703, 81 | 48, 329, 39 | 3,876,195 |

Each run covers **703 complete turns** of 33 in order 96, 38, 0. The two appended books at 96 agree byte for byte through all 1,644 entries and those at 38 through 1,974. Each attached branch also agrees in every issue, receipt and local grant. Both receipt priorities passed separately. Reversing the traversal preserved the records.

[Closure at the measured periods](CALLS.md#what-was-run-and-what-follows-exactly) proves that the two unchanged branches keep producing the same records for as long as storage permits. Only one unit travels and 33 serves each branch once per turn. The new full counts follow by recurrence. In particular the ratio of replies from 96 and 38 at 33 over a common whole number of periods is
$$
 \frac{\nu_{96}}{\nu_{38}}=\frac{48/123}{329/703}
$$
in both experiments. This ratio compares counts inside one receiver interval. Each emitter sends one of these replies per three issues on its own book. These statements require no elapsed time.

## A proposed relation between signals and bearings

Make three additional assumptions.

1. At 33 the three streams can be represented by future null rays. In its local frame the positive frequencies $\nu_i$ have the ratios of the long-run reply counts. The three angles between the rays in this frame are stable across the two schedules. The angles can be unknown and unequal. The [installed face](../../../../PORTS.md) gives one candidate, conditional on interpreting local gateways as directions.
2. Within each schedule, a single Lorentz change of frame relates these three rays to the three directions of a spatial survey at 33. It may change between schedules. Let $\Omega_i$ be their frequencies in the survey frame. This treats the streams as steady signals for that comparison. It makes no prediction about a transfer with direction-dependent filtering or changing aberration within one experiment.
3. At a completed trial, 33 marks its last called neighbour and all neighbours whose latest call returned. Use one vote per completed trial. Interpret the three single mark probabilities, the joint probabilities for pairs 96 with 38 and 38 with 0, and the triple as the corresponding squared lengths, squared parallelogram areas and squared parallelepiped volume of the survey in a consistent unit. Withhold the pair 96 with 0. The probabilities are observer readings and their geometric interpretation is an input.

Number the arms $1,2,3$ in the order 96, 38, 0. Write $h_{ij}=1-\cos\theta_{ij}$ for the local angular factors and $g_{ij}$ for their survey counterparts. The [null-vector comparison](../../../../experiments/flight_kinematics/README.md#two-independent-local-readouts) gives
$$
 \nu_i\nu_j h_{ij}=\Omega_i\Omega_j g_{ij},\qquad
 \frac{\Omega_1}{\Omega_2}
 =\frac{\nu_1}{\nu_2}\frac{h_{13}}{h_{23}}\,
 \underbrace{\frac{g_{23}}{g_{13}}}_{K}.
$$
The second identity uses two inner products with the third stream. Its frequency cancels. So do any common frequency units in either frame. Between runs the first two factors on the right are fixed. The larger divided by the smaller of the two survey frequency ratios must therefore equal the corresponding factor for $K$.

This constraint is sharp for the three rays. For any positive local frequencies and any noncoincident local directions, the three pair equations uniquely determine three positive survey frequencies. For instance $\Omega_1^2$ is the product of the required frequency products 12 and 13 divided by product 23. The two null triples then have identical Gram matrices with positive off-diagonal entries and zero diagonal. This matrix has nonzero determinant twice the product of its off-diagonals. The span contains a future timelike sum, so its orthogonal complement is a spacelike line. Extend the isometry of the triples across that line with the sign giving a proper transformation. The timelike sum fixes time orientation. No fourth ray, source range or motion between trials is constrained by this construction.

## The eight possibilities per survey

With the notation of [HULL](HULL.md#the-missing-distance), let $b,a,c$ be the singles, $m,n$ the two given pairs and $V$ the triple. The possible Gram matrices have the form
$$
 G=\begin{pmatrix}b&x&z\\x&a&y\\z&y&c\end{pmatrix},\qquad
 x=\pm\sqrt{ab-m},\quad y=\pm\sqrt{ac-n},\quad
 z=\frac{xy\pm\sqrt{mn-aV}}a .
$$
These are the two pair minors and the determinant equation. The measured inputs give $b,m,V>0$ and eight positive definite matrices in each case. Index them by the signs of $x,y,z$. Thus
$$
 K=\frac{1-y/\sqrt{ac}}{1-z/\sqrt{bc}} .
$$
No grant price or entropy enters this calculation.

With $x,y$ both positive the [two HULL choices](HULL.md) give the following values. Numbers here and below are rounded down within $10^{-8}$.

| Bearing of 96 versus 0 | $K$ at D0 | $K$ at D2 | Change factor if the sign stays the same |
|---|---:|---:|---:|
| Acute | 1.08275957 | 1.06269328 | 1.01888248 |
| Obtuse | 0.58850703 | 0.64913594 | 1.10302155 |

Changing from acute to obtuse costs a factor 1.66800124, and the reverse costs 1.80574439. Staying acute requires a **decrease** in $\Omega_{96}/\Omega_{38}$, staying obtuse an **increase**.

Now grant just $y>0$ in D2, leaving both signs open in D0. Among the 32 choices the smallest factor is 1.01888248, attained only with all angles acute. The second smallest is 1.02561270. The 1.02 threshold was chosen between these values after the comparison. With **all** signs free, four of 64 choices fit that threshold. The minimum becomes 1.00557920 at signs $(+,-,-)$ in both panels. This control shows why the independent orientation matters. Exact transfer of the ratio fails in every case.

Specifically the four surviving transitions at 1.02 before supplying any sign are
$$
 +++\to +++,\qquad +--\to +--,\qquad ---\to ---,\qquad +++\to --- .
$$
The withheld pair probability agrees with $bc-z^2$ precisely when the three signs have positive product. Requiring this last comparison in both experiments leaves just the first two transitions. Thus even all seven probabilities together with the bound on frequency change leave a sign ambiguity. The two survivors make opposite predictions for $\Omega_{96}/\Omega_{38}$ from D0 to D2. It **decreases** on $+++$ and **increases** on $+--$.

## A second test including the changed branch

Instead of giving an orientation or using the withheld pair, constrain all three survey frequency ratios. Now the comparison includes the stream from 0, whose local history changed. This is a separate assumption. Write $r_i$ for the three return counts divided by their respective periods, and for each arm $i$ let $j,k$ be the other two. Put
$$
 D_i=\frac{r_i(\mathrm{D2})}{r_i(\mathrm{D0})}
       \frac{g_{jk}(\mathrm{D2})}{g_{jk}(\mathrm{D0})} .
$$
The inner product comparison gives $D_i/D_j$ as the factor multiplying $\Omega_i/\Omega_j$ from D0 to D2. Its reciprocal gives the reverse change. The largest change factor across all pairs is $\max_i D_i/\min_i D_i$.

The 64 choices give a minimum 1.17774940, uniquely for all angles acute in both panels. The next smallest is 1.20040237. Hence a bound of 1.2 on **every** pair would select the acute surveys even without a measured orientation. This threshold also comes from the calculation. It is a proposed test, with no tolerance for uncertainty beyond the stated margins.

## What remains to measure

If the two branches use only their own identical histories to set the ratio of signal frequencies in the survey frame, with a fixed relative unit and unchanged relative propagation factors, they predict exact transfer. That conjunction fails the test. It is still possible for identical books to correspond to different rates in the survey through differential redshift, changed propagation, or a different assignment of signals to directions. Nothing here attributes the required change to gravity. Independent measurements of a stable local sky, one sign and relative frequency transfer would test this interpretation.

Run `python3 -IBS colours.py` here. In the model environment `python3 -IB colours.py --acquire` regenerates D0 with both priorities and traversals and checks the complete uncompressed records.
