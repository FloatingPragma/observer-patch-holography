# Two flashes timed by the strict pair and its balancing charge

**The two hands agree after electrical calibration.** A pair formed at 59 times two light arrivals using its own exchange phase. So does the colour that balances the preparation at owner 0. Both recover one field comparison between the marks. The same result holds at 22 and 0, for all four enrollments in which X and Y hear the same flash and every accepted stock word. There is no resolved extra clock multiplier on these readings.

Why calibrate? The very same pair can turn in opposite directions depending on how the observers reunite its arms. The difference follows the electric readings along those paths. A change of clock phase by itself would give the wrong answer about a common lapse.

[Plan](DESIGN.md) · [Events and quadratures](readings.json) · [Simulation](measure.py) · [Independent tests](test_hands.py) · [Phase algebra in Lean](Hands.lean) · [Common listening](../LISTEN.md)

## Who reads the hands?

Use release 20261203-electric-seams-v1, seed 2026120113. The receipt gives both journal and manifest SHA-256 values and hashes the original listening record. These are simulated follow-ups on the released and fully enrolled surroundings at each centre.

1. Use the [four accepted masks and their original strict trigger](../LISTEN.md). Keep all 49 spare words when Y is present, all seven when Y is missing, and both collar outcomes in each case. A birth already puts the lower and upper stocks on X and its served neighbour in a coherent singlet. That neighbour is Y, except when Y is missing and B serves instead. In the latter case Y holds a vacancy flanked by two neutral upper witnesses. A direct exchange of either such pair has zero electric write. It supplies no passive electric clock at Y.
2. Use the same six witnesses and the full [exterior balancing tree](../../../consensus_code/instrument.py). Every preparation places a colour at 0 and an upper neutral at 16. This pair supplies the second station, including when Y is missing. Split it equally by dressed exchange with a zero phase reference. The outward writes are $+3$ on X's pair from the lower-first word and $-1$ on 0's pair from the colour-first word. Both hands run together. Neither receives any further material drive until its terminal reading. The split, phase reference, charge readout and coherent analyzers are supplied. Station 0 is a balancing owner on these small charts. We do not assume it lies at a known radial distance.
3. Send the [first fixed circulation](../listen.py) and its opposite a comparison later. Repeat with both polarities reversed and then with the second fixed launch. At X and 0 detect the first signed electric difference exceeding $10^{-5}$ by omitting the second launch on a copy, then omitting both. Each first event at X agrees with the original record. Both receivers see the two marks one local comparison apart. An emission can touch owner 0. This experiment does not claim a long-range signal path to that station.
4. On copies read two exchange quadratures at each arrival. Real and imaginary means $u,v$ give binary probabilities $(1+u)/2,(1+v)/2$. At X reunite the arms directly and by each of the two paths along the adjacent faces. Conjugate the last exchange by swaps along the path up to its final edge. The intermediate occupants return unchanged. The replay verifies the signed current $m$ on every route with the native full exchange. After finding eight zero direct readings at 0 we added the shortest face bypass there, a pentagon where available. The registered Level 1 reference is a bridge and has no bypass. No path or word is dropped.

### Which preparation transfers?

Retain the **entire** initial mean electric field of the [work comparison](../NOTE.md), including the tree currents and the nonminimum transverse field. Magnetic means start at zero. Passive phase readout uses the [c4 and c5 construction](../../../../../../SPEC.md#declared-construction) with zero extra central phase and a c5 packet displaced to these readings. A packet has finite spread. The sharp link ledger alone would not specify the phase experiment.

For an arm with mean $F$ on a link the packet contributes $F^2+\operatorname{Var}_5(E)$ to the squared reading. Subtract the vacuum variance on a copy with the same mask. The strict exchange maps the two packets exactly to one another at birth. Hence its initial odd probability is one. For a Y that serves, each outside contact contributes odd probability $1/4$ by the equal weak occupations. For Y missing, the two outside contacts each give $8+1/2$. The reference split touches none of these links. The subtracted Y work is therefore $27/16$ or $17$ as before. The matched subtraction matters. Over these charts the removed vacuum cost ranges from 0.315111 to 1.392962. This is a transfer of the calibrated work and the mean listening records, not a statement that a sharp pointer and a coherent packet have identical statistics.

Both hands affect the fields. The opposite pair remains in orthogonal material words, so average the two complex fringes with their original weights. Holding the compensator in its first word instead would change an X fringe by up to 0.010996 at 22. The corresponding change at 59 rounds to zero at twelve places. The receipt retains these differences.

## The one-comparison identity

Let $Z_b(t)$ be the complex fringe at one station, $b=\pm1$ the sign of the launch program. Use the same route $m$ at both endpoints. At the earlier event on separate copies read the mean electric field $\bar E$ on that route, averaging the two polarities and all arms. Then on the unwrapped branch

$$
 \delta=\tfrac12\arg\prod_{b=\pm1} Z_b(t+1)\overline{Z_b(t)}
        =-\frac{m\cdot\bar E(t)}{54}.
$$

The field factor is measured once at the earlier event. No sum over an inferred clock duration is used. Both polarities cancel any contribution linear in the common optical program, including a second kick just after the earlier reading. The reference sector average is valid here because the two contributions have equal visibility, phases affine in the other write, and positive relative cosine at both arrivals. The full phase changes are inside the half-angle branch on every comparison.

To derive this, use the [electric displacement convention](../../../../../row_27/pentagon_light/proper_frequency/README.md). The difference between the direct write and a bypass is a circulation, so both have the same longitudinal projection. Minimum fields $L,R$ for the two charge assignments contribute
$-(\|R\|^2-\|L\|^2)/108=-m\cdot(L+R)/108$ per comparison.

For each transverse mode put $\cos\theta=1-\lambda/18$, $\omega=3\sin\theta$, $r=\sqrt{36\omega}$. An electric write $m_j$ has real displacement $k=m_j/r$. Write $a+ib$ for the mean of the two coherent amplitudes in that mode. The electric mean is $r(a+\lambda b/(6\omega))$. This follows from the c2 step with an initial real displacement and rotation by $e^{-i\theta}$. The vacuum quadratures each have variance $1/4$, giving electric variance $9\lambda/\omega$ in this mode. Use squared transverse eigenvector components for the link variances.

The common free rotation and any common real kick preserve the transverse overlap when the kick's Weyl phase is retained. Moving the left arm by $k$ for the terminal comparison adds $2kb$ to its relative phase. During one comparison this term changes by

$$
 2k[(\cos\theta-1)b-\sin\theta\,a]
 =-\frac{m_j}{54}r\left(a+\frac{\lambda b}{6\omega}\right).
$$

Sum over modes and include the longitudinal term. [Hands.lean](Hands.lean) checks the real algebra of the rotations, common kicks, terminal operation, two phase contributions, sign averaging and the common-gain test. The mode identification, phase branch and observation records are separate. The simulation follows the full arms and overlaps. The independent check uses integer c2 polynomials on the signed paths to recover the meter values, including exact zeros.

## What distinguishes the readings?

At 59, registered surroundings, no refusals and both spare stocks upper neutral, the measured phase increments in radians are

| Recombination | First launch pair | Second launch pair |
|---|---:|---:|
| 59–58 | −0.00643102 | −0.00515779 |
| Via 56, 40, 43, 41 | −0.01086178 | +0.01886020 |
| Via 57, 77, 79, 76 | +0.01768356 | −0.01504810 |
| 0–16 | −0.00925926 | −0.00925926 |

A single elapsed time per event pair and a constant gain per line would give a zero two-by-two determinant. Even using unsigned increments on the first two paths leaves an absolute determinant above $6\times10^{-5}$ radians squared. The events and stocks are the same for the different paths in each column.

The 616 accepted chart and word combinations times two pulse programs give **1,232 paired intervals**. Of the 5,852 line comparisons, 5,844 have nonzero electrical splitting. All recover $-54\delta/(m\cdot\bar E)=1$ within $1.3\times10^{-8}$. The other eight occur on 0–16 with fully enrolled Level 1 surroundings, B missing, and both spare labels in $\{5,6\}$. Their meter values are exactly zero. The pentagon path via 4, 8 and 12 has meter $-1/6$ and phase $1/324$ radians there. Thus **every** interval has a working reading at each station. Injecting a 10% endpoint change in elapsed phase on the nonzero lines returns 1.1. Quadratures are simulated means rounded to twelve places, with minimum visibility above 0.61. The numerical tolerances test the calculation and rounding, without claiming a laboratory sensitivity.

This establishes passive matter readings of the declared local field comparison on these preparations. It excludes a further varying multiplier on these particular phases **if** the instantaneous electrical factor sets their intrinsic rate. It does not establish that factor as an independent proper frequency. A variation already encoded in the electrical calibration would divide out too. A proper clock gradient, the identification of the measured optical area with a proper boundary at fixed volume, and the response of a freely released mass remain to be connected on this family. The test contains no independent bent-bearing measurement.

## Replay

Use RER with its sibling Collider checkout. The receipt orders the quadratures by stock word, path, pulse polarity, event and real or imaginary part.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.operational_coarea.rotating_rim.return_area.hands
d=model/candidate_laws/reciprocal_seam/openwave/row_26/operational_coarea/rotating_rim/return_area/hands
python -B -m "$p.measure" --verify
python -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Hands.lean")
~~~
