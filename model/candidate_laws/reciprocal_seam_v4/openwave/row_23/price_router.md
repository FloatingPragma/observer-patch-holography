# How many exchanges does a pulse price cost?

**With 64 equally lit directions, two coherently addressed turns recover the original coincidence slope. Nine recover the full odd-event slope. Ten put the latter on a comparison clock.** Only the odd phase comes from the registered exchange. Coherent routing and storage are additional apparatus.

[Numbers](price_router.json) · [Calculation](price_router.py) · [Checks with the registered exchange](test_price_router.py) · [General steering bound](../row_27/signed_cone.md)

## 2a · Which answers are compared?

Use the [signed guide preparation](../row_26/mark_limit.md) with N sweeps per delay unit, two continuing records per sweep. At the central cut just after B, store the K equal-weight path pairs. Choose E or D independently and fairly in each pair, without asking about occupancy. The router sees identical port labels on the chosen paths and has no access to the choice bits or the unused partners. B consists of the disjoint bonds 12, 34, … on that path. Every path has at most one colour 2, otherwise colour 1. All internal fluxes are zero. Thus the sum P of the B odd projectors is a projector. One ordinary [forward B turn](../../SPEC.md#the-local-comparison) acts as
\[
 U=I-(1+i)P .
\]
It gives phase \(-i\) on odd, 1 otherwise. Acting just before the central B would give the same odd probabilities.

Write J for the sum of odd probability slopes on both paths at unit angular weight and b for the occupied slope. Here \(j=J/2\) is sixteen times the coincidence slope in [the two-write measurement](../row_26/mark_channels.md). With this convention, the odd bits on the chosen paths are independent with probability \(p=tj/(K+tb)\). Indeed the odd projector kills the blank so both hidden signs give the same probabilities. The router never mixes the odd sectors and tracing out the paths gives this exact classical mixture, without reading those bits. At zero the derivative of the probability of any odd is j. The [two-write coincidence detector](../row_26/mark_channels.md) gives \(j/16\). The [independent energy comparison](../row_26/mark_dark.md) gives \(2Nj\to E=M/2\) for the centred pulses.

**Access model.** One use sends one addressed path through its B matching and restores the routing. The path address can be in superposition including a blank bypass. On a sector with odd addresses S the device therefore multiplies precisely those address components by \(-i\). Other controls may mix addresses, add memory and record outcomes but have no separate path or drive access. Keep all trials. Repeated isolated B turns, coherent controlled routing, waiting storage and a matched reference are supplied. These are prepared follow-ups outside the uninterrupted AB schedule. One use counts an entire matching, potentially many local exchanges. This comparison does not reduce the number of paths prepared.

## Sharp counts for two readouts

Let \(K\ge2,\ \beta(x)=\arcsin\sqrt{2x(1-x)},\ B_*=\beta(1/K)\).

* For an event impossible on the blank, the least number of uses to get slope \(f j\), \(0<f\le1\), is \(\lceil\arcsin\sqrt f/B_*\rceil\).
* To focus the address exactly onto a unique odd path takes \(\lceil\arccos(1/\sqrt K)/B_*\rceil\) uses. The clock below uses one further turn. The minimum here is for focusing, with no claim of minimality for all clock designs.

**Lower bound.** At first order only one odd path matters. Its address is uniform. Purify that draw into a hidden label and compare the evolved apparatus with an all-even run with the same hidden register. The all-even run stays independent of the label. Each query on that run puts weight \(x\le1/K\) on the marked address on average. Its overlap with the result of using the odd operation instead is \(1-(1+i)x\), with absolute value \(\cos\beta(x)\). By the triangle inequality for angles \(\arccos|\langle u,v\rangle|\), after d uses the two runs differ by at most \(d B_*\). Fixed intermediate controls preserve that bound, including feedback by retaining the records. An event with zero blank probability and single-odd probability f needs angle at least \(\arcsin\sqrt f\) by projecting onto the blank support's orthogonal complement. Perfect focus needs angle at least \(\arccos(1/\sqrt K)\), since the blank matches the hidden label with probability at most \(1/K\).

**Construction.** Start with real amplitude \(\sqrt g\) per address and put the remaining probability \(1-Kg\) on the bypass. Denote this unit vector by s. After every turn multiply the subspace perpendicular to s by \(a/c\) where
\[
 a=1-(1+i)g,\qquad c=1-(1+i)(1-g).
\]
For one odd address \(\ell\) use the basis s and \(v=(|\ell\rangle-\sqrt g\,s)/\sqrt{1-g}\). Before correction the turn has diagonal a,c and both off-diagonals \(-(1+i)\sqrt{g(1-g)}\). After correction the diagonal entries agree. Dividing by \(a/|a|\) gives a rotation with first column \((\cos\beta(g),\,z\sin\beta(g))\), \(|z|=1\). Thus d rounds give this column with angle \(d\beta(g)\). For the event set \(d\beta(g)=\arcsin\sqrt f\) and ask for departure from s. For focus set \(d\beta(g)=\arccos\sqrt g\) and multiply the perpendicular space by \(\bar z\). Both settings exist with \(0<g\le1/K\) by monotonicity. They depend only on K and the task. No occupied-path label or pulse width enters.

| K | Match coincidence | Full odd slope | Focus plus clock |
|---:|---:|---:|---:|
| 64 | 2 | 9 | 10 |
| 960⁴ | 164,665 | 1,023,641 | 1,023,641 |
| 10240⁴ | 18,735,109 | 116,467,511 | 116,467,511 |

The large rows are interval-checked counts. The 64-address replay tests every possible number of odd answers. Without a raw gain requirement one use already gives fraction \(2(K-1)/K^2\) by taking \(g=1/K\). Dividing tiny frequencies costs precision.

## The last turn measures an independent phase

Prepare a balanced control. In one arm apply the **same final B turn** at the focused address, in the other send a blank through instead. With equal baseline phases measure the control's X and Y means on fresh trials. Their sum \(Z=X+iY\) for phase \(-\phi\) on odd has
\[
 Z=1+(e^{-i\phi}-1)r,\qquad
 (1-X)/(-Y)=\tan(\phi/2)
\]
when resolved. This determines the angle modulo 2π with calibrated visibility and differential phase. Here r is the probability that the routed path is odd. The ratio survives arbitrary imperfect focusing common to the two arms. A .1 radian error per perpendicular phase plate at K=64 reduces single-odd focus to .90849 but keeps the ratio at one. Two final turns instead give \(Z=1-2r\). Unknown differential arm phase or visibility needs its own calibration. For instance errors ≤ε in X and Y cost at most \(2\epsilon/(r-\epsilon)\) in the native ratio when \(r>\epsilon\).

With exact focus, \(r'(0)=j\) and \(0\le tj-r\le t^2(jb/K+j^2)\) from the mean and second factorial moment of the odd count. The native clock has **both** phase slope \(-j\) and visibility loss j. This is a fringe with dephasing. On 64 pairs the [contact data](../row_26/mark_dark.json) and a separate direct turn on the packet give

| N | Width | Phase slope | \(2Nj\) | Independent sign energy |
|---:|---:|---:|---:|---:|
| 960 | 1/80 | −.00693185 | 13.3092 | 13.8122 |
| 960 | 1/160 | −.01289950 | 24.7670 | 25.5628 |
| 10240 | 1/80 | −.00068925 | 14.1158 | 14.1986 |
| 10240 | 1/160 | −.00137013 | 28.0603 | 28.3759 |

At the finer N and \(t=1\), Y is −.00068736 and −.00136576. Absolute errors below .00033 per setting separate them. This tests two preparations with different spectral widths. The exchange phase stays fixed while how often it acts changes. There is no varied electric charge, physical momentum calibration, running electromagnetic coupling or charged threshold in this experiment.

## 2b · What a finite detection costs

For fixed positive t the chance of any odd is of order \(1/N\). Even an exact single-odd reader needs order N independent attempts for a fixed chance of a click against blank. More generally condition on m uniformly placed odd paths. The same angular argument bounds the total variation of any output from blank by \(d\sqrt{2m/K}\), using the sine of the per-query angle and the trace-distance triangle inequality. Averaging gives at most \(d\sqrt{2/K}\,Kp\) since \(\sqrt m\le m\). Thus across independent trials with classical outputs, constant distinguishing power needs order \(N\sqrt K\) total uses or more. The full dark reader attains this order under the stated access model. Coherent joint access across different trials and other laws of detection are separate cases. Nothing calibrates proper duration from the clock phase or identifies a physical area here.

Reproduce from RER with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.price_router`.
