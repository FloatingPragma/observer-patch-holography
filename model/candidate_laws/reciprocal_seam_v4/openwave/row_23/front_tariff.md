# One flight distinguishes an active price from an earlier phase

**The two marks meet on their fourth write. Before looking at any interference fringes, the holders can predict two fifth-write phases to be .55391668 and 1.47984261 radians.** The test also bounds a change in electric strength over the sampled writes if the changes all have one sign. Opposite changes can escape it exactly.

[Joint frequencies](front_tariff.json) · [Replay](front_tariff.py) · [Independent gradients and error bounds](test_front_tariff.py) · [Flight and detector](crossed_flight.md)

## 2a · Measure the approaching marks

Use the longest [crossed flight](crossed_flight.md) on the Level 4 path, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The wiring and order come from the release. These are simulated follow-ups. Keep the parked exterior, vacancy stock and electric writes. X is colour 1 in an equal positive superposition at sites 0 and 9. Y is a lower at 2 or 11. Calibrate on **these same two inputs** using fresh copies stopped at continuing writes 1 through 4. No readout occurs en route.

Index each start by 0 on the left or 1 on the right. At write t, the incoming sites of the two X fronts are \(t-1,10-t\), and of Y are \(t+1,12-t\). For a chosen pair of starts require each tag in the active cell containing its incoming site. At the encounter both tags must be in that one cell. Record three rates per setting over all attempts.

* M is the chance of the cell condition.
* P also requires the specified tag at the other site of its cell.
* O instead requires the odd sign of the cell's exchange including the electric write, on separate copies. Resolve only cell membership before this sign. Reading the exact sites would erase the comparison.

The condition is invariant under the last layer. Just before that layer only the incoming sites are reachable within these cells. The fronts are extremal and the X alternatives are still separate. With two distinct cells the two rotations factor, since each swap changes only its own link. Thus the local input is sharp even though the launch is coherent. In the receipt each row is \((M,P,O)\) in the following order.

| Starts XY | Tag measured | Link index at t |
|---|---|---|
| 00 | Y | \(t+1\) |
| 10 | Y | \(t+1\) |
| 11 | X | \(9-t\) |
| 10 | X | \(9-t\), omit at 4 |

## 1 · Read the price locally

Let Δ be the change of diagonal price on transfer, and g the exchange coefficient. The [active generator](../../SPEC.md#the-local-comparison) has equal input and output means. After subtracting the starting diagonal price this gives \(gM=2gO+\Delta P\). On the short rotation branch \(0<\sqrt{g^2+\Delta^2/4}<\pi/2\), invert the transfer probability:
\[
 x=(M-2O)/P,\quad c=\sqrt{1+x^2/4},\quad
 g=\arcsin(c\sqrt{P/M})/c,\qquad\Delta=gx.
\]
No overlap length or fringe phase is used here. The branch and sign apparatus are supplied. These are action prices per write. Adding any constant price per occupied label contributes only a common phase within each inventory, invisible to both instruments. In particular, this comparison cannot calibrate an absolute rest energy.

On writes 1 to 3 take the second Δ minus the first and the fourth minus the third. Divide each difference by \(-6\). On write 4 take the second minus both others and again divide by \(-6\). These are the electric coefficients on links 2 and 8, 3 and 7, 4 and 6, then 5. To check the signs, the electric changes in the first three panels are \(1\to4,\ 0\to3,\ 3\to4,\ 0\to1\). At the encounter \(0\to4\) replaces \(0\to3\). The differences of squared readings are therefore \(9-15,\ 1-7,\ 16-15-7\). Arbitrary additional one-site prices cancel, including at the swap where both moves occur. All seven prices equal \(1/108\). Each local g gives \(\pi/4\).

## Test unmeasured writes

Write \(c_e\) for each of these readings at \(t_e=4-|e-5|\). Predict \(A_*=\sum_{e=2}^8 (2t_e-1)c_e\). The [terminal comparison](crossed_flight.md#1--why-the-flight-isolates-the-interaction) uses only simultaneous sharp hits at sites 5 and 7, holders 3031 and 2985. Reserve the other phases of the X preparation and the entire second inventory with Y replaced by colour 2 for this step. The registered exchange coefficient g is common to both vacancy transfers and the occupied exchange at the encounter. It predicts \(\Phi_q=\pi/2-g-q A_*\) for \(q=1,-3\). Both phases agree.

Allow the electric price on each link to vary by write, common to the two charge trials. Keep the local square law, positive transfer sine factors, fixed label charges, matching of the phase reference and the common exchange on the occupied link. In the four-path contrast each link contributes twice per write while strictly inside the overlap, once on its last write, then zero. Thus the phase observation A gives the identity
\[
 A-A_* =2\sum_{e=2}^{8}\sum_{t<t_e}(\chi_{e,t}-\chi_{e,t_e}).
\]
Here t starts at 1. This uses the same phase lift as the original flight. Bound the total unwrapped phase independently or keep the identity modulo \(\pi/2\). If all differences have one weak sign, exact agreement on the short lift forces every one to vanish. With an absolute residual bound ε, each such difference is at most ε/2 in magnitude. This needs no uniformity across links. Dependence on physical momentum or onset at a charged mass would require independent scale and threshold comparisons.

## Controls that separate the explanations

* Add the same [unequal site prices](crossed_flight.md#controls-and-resolution) as in the flight test. The inferred prices and predictions survive.
* Raise link 5's electric price by half at write 4, or by one quarter at write 1 when the link waits. Both give exactly the same **phases** .54928705 and 1.49373150, with different hit probabilities. The local calibration reads \(1/72\) at the changed encounter and \(1/108\) in the early case. The residuals are \(-6/216\) and \(+1/216\), respectively.
* Raise that link's price by one quarter at write 1 and lower it by one quarter at write 2. Its field stays unchanged through write 2 on every branch because neither site can be occupied at the start of the second comparison. The two extra phases cancel before any later test. The first local comparisons commute with the added phase. Every recorded frequency agrees with the native run. An earlier coherent comparison between the X alternatives is outside this protocol.

With absolute error \(10^{-7}\) per unconditional rate the [interval check](test_front_tariff.py) gives errors below .0001 in each link coefficient and below .001 in \(A_*\) on all panels. The terminal fringe bound adds less than .00015. This separates the two controls from zero and would bound a common-sign discrepancy by .000575 per comparison if the central readings agreed exactly. Include launch, branch and calibration uncertainties separately. No such experimental precision is claimed.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$m.front_tariff"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_front_tariff"
~~~
