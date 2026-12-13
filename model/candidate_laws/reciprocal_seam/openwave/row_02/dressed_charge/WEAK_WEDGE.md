# Can one moving charge predict two arrivals on the scale?

**All eighteen two-charge probabilities agree with predictions from one-charge records on the odd background.** After four cycles the chance of A and Z both receiving a charge is .000169. It rises to .035556 on the even background. The same charged angular output passes the spin comparison at A. The sign belongs to a measured reference and to the specified chamber exchanges.

[Observer counters](weak_wedge.py) · [Independent matrices](test_weak_wedge.py) · [Pulse and readout identities in Lean](WeakWedge.lean) · [Source and price](WEAK_REFERENCE.md) · [Earlier junction test](SIGNED_FORK.md)

## Moving the measured output

Use the [four-chamber reference](WEAK_REFERENCE.md) with its named owners, donors and external supports on replicas of booking 79044661257994, `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. For one insertion use B. For two use B and H with the 72° setting. Both tags have the same angular column $\chi$, charge increment $-e$ and measured exchange increment of 2.036890 to 2.036900 neutral units per single insertion. Release accepted inputs without any further angular or background selections. Keep every final placement.

One cycle consists of a squared electric phase followed by whole-chamber contacts from A to B, H, Z in that order. Each uses half a neutral exposure. For a chamber transposition $S$ read its parity coherently, apply $e^{-i/2}$ only on odd and undo the parity measurement. This gives
$$
 I+(e^{-i/2}-1)(I-S)/2.
$$
Implement $S$ by twelve ordinary signed stock exchanges as in the source experiment. The arms use the same chart. Park other prices during routing. Internal prices may run together for equal exposures between complete operations since each placement has the same total at fixed insertion count. No phase depends on a chosen exchange statistic. The coherent parity control acts on whole chambers. A free exposure of a single seam has a different generator.

## Calibrating one charge

Each observer reports occupation by its signed outward sum, $-6$ thirds for the charged tag and $-3$ for a blank. Denote the B,H,Z occupations by $b,h,z$. The [measured flux rule](WEAK_REFERENCE.md#who-supplies-the-charge) gives leaf-to-A fluxes in units of three thirds
$$
 (2-b,1-h,-1-z)\quad\text{or}\quad(2-b,2-h,-1-z)
$$
for one or two sources respectively. At one source the unused H donor still holds one negative. Give the H–A link three electric exposures per cycle in that calibration only, with each exposure of length $1/2$. Every other link gets one. Including that donor and the fixed supports of nine thirds apiece, the two phase prices become
$$
 \frac{(2-b)^2+3(1-h)^2+(-1-z)^2+1+18}{4}
 =\frac{(2-b)^2+(2-h)^2+(-1-z)^2+18}{4}
 =\frac{27}4+\frac34(z-b-h).
$$
This is an identity of the binary flags. No two-charge arrival is used in the matching. Without matching, the one-charge H coefficient would be $-1/4$. The joint release uses its full ordinary electric price.

Use four banks. Start at B, transpose the B and H words, or superpose those two histories with relative phase 1 or $i$. Use the three-step path via A to transpose B and H. On the superpositions keep the uniform output of the path control, recording the other half as failures. The two placements are disjoint. The signs in this preparation need no calibration since a fixed relative phase cancels from the prediction.

## Why the charge records follow the exterior power

Every occupied position holds the same $\chi$. On the odd background the unoccupied positions are completely alternating in their remaining labels. This follows by interchanging any two untouched chambers before the local insertions. It also holds with the unresolved remaining singlet in the one-source experiment. The coherent sum over remaining labels is carried along unchanged.

For each occupied subset $P$ list its positions in increasing order and then the complement in increasing order, taking site order A,B,H,Z. Multiply the alternating column on the complement by the sign of this list. Under an ordinary site transposition $\sigma$ one gets **minus** the sign to reorder the occupied list. Indeed the reordering signs of the two lists and the change of list convention multiply to the parity of $\sigma$. Thus $S=-\bigwedge^n\sigma$ on the $n$-charge columns. A charged pair in place gives $+1$ under its exchange. Two blank positions give $-1$.

Write $P_\sigma=(I-\sigma)/2$ on the four sites. It has rank one. On exterior products at most one factor can occupy its range. Hence the chamber contact of duration $\tau$ is
$$
 e^{-i\tau}\bigwedge\nolimits^n e^{i\tau P_\sigma}.
$$
[Lean](WeakWedge.lean) checks the two-column identity by expanding the changed minor, since both columns change along the same edge difference. It checks the binary field identity and the diagonal multiplication rule as well. Products preserve the correspondence. This gives one site evolution for **arbitrary** pulse lengths and orders with matched field differences. The explicit test checks every complex matrix element on the six pairs, including the common phase. The simulation instead transports all surviving blank words by unsigned permutations and charge phases.

Let the B and H input columns give amplitudes $u_i,v_i$ at output $i$. Call the four measured rates $B_i,H_i,R_i,I_i$ in bank order. Set $X_i=R_i-(B_i+H_i)/2$, $Y_i=I_i-(B_i+H_i)/2$. The prediction for both $i$ and $j$ is
$$
 |u_i v_j-u_j v_i|^2
 = B_i H_j+B_j H_i-2(X_i X_j+Y_i Y_j).
$$
The [last identity](WeakWedge.lean) allows arbitrary complex amplitudes. Use fresh two-charge copies for the comparison.

| Cycles | AB | AH | AZ | BH | BZ | HZ |
|---|---:|---:|---:|---:|---:|---:|
| 4 predicted | .313210 | .420906 | .000169 | .074065 | .081816 | .109834 |
| 4 measured | .313173 | .420908 | .000169 | .074069 | .081855 | .109825 |
| 8 predicted | .025044 | .134017 | .001407 | .820049 | .014881 | .004603 |
| 8 measured | .025035 | .134016 | .001404 | .820048 | .014897 | .004599 |
| 16 predicted | .137711 | .203060 | .000629 | .564338 | .038471 | .055791 |
| 16 measured | .137685 | .203072 | .000629 | .564348 | .038480 | .055787 |

## Can the same instruments reject the explanation?

At four cycles the odd forecast for AZ is .000129 to .000209. The controls separate three effects.

* On the **even** reference its own one-charge banks predict .000108 to .000188 under the exterior rule. The two charges give .035556 with radius .000477. The charged outputs and their internal prices agree with the odd test.
* Copying the positions after each contact keeps the phase programme and removes interference between placements. The changed release gives .003364 with radius .000155. The independent replay traces the copies after each pulse.
* Giving the H link ordinary duty in the one-charge calibration predicts .002849 to .002929 on the odd background. The matched two-charge reading excludes that prediction.

On independent two-charge banks stop at four cycles and take every arrival at A, without resolving the other charge. Apply the [two ordered charge probes](WEAK_RETURN.md#which-line-and-which-spin-comparison) on the returned angular four. The parallel readings are 3,974 bright and zero dark. The perpendicular readings are zero bright and 3,886 dark. The oblique reading gives 817 of 4,083 bright against the prediction $1/5$. The fast reading gives 2,105 of 2,105 bright. This confirms transfer of the projected spin response on the selected preparation. It does not show a minus sign under a physical full turn.

Run `python -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_wedge`. Seed 79044661258060 uses $2^{59}$ simulated attempts per bank with all preparation and detector failures. Given $N$ accepted trials use $\epsilon(N)=\sqrt{\log(8192/.01)/(2N)}+10^{-10}$. For the four one-charge radii $e,f,g,l$ the prediction radius is $2(e+f)+4(g+l+e+f)$ by the product difference bound on $[-1,1]$. It is below .000040. The odd joint radius is below .000155. The union bound gives simultaneous 99% count coverage for the fewer than 4,096 tested binary rates. Phase and switching systematics are outside that bound.

The construction joins charge, a measured stationary increment, projected spin response and antisymmetric position statistics for one measured background. The sign switches with the background. The controller supplies the contacts and the pulse ordering. An intrinsic exchange law, a common free mass shell and a family assignment remain open.
