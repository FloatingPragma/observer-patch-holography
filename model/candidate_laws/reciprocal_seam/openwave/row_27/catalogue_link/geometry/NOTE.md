# Which part of the turn survives local calibration?

**Two senders and two listeners can cancel a separate filter at each station. A change remains. The local stock counts predict it exactly.** A second signal that misses the stock response reaches both listeners unchanged by the opening. This separates a material effect from an endpoint error on the same preparation. There is no residual propagation change in these comparisons.

[Design and choices](DESIGN.md) · [Calculation](read.py) · [Contact records](readings.json) · [Independent checks](test_paths.py) · [Finite identities](Paths.lean) · [Balanced opening](../opening/NOTE.md) · [Two material sites](../material/launch/NOTE.md)

A [pilot on the stationary field comparison](transfer/NOTE.md) measures two mode frequencies after removing endpoint phases. [Two running matter clocks](transfer/clock/NOTE.md) disagree between the same marks. Charge work accounts for the change.

The [same two local phase gains](transfer/gain/NOTE.md) persist after the six screening charges move on a native static source. The two stations can resolve a change at one contact in a calibration trial.

## Four paths

Use the Level 202 faces 77348–77458 of **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. These are commissioned predictions on the enrolled contacts. All paired counts use the [previous local hand calibrations](../opening/readings.json), with one free advance per interval supplied.

* At zero compare 1360241572 and 1360241575 on the ordinary opening or park them. Keep all outcomes. Use the balancing colours at 1360241573, 1360241241 and 1360241234.
* At one use either P on face 77461 with 1360241577 or G on 77347 with 1360241362. Keep both original sets of neutral launch stocks. Each signed trip restores the stocks and writes three units of circulation. G acts only as a launcher. There is no returning meter. Both added stationary gradients have disjoint support from the material contacts and vanish on the source seam.
* Use one four-stock star centred at 1360241546 or 1360241223. Expose its three contacts at two and three as in the marker experiment. From then on allow only free flight. A at 1360241596 and B at 1360241629 compare their outward contacts with the opposite ends. Each record below uses half the forward minus reverse pilot mean on fresh copies.

Use slot 1 at A and slot 0 at B. Call each signal $H_{rs}$ for receiver $r$ and sender $s$, removing the common first-arrival offset to start at count two. For each source preparation form the formal ratio
$$
 F=\frac{H_{AP}H_{BG}}{H_{BP}H_{AG}} .
$$
Multiplication convolves the records. All denominators have nonzero first coefficients. The comparison $F_{\rm strict}/F_{\rm parked}$ cancels a separate scalar convolution for each sender and listener, even if these filters differ between preparations. [Lean](Paths.lean) checks the product identity. An unknown common onset for the two paths sharing an endpoint cancels as well when the full onset is retained. This covers separable linear distortions of recorded histories. A change in the actual incident waveform at a nonlinear encounter would require recalibration.

**Four paths are minimal for this check.** After removing the known onsets, each history is invertible as a truncated power series. Call the strict to parked ratios on AP, AG, BP and BG respectively $x,y,z,w$. Endpoint filters alone can reproduce these ratios exactly if and only if $xw=yz$. Indeed set the A filter to one and the P and G filters to $x,y$. The B filter $z/x$ then reproduces the last path precisely when the equality holds. Any three paths fit by the same construction after relabelling. This [converse](Paths.lean) concerns independent scalar station filters with arbitrary nonzero initial taps, at the order recorded.

## A held prediction from one material reading

On separate calibration copies let $D$ be the score $+1$ for the lower at leaf $X$, $-1$ at $Y$ and zero otherwise. At three take the strict minus parked change in its signed mean for P and multiply by four. Call that local write $j$. Define $k$ the same way for G. The sign convention and all leaf identities are those of the [two sites](../material/launch/NOTE.md).

The first star exposure gives identical stock probabilities for either pilot sign. The second writes four times the change of each leaf occupancy. After one more advance the two selected receivers have unit responses $(1,-1,0)/171$ to the three leaves. There is no earlier change. The normalized differences at lag two therefore follow from the direct taps.

| Path | Direct tap | First change divided by direct tap |
|---|---:|---:|
| AP | $13/114$ | $2j/39$ |
| BP | $-1/19$ | $-j/9$ |
| AG | $-4/57$ | $-k/12$ |
| BG | $-4/57$ | $-k/12$ |

The ratio of strict to parked records on each path has constant one and vanishing linear coefficient. At lag two the coefficient of the four-path comparison is exactly **$19j/117$**. Even without reading the second launch at the star, $k$ cancels. Repeat the calculation with each receiver's three slots combined using the weights $1,e^{2\pi i/3},e^{4\pi i/3}$. The G direct triple equals $-12$ times the first tap from a unit X write at either receiver. The P ratios are $(7\mp19i\sqrt3)/849$ times $j$. The resulting lag-two coefficient is **$-38i\sqrt3\,j/849$**. These are coefficients of measured histories. The complex coefficient uses the local three-slot display.

| Centre, exposure 2 | Scalar coefficient, billionths | Imaginary part, billionths |
|---|---:|---:|
| 1360241546 | −0.923 to −0.0926 | +0.0442 to +0.441 |
| 1360241223 | +0.147 to +1.102 | −0.527 to −0.0704 |

The bounds carry the full [visibility intervals](../material/launch/readings.json). The same identities hold for the other exposure. The scalar and complex residuals after subtracting the local predictions vanish exactly in this model. Ignoring calibration error in the direct taps, if each raw mean has absolute error at most $\epsilon$, the scalar residual costs at most $2(114/13+19+2\cdot57/4)\epsilon+8(19/117)\epsilon<115\epsilon$ using the calibrated taps directly. A sensitivity of $10^{-13}$ per mean would suffice to separate the displayed scalar predictions from zero. No such sample bank was taken. The [checks](test_paths.py) plant an independent path perturbation, recover it despite endpoint filters, and show that a comparison rule which dephases each intermediate order erases the response while still moving the stocks.

## A pilot the star cannot scatter differently

At count one run $m$ signed P trips and $n$ signed G trips with the field parked between them. The equal-time launches have disjoint seams. Their mean field cost above the same baseline is $3(m^2+n^2)/2$. At count two the star's incident pilot triple is $(x,-x,0)$ with $x=(3m+4n)/57$. Thus **$(4,-3)$ is the smallest nonzero cancelling pair** in integer trips up to sign. Both listeners still see the pilot. A gets $(-2,2,0)/3$ and B gets $(0,-2,2)/3$. The matched $(4,3)$ control costs the same $75/2$ and supplies $x=8/19$. This uses the full triples, since the cancelling signal vanishes on B's slot 0.

The cancellation holds at every later free count for the signed means. To see why, let $T_i$ translate by the intermediate write $w_i$ on a star leaf, with the centre write zero. Let $U$ be the free step between exposures, with the electric factor acting first. For the two exchange matrices $a,b$, the map into a final stock order $l$ from the centre is
$$
 M_l=\sum_i b_{li}a_{i0}T_lT_i^{-1}UT_i=T_lU D_l(E),\qquad
 D_l(E)=\sum_i b_{li}a_{i0}
  \exp[-i(\|E+w_i\|^2-\|E\|^2)/108].
$$
This uses the same [c4 choice](../../../../SPEC.md) and [exchange factorization](../material/NOTE.md) as the marker. The magnetic factor commutes with electric writes. A pilot displacement $W$ changes the squared-norm difference by twice the incident electric displacement dotted with $w_i$. For $(4,-3)$ this vanishes for every path. Thus $D_l$ commutes with $W$. Write $V=UWU^{-1}$. Free quadratic evolution transports the displacement linearly and $T_lV$ equals $VT_l$ up to an exit phase. The [operator identity](Paths.lean) gives $M_l W=q_l V M_l$ with $|q_l|=1$.

Consequently the stock counts are unchanged by the cancelling pilot. Even the output field with any fixed final stock label has just its free pilot displacement on top of the corresponding background. Exit phases cancel for stock counts and for the field with the labels ignored. Any later linear free advance preserves that relation. Reversal removes the source background from the mean on each preparation. This statement does not cover coherent recombination of different stock orders, later material encounters or an intensity threshold.

The first changed return of the individual launches is a real direction-dependent material response. It supplies neither a change of proper clock rate nor a gravitational travel time and bend. The comparison would detect an additional path-specific change outside its cancelled directions. A universal shift absorbed into endpoint filters or a change of proper clock units requires a separate reading.

From RER run the replay with the adjacent Collider and mounted release, or omit the full flag to use the pinned records.

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry
p=$(printf %s "$m" | tr . /)
python3 -B -W error -m "$m.read" --verify --full
python3 -B -W error -m pytest -p no:cacheprovider -q "$p"
(cd Lean && lake env lean "../$p/Paths.lean")
~~~
