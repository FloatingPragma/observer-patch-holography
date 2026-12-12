# Two partial releases predict the cost of the full release

**Two groups of three exchanges independently price the six contributions to the stationary source.** The predicted work is $1/6$. The complete transfer gives $1/6$ and no radiation. The partial launches radiate, which makes them useful on separate calibration copies.

[Computed records](readings.json) · [Replay](read.py) · [Independent checks](test_pilot.py) · [Scalar implications](Pilot.lean) · [Complete transfer](../NOTE.md)

## Read one free interval

Use the [two screened lowers](../NOTE.md) at 916 and 924 on the restored native contacts. These are simulated follow-ups to footprint 79044661257994 in blocks 1485 and 1486, release 20261203-electric-seams-v1, run level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Add 1553752000 to the short addresses. Order the exchanges by donor as in the parent word. A positive electric increment here points from the **receiver** towards the donor.

On fresh copies perform either row's three exchanges with propagation parked. Advance one free interval with matched c3 and c6 counts. Subtract the readings on a copy with no exchange and the same interval. Use separate trials for the magnetic comparison. A changing common background cancels in these linear tests. The electric and magnetic estimates use different output records of the same c2 propagation. Both still assume the registered normalization of an electric write and of the one-count step.

| Donors activated | 919 | 948 | 1048 | 913 | 918 | 927 |
|---|---:|---:|---:|---:|---:|---:|
| 919, 1048, 913 | 8/9 | 1/9 | 5/6 | 5/6 | 2/9 | 1/9 |
| 948, 918, 927 | 1/9 | 8/9 | 1/6 | 1/6 | 7/9 | 8/9 |

The columns show the predicted electric differences at the six switched contacts. With all six exchanges each difference stays at one. That full reading alone misses a common rescaling of all six electric gains.

## What the pilots determine

Write $P$ for the six unit writes, $C$ for face incidence and $B=C^TP$ restricted to its six nonzero rows. These faces have indices 26, 27, 54, 57, 58 and **79**, with area weights 2, 1, 2, 2, 1 and 2. Face 79 lies outside the old 61-face aperture. The matrix $B$ has rank five and kills the constant vector. Every row touches one contact in each pilot. The two groups are the alternating contacts around the cycle. Two shots on separate copies are minimal among covers that activate each contact and forbid simultaneous writes on a common face.

Allow positive diagonal electric coefficients $G_j$ on the calibrated contacts, initially one. Keep the bracket and comparison interval fixed. For a pilot mask $v$ the one-count flux differences and electric differences in this orientation are
$$
 f=-B Gv/3,\qquad r=v+B^TA^{-1}f/3 .
$$
Here $A$ contains the area weights. Flux means the magnetic reading times its area weight. For an **activated** $j$ with adjacent faces $l,h$ both estimates give the same answer
$$
 G_j=-3B_{lj} f_l=-3B_{hj} f_h
     =\frac{9(1-r_j)}{A_l^{-1}+A_h^{-1}} .
$$
All six read one. The calibrated sum divided by 36 predicts the complete transfer. The [order comparison](../beat/NOTE.md) on that transfer supplies a different phase readout. The test recovers its price directly from the zero and 18-count banks.

## A derivative with a stated domain

Use the quiet static reference here. At fixed charges the steady electric mean minimizes $E^T G E/36$. At identity the minimizing mean is a gradient $D^T p$. When a change in $G$ moves the minimum, the field displacement has zero divergence and its pairing with that gradient vanishes. This also gives the additive clock derivative since the static multiplier is one. The two unperturbed gradients differ by the six writes, which are disjoint from the original field. Thus for diagonal electric gains
$$
 \frac{d\,\Delta H}{ds}(0)=\frac1{36}\sum_{j=1}^6 G'_j(0).
$$
The same first variation holds with the original fields held fixed. An independent test recomputes the two constrained minima on the connected 284-contact graph on both sides of each perturbation. It also changes the other diagonal gains. The first-order formula uses only the unperturbed compact gradients. The finite graph away from that point is a check of the derivative.

Absolute errors $e$ on each electric difference give a work error at most $3e/2$. On the flux differences alone the bound is $e/2$. A centred derivative at $\pm h$ from flux comparisons costs at most $e/(2h)+Mh^2/6$ if the third derivative of the calibrated sum divided by 36 is bounded by $M$. A physical pressure would require an independently measured logarithmic dilation $s$ and the corresponding gain law. Numerically varying coefficients tests sensitivity. No physical dilation or support stress was measured.

## A local price that both pilots miss

An alternative symmetric coefficient on the contacts touching 919 gives a sharp control. Let $u=D^Te_{919}$ be the oriented star. A change $G\mapsto G+\lambda uu^T$ makes no difference to the free electric or magnetic steps, even on the pilots, since $C^Tu=0$. Its energy term is $\lambda q_{919}^2/36$. The donor changes from charge 1 to 0. The work therefore shifts by $-\lambda/36$.

At $\lambda=1/2$ the work becomes $11/72$. The phase at 18 counts changes by $+1/12$ radian under the same phase convention. Each preload of the two lower charges leaves the donor unchanged. Comparing only ratios **between** those preloads would miss the shift. The phase relative to zero counts can detect it with a calibrated time reference and no unknown rate in the apparatus. This is a changed-coefficient control. More generally an additional electric coefficient $D^T K D$ on complete stars is invisible in the field steps by $DC=0$. It shifts the price by $(q_{\rm high}^T K q_{\rm high}-q_{\rm low}^T K q_{\rm low})/36$. On the calibrated branch with no other terms the residual between the absolute phase price and the pilot price measures this difference. It does not determine $K$ separately.

## Two nested cuts with the same sharp answer

Use the 14 owners at the two centres and six donor–receiver pairs. Add their neighbours on the deposited chart for a second group. Both can retain the same single bit, the charge at 917. It reports 0 or 1 without ambiguity. Both include the entire extra field. Treat the launch choice as hidden and vary the probability $p$ of the full launch. The complete binary entropy derivative is $\log((1-p)/p)$ at both cuts. At $p=1/2$ both slopes vanish, while the energy derivative is $1/6$.

If the bit gave the complete bulk response of two enclosing concentric proper diamonds in the [common kernel test](../../../joint/NOTE.md#entropy-balance-and-a-separate-failure-of-stress-normalization), then $a n^2-b=a m^2-b=0$ with positive $a$ and $0<n<m$. That is impossible for any common signed second moment $b$. This excludes this particular bit under those hypotheses. Neither group size has been interpreted as a proper radius. Additional records and edge terms require their own test.

Run in RER with the parent dependencies. Omit the Collider option for stored inputs.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.transfer.support.static.pilot
d=$(printf %s "$m" | tr . /)
export PYTHONPATH="$PWD:$PWD/../large-defect-collider"
python3 -B -W error -m "$m.read" --collider ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Pilot.lean")
~~~
