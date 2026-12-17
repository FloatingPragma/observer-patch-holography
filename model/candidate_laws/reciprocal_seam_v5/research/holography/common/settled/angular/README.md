# The angular diameter of the 790–796 contact

[Calculation](angles.py) · [Counts and bounds](result.json) · [Two placements](fits.json) · [Independent checks](test_angles.py) · [Local source](../source/README.md)

**2b · A positive bound from the shared reports.** If reciprocal first-delivery order has a stationary conformally flat optical chart with a common affine increment, observer 0 sees the homes of contact 790–796 separated by **more than 6° and less than 30°**. At 1113 the separation exceeds 2°, even though both opening reports arrive through the same port. This inference allows separate clock origins. It uses two additional receivers’ first counts derived from the enrolled paths. It requires no assignment of a Euclidean unit length to an edge.

**What is left free.** Two fits to those measurements give 18.49° and 29.99° at observer 0. Even in flat units their common angular patch on 1113’s past cone differs. On the separate 19-home construction with just the original seven receiver chains, preserving every distance from both 1113 and observer 0 still allows a nonempty patch or an empty one. The two tests use different comparison domains.

## The reports

Use the [v5 Level 202 manifest](../../../../../cloud/receipts/level202-r13952/manifest.json), job 20261216-v5-r13952-02, shot zero, SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. Add 1597150000 to four-digit and shorter names. Write $C=1118$ for observer 0, $A=1113$, $X=1106$, $B^-=1565594284$, $P=790$, $Q=796$. The [World records](../../../../../openwave/world/origins.json) in order $C,X,1119,A,B,B^-,B^+$ give

| Origin | C | X | 1119 | A | B | B⁻ | B⁺ |
|---|---:|---:|---:|---:|---:|---:|---:|
| P | 2 | 3 | 3 | 1 | 3728 | 3727 | 3729 |
| Q | 3 | 2 | 4 | 2 | 3729 | 3728 | 3730 |

Their [matched service](../source/homes.json) at rank 20 records −3 at P and +3 at Q. The rank locates the comparison. The above counts date the initial reports, independently of its outcome. The completed primary pass gives the registration. No assumption of completed residual repair enters.

The [first-receipt implication](../../../../../openwave/world/RULER.md) identifies initial delivery counts with shortest enrolled walk lengths. Reversing a shortest walk gives the reverse count. This derives the extra P and Q readings from registration without claiming that two extra complete journals were downloaded. At each of the 15 local homes, every gateway within distance one is known. Intersect the complete radius-two balls. A walk of at most four has a midpoint in both. Where these balls are disjoint, an enrolled crossing gives a five-step walk. This also checks the local thresholds to P and Q against outside shortcuts.

## Proof of the bearing bounds

Assume fixed positions in Euclidean optical coordinates, speed one, and equivalence between the specified first-delivery order and causal order. Give each home optical labels $b_i+n$ with arbitrary $b_i$. For a reciprocal count $k$, the two positive reports give $d\le k-|b_i-b_j|$ and the two absent earlier reports give $d>k-1+|b_i-b_j|$. Use the weaker $k-1<d\le k$. For equal home epochs the forward entries suffice.

Set C at zero and write $p=|P|$, $q=|Q|$, $w=|Q/q-P/p|$. Then $1<p\le2<q\le3$, $|X|\le1$, $|X-P|>2$, $|X-Q|\le2$. Squaring the last two comparisons yields
$$
 w\ge X\cdot(Q/q-P/p)>
 \frac{q-p}{2}\left(1+\frac{4-|X|^2}{pq}\right)\ge\frac34(q-p).
$$
In particular the two rays differ. Since $|Q-P|\le1$ and $q>2$, the angle at C is acute and the perpendicular distance from Q to the P ray gives $q\sin\theta_C\le1$. This proves the strict 30° upper bound.

For a quantitative lower bound use the distant receiver. Let $D=|B^-|=3726+s$, $0<s\le1$, $u=B^-/D$. The reports $|B^--A|\le3726$ and $|B^--Q|>3727$ imply
$$
 u\cdot A\ge s,\qquad u\cdot Q<s-1+\frac{9}{2D}.
$$
Hence $|2A-Q|>0.998$. If $w\le0.105$, then $q-p<0.14$, $p>1.86$ and $q<2.14$. As $|A|,|A-P|\le1$, use the parallelogram identity to obtain
$$
 |2A-Q|\le \sqrt{4-p^2}+\sqrt{(q-p)^2+pq w^2}
 <\sqrt{4-1.86^2}+\sqrt{0.14^2+4.28(0.105)^2}<0.998.
$$
Thus $\theta_C\ge w>0.105$ radians, more than 6°. The smallest round cap containing both point bearings has solid angle $2\pi(1-\cos(\theta_C/2))$. This constrains an angular extent, without identifying the footprint of a physical body.

At A repeat the first squared comparison with $|X-A|\le2$, $0<p'=|P-A|\le1<q'=|Q-A|\le2$. The new chord $w'$ satisfies $2w'>(q'-p')/2$. Hence $2w^2<|P-Q|^2<18(w')^2$ and $\theta_A>0.035$ radians. It is acute because $q'>|P-Q|$.

**Two direct controls.** At A both reports use registered port 0. At C the ports are 1 and 10. The [calibrated colour directions](../../../diamonds/bearings/README.md) give 0° and approximately 116.57° respectively. Reading the four [World displays](../../../../../openwave/world/frames.py) as Euclidean at C gives 30° or 30.499°. All these proposals fail the respective strict bounds. The displays still recover the reported counts. A supplier slot and a decoded spatial bearing answer different questions.

## Two checks of transverse area

The [integer fits](fits.json) are in millionths and use the order listed in the receipt. They retain the 15 field homes plus the three distant receivers, omitting the auxiliary origin 1510014976. Each realizes **153** directed windows for the nine receivers including P,Q, with margin greater than 0.00009 and all homes mutually spacelike. The measurements permit the two different diameters at C given above. The lower and upper bounds were derived without these examples.

Take a cut of the past light cone of A at local count $m$. At optical depth $R$ a direction $n$ is in the causal future of home $i$ exactly when
$$
 |A+Rn-i|\le b_A+m-R-b_i .
$$
With positive right side $L_i$ and $r_i=|i-A|$, the cap half-angle has cosine $(R^2+r_i^2-L_i^2)/(2Rr_i)$. Take the intersection for P and Q. For partial overlap of two caps of radii $a,b$ whose centres are separated by $\theta$, the spherical triangle with sides $a,b,\theta$ has opposite angles $\beta,\alpha,\gamma$. Subtract twice its spherical excess from the two sectors. The result is $2(\pi-\gamma-\alpha\cos a-\beta\cos b)$. [Tests](test_angles.py) independently integrate the spherical slices.

At count 2 and $R=6/5$ the fits give **0.415424 and 0.742448 steradians**. In flat units their transverse areas are 0.598211 and 1.069125. This is the area of the shared patch, not the entire boundary of a fixed-volume ball. A timing comparison at A distinguishing the arrival of Q before or after 1.6 in the fitted units would separate these two possibilities. The inferred dates are 1.652184 and 1.518908. The archive reports count 2 for both.

**Original seven-chain domain.** Keep all 19 positions and clock offsets of the [joint order fit](../../join/README.md) except rotate P through 88° about the line AC. Both placements pass all 126 original windows with their stated margin and every pair of homes remains spacelike. All optical distances from A and C, including those to both endpoints, are identical. At A’s count 3 and $R=1.3$, the two individual cap half-angles stay 76.29° and 39.00°. The common area changes from **0.721161 steradians to zero**. At count 2 and $R=3/4$, one cap is contained in the other or they are disjoint. A single extra timing bit at 1106, whether P arrived before 2.1, distinguishes the two constructions. Neither placement fits the extra reciprocal event Q→P. Its delay there is 1.55126 or 1.89156, while the enrolled one-step record requires at most one. Thus the reciprocal calibration genuinely adds information. No claim of simultaneous extension to every shared origin is needed.

**2a → 2b · Source identification.** All these inputs use home reports and enrollment. The [same-source reweighting](../source/README.md) preserves them. A statistic of those inputs has exactly zero derivative under that variation. The examples change a reconstruction at fixed readings. They do not measure source-dependent angular focusing. For a proper transverse area on a general conformal cut one needs the integral of $\Omega^2R^2$ over the recovered directions, with their solid angle measure. Connecting the later service to such a cut requires a matched emission or detector reading at that service. The opening geometry alone supplies neither that match nor the proper conversion.

## Replay from the RER root

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.angular
.venv/bin/python -B -m "$p.angles"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/angular
~~~
