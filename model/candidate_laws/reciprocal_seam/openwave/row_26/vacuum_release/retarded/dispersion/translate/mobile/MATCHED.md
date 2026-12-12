# Opposite responses with both local work readings matched

The [two-order comparison](joint.py) matches the mean work of opening all contacts and the initial recoil. Does the outgoing preparation simply store more electric work? In that comparison it does. Matching the stored field work as well still leaves opposite signs for the centre response.

[Local calibration and arrivals](matched.py) · [Numerical readings](matched.json) · [Tests](test_matched.py) · [Original design](DESIGN.md)

## What stays fixed

The source emits the same freely spreading disk, with either sign equally likely. The tag comparing light sees the same pulse on independent copies. At the receiver use the same neutral 16-stock inventory and the same opening with all contacts active and field advance parked. Prepare the same 33 coherent placements linking the initial inventory to its translate by one pitch. Each stock takes two successive steps before the next stock moves. The leading stock on a track goes first. Draw the order of the five tracks on each fresh copy, then choose equally between the path and its inversion about the midpoint. Draw one of the two face sides with equal probabilities and **keep that side throughout the preparation**. No record distinguishes the placements within one path before release.

Keep the charge of stock $i$ in thirds as $q_i$, and the visibility for the unit loop as $V$. With $F_i=V^{q_i^2}$, assign probability $w$ to each of the 17 even placements and $w/F_i^2$ to the intermediate placement for stock $i$, where $w^{-1}=17+\sum_i F_i^{-2}$. The amplitudes on the blank have the same phase in the transported basis. Thus every neighbouring coherence times the visibility is $w$. The isolated centre recoil is $w/32=0.000830532114$. The isolated opening work measured by the local exchange parities is

$$
 W_{\rm open}=\sum_{k=0}^{32}p_k D_k-32w .
$$

Here $D_k$ counts all unlike incident pairs with weight one half. Calibration uses the blank before applying any remote pulse.

## Weigh the electric writes independently

Start on the first placement with its minimum outward gradient $E_0$ and the c5 blank. For each forward move take the other five edges of the chosen incident face. Traverse all five exchanges, then undo the first four in reverse order. This restores the intermediate labels. On each traversed edge oriented along the path the net increase of outward electric flux is $-q_i$. Let $J_k$ be the **accumulated** current through placement $k$, including cancellations where paths overlap. All writes occur with field advance parked. The charge difference at each owner is the divergence of $J_k$.

On separate copies read the oriented electric seams. At each seam take the **difference of second moments** between the prepared ensemble and the initial reference. The common covariance cancels. The detector can include the placement label after preparation because distinct placements already differ in their matter records. Its mean excess field work is

$$
 W_{\rm field}=\frac{1}{108}\sum_{k=0}^{32}p_k
       \left(2 E_0\cdot J_k+\|J_k\|^2\right).
$$

The factor is $h/(2\kappa)$ for $h=1/3$ and $\kappa=18$. The magnetic mean vanishes on the isolated blank. The same mean extra cost relative to a common incoming pulse survives averaging the two source signs, since the cross terms with its displacement are odd. The work includes the changed longitudinal and circulating electric parts together. The two work readings have different clocks. Match them separately.

On period 1024 the opening shield has zero total charge on each sublattice. The two omitted constant modes have zero coefficient in its initial gradient. The tests solve an independent periodic owner Poisson equation on a smaller chart and replay the nine registered exchanges on each detour for selected full paths, including all three paths below. The two-order control costs **2.289347707** in extra field work against **2.248195666** for the uniform draw.

## A three-order control

This is an exploratory follow-up. Among mixtures of the 120 paired orders we sought one with the largest outward geometric moment at the same two mean works as the uniform draw. The moment uses the face positions and the local opening prices. Its formula is $-\sum_e\Delta D_e\, q_e^2\bar r_e$, where $\bar r_e$ is the mean radial offset of the two adjacent faces, and the price changes are averaged over the path and its inverted partner. The weights below solve normalization and the two work constraints alone on the selected orders.

| Order of tracks | Probability | Opening work | Extra field work | Moment |
| --- | ---: | ---: | ---: | ---: |
| −1, 2, 1, −2, 0 | 0.0103424582 | 16.978730 | 2.190742 | −1 |
| 1, −2, 0, 2, −1 | 0.6020229804 | 17.260006 | 2.213615 | −1.5 |
| 2, 1, 0, −1, −2 | 0.3876345615 | 16.724031 | 2.303434 | 3 |

The two ensemble means match to within $2\times10^{-14}$ numerically at **17.049334253** in opening work and **2.248195666** in extra field work. The moments are −3.25 and +0.249526756. As a numerical check on selection, the affine combination of the two work readings that equals the moment on the three selected orders bounds the moments on all 120 from above within $2\times10^{-12}$. The coefficients are in the receipt. No optimization over pulse arrivals enters the weights.

## What the receiver records

At each age use the two incident magnetic readings $B$ for each step, averaging $1-\cos(q_e B/18)$ over the sides before combining with $\Delta D_e$. Multiplication by $w/32$ gives the initial acceleration of the centre in face pitches per squared release exposure. Negative means inward. Below are the **sums** over ages in units of $10^{-9}$. Uniform age averaging divides each entry by the indicated count.

| Width | Radius | Ages | Uniform | Three orders |
| ---: | ---: | ---: | ---: | ---: |
| 9 | 96 | 385 | −8.43465 | +0.85455 |
| 9 | 120 | 385 | −5.45162 | +0.52388 |
| 9 | 128 | 513 | −4.79725 | +0.45703 |
| 9 | 160 | 513 | −3.09813 | +0.28513 |
| 15 | 96 | 385 | −8.36687 | +0.84636 |
| 15 | 120 | 385 | −5.40792 | +0.51930 |
| 15 | 128 | 513 | −4.75971 | +0.45290 |
| 15 | 160 | 513 | −3.06730 | +0.28028 |
| 12 | 112 | 449 | −6.20252 | +0.60636 |

The last comparison reuses the [direct update](held.py) at 112 after that trial was known. It is **post hoc** here. Every setting has both signs at individual ages for each mixture. The receiver mixtures differ in their intermediate placement distributions, correlations and stored currents. The coherent preparations and the choice of track order are supplied. This comparison rules out prediction of a common sign from these mean work readings and recoil alone for this instrument. The finite responses to passing radiation do not establish the free fall of a bound body or a universal mass coupling.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate.mobile
python3 -B -W error -m "$p.matched" --verify
python3 -B -m pytest -q -p no:cacheprovider -W error "${p//.//}/test_matched.py"
~~~
