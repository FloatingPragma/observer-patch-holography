# Can observers read a phase between two placements of the whole shield?

**Yes.** At 32 pitches, after $2^{20}$ field comparisons, the predicted fraction of even reports minus odd reports is **−0.415** for one source and **+0.292** for its inversion. The source has the same isolated electric energy in the two trials. The receiver uses the same 15 pairs of positions and reads all outcomes. This is a phase measurement across the entire 16-stock inventory.

The initial speed and acceleration of the inventory cannot see this phase. The first possible dependence of its centre position on the phase is at **order 40 or higher** in the simultaneous release exposure. The finite argument below separates coherent translation from the ability to move freely. Neither the parity nor that bound supplies a value of G.

[Design](DESIGN.md) · [Paths](paths.py) · [Current record](paths.json) · [Parity](parity.py) · [Pairings](readings.json) · [Source](static.py) · [Results](static.json) · [Controls](test_whole_translation.py) · [Lean inequalities](Translation.lean)

## What the neighbours can compare

Use the [16-site shield](../../clock_pair/shield/PROOF.md) on the regular chart. Park all other stocks as upper singles. At receiver B put the two inner lowers on sites $a,d$ of the central four, two blue colours on $b,c$ and the prescribed spectator colours on the outer sites. Call this word $L$ and its translate by $(0,3)$ in tripled coordinates $R$. The corresponding separation along the chart axis is one face pitch. Prepare the equal coherent superposition with relative factor $e^{i\phi}$ on $R$. No record identifies the branch before the readout. Use the joint longitudinal minimum on each arm, c5 transverse blank, the c4 action unit 18 with zero extra sector phase and local c3 comparison counts. This preparation is supplied. The numbers are simulated means on a commissioned chart.

Write $k=\lfloor x/3\rfloor$ and $h=(x+2y)/3$ for the track and twice the axial projection of an owner at $(x,y)$. Each owner has one neighbour at each of $h-1,h+1$ on its track, and a third at the same height on an adjacent track. Pair a site whose two possible charges are $(u,v)$ with a site on that track with charges $(v,u)$. Match in height order. The 30 differing sites give three disjoint pairs per track. All alternatives within a pair have distinct charges.

1. Park the field advance. Bring the first member of each pair next to the second by full exchanges along their track. Make a half exchange on the last link, then reverse the preceding full exchanges. Complete one pair before starting another. There are 36 full and 15 half exchanges. Intermediate labels are restored and no record of a path can remain in the apparatus.
2. Read local charges. Count the pairs in translated order, $m$. Return $+1$ for even and $-1$ for odd. Every report enters the mean. There is no postselection.
3. With the common phase removed a half exchange is $(I+iS)/\sqrt2$. For any report the two amplitudes apart from normalization and the field records are $i^m$ and $e^{i\phi}i^{15-m}$. The electric writes commute with distant exchanges on the parked hand. On a track, the net current is fixed by the initial and final charges, since the track has no loop. The difference of the two currents at any one report is therefore the same complete translation current $J$. This also proves that overlapping intermediate paths do not encode the choice of pair order.

Let $F$ be the overlap of the field records after that difference in writes. The relative factor is $-i(-1)^m e^{i\phi}$. For a particular string of outcomes and for the mean,
$$
 p(\text{string})=2^{-15}[1+(-1)^m F\sin\phi],\qquad
 \mathbb E(-1)^m=F\sin\phi .
$$
The [replay](parity.py) checks all 32,768 strings. The [tests](test_whole_translation.py) compare the two electric histories of every local report with reversed pair ordering and independently construct the 15 half-exchange columns. Averaging preparations with phases $\pm\pi/2$, or losing even one output bit, erases this contrast.

A sharp field on the translated arm made by transporting the first arm with its exact writes gives $F=1$. An orthogonal sharp mismatch gives zero. For fresh minima the longitudinal part of $J$ accounts for the change of charge. There is no constant part since each charge takes one step of each of the two forward types and their sum is zero. For the remaining transverse part set $b=C^TJ$, the signed face circulations. The [blank covariance](../../release/mesh.py) gives $F=\exp(-b^T G b/2)$ with the zero mode removed and Fourier multiplier
$$
 \widehat G(\lambda)=[36\lambda^{3/2}\sqrt{1-\lambda/36}]^{-1}.
$$
$F$ is 0.80365992556 on period 96 and 0.80365992394 at 384 and 768. A separate Fourier sum checks the face contraction. Matched sharp records, fresh minima and an incoherent mixture are different preparations.

## Let a neutral source write the phase

At A use the same shield with the two central lowers at $ad$, $bc$, $bd$ or $ac$. Hold the matter fixed at both stations and count $T=1,048,576$ free field comparisons before B reads the parity. The source exists in the initial joint preparation. This is no signal from a sudden change at A. With A absent the arms have equal price. With A present let $P(d)$ be the cross term per count at separation $d$,
$$
 P(d)=q_A^T L_{\rm owner}^{+}(d)q_B/54,\qquad
 \phi=T[P(d)-P(d+1)] .
$$
Charges are in thirds and $L_{\rm owner}^{+}(d)$ is the indicated block of the owner Laplacian inverse. The sign follows from $e^{-iTP}$. The common transverse evolution preserves the blank. The actual arms have separations $d,d+1$. No timing or force measurement enters the price. A direct sparse solve on the owner graph checks the Fourier construction on a small torus.

**Calibration correction.** The design initially counted four equal prices. The [shield proof](../../clock_pair/shield/PROOF.md) covers three charge orders, with one repeated colour assignment. The extra $bc$ order has isolated price 0.18231149 against 0.16710293 for $ad$ and is retained only as an unequal-price control. Inversion pairs $bd$ and $ac$ exactly, including on each periodic regulator. The small finite-period difference from $ad$ is retained.

| Near separation | $ad$ | $bc$ | $bd$ | $ac$ |
|---:|---:|---:|---:|---:|
| 32 | −0.09057 | −0.04578 | −0.41474 | +0.29234 |
| 40 | −0.03024 | −0.01521 | −0.17413 | +0.12949 |
| 48 | −0.01229 | −0.00617 | −0.08348 | +0.06510 |
| 56 | −0.00573 | −0.00287 | −0.04471 | +0.03612 |
| 63 | −0.00320 | −0.00160 | −0.02775 | +0.02295 |

These are even minus odd probabilities on period 1536. Changing the period from 768 changes them by less than $10^{-6}$ in absolute value. All phases are inside the first monotone interval of the sine. A device averaging 65,536 independent reports would have standard error at most $1/256$ on a mean. No finite sample or certified infinite-plane remainder is claimed.

With $ad$ at both ends, multiplying the measured phase per count by $(d+1/2)^5$ gives −3.905 through −3.917. This is consistent with the finite difference of a static quadrupole interaction. In the leading logarithmic owner potential $-\sqrt3\log r/(2\pi)$, each neutral inversion-symmetric word has complex second moment $16e^{i\pi/3}$ in face units. Along angle $\pi/3$ the fourth-order cross term has coefficient $(\sqrt3/(2\pi)) (6/4)(-128)/54$ at $d^{-4}$. Multiplying by four predicts about −3.92 for this check. The comparison uses a static electric interaction. In particular, equal source energy does not fix its sign.

## Why a free opening cannot read the phase at low order

On a separate copy, omit all the pair operations. Open every exchange simultaneously on the unit-gap material hand with the field advance parked. Use $H=\sum_e (I-S_e)/2$ before any projection to a selected spectrum. This argument uses an unwrapped chart, or a neighbourhood too large for a path of the specified order to wrap.

**All position reports.** Sum $h$ over the 16 non-upper stocks. Its value differs by 32 between the two arms. A local swap can change the sum by at most one. A cross term in a diagonal position report must connect the arms through a common landing, so the two sides together need at least 32 factors of $H$. The same bound applies to moments of the generator. Kicking by the equal-weight centre changes the relative phase but leaves the mean opening work unchanged. This preparation has zero initial mobility on that hand.

Order 32 is attainable for an exact landing on the first placement. Every contributing swap then advances a stock along its own track against an upper. The tracks preserve order. Each stock must advance twice. The central four stocks admit 14 orders and each outer triple admits 30. The [path census](paths.py) replays the electric writes. All shortest paths have identical total current. Interleaving the five lists gives
$$
 N=32!\,(14/8!)\,(30/6!)^4=275381202785343887232000000.
$$
The excess probability over the incoherent mixture begins with
$$
 \frac{N}{32!\,2^{32}}F\cos\phi\,t^{32}
 =\frac{F\cos\phi}{4103905160441364480}\,t^{32}.
$$
This coefficient is for the short-exposure expansion. It gives no bound at unit exposure.

**Centre position.** An additive position is a sum of single-site readings. Each term in the nested commutator with $H$ must have connected edge support, since exchanges with disjoint endpoints commute on the parked field. Its matrix element between the placements needs this support to touch all changed sites. For a path oriented from the first word to the second, charge each exchange the loss $1-\Delta\sum h$. The losses are nonnegative, with total $n-32$ at order $n$. Every bridge between tracks costs one.

The initial heights on tracks $-2,-1,0,1,2$ are respectively $(-2,1,2),(1,2,5),(0,1,2,3),(-2,1,2),(1,2,5)$. On either half of the chart let $a$ count bridges to track zero and $b$ bridges between that half's two occupied tracks. Both counts are positive.

* If $a=1$, the single bridge carries zero net occupancy since the half has the same count at both ends. Its internal support must be connected. At each of the cuts from 0 to 1 and from 4 to 5 the half has zero net occupancy traffic, as is seen by adding two to the listed heights. Yet the support spans both cuts. Each costs at least one extra loss, including a crossing that merely swaps two occupied labels. Thus $a+b+2\ge4$.
* If $a\ge2$ and $b=1$, the outer part alone is connected and has zero traffic at one of these cuts. It costs at least $a+b+1\ge4$.
* Otherwise the bridges alone cost at least four.

The two halves spend disjoint losses, so $n\ge32+4+4=40$. The [Lean file](Translation.lean) checks the path accounting, conditional inequalities and leading coefficient. The locality argument and the traffic hypotheses above are the inputs. We do not assert a nonzero term at 40. This bound concerns dependence on the relative phase between whole placements. Internal charge evolution, field advance during opening, a prepared mobile band and a subsequent commissioned interferometer are distinct cases.

The [one-hop marker](../NOTE.md) moves because the alternatives share a single exchange. The [mobile neutral band](../recoil/NOTE.md) instead has intermediate configurations linking its translates. To use this phase route for OW-26 we still need a source-generated coupling to the translation of such a mobile body, with recoil and timing calibrated on the same construction and an unfitted strength.

### Replay from RER

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate
p=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/dispersion/translate
for part in paths parity static
do
  python3 -B -W error -m "$m.$part" --verify
done
python3 -B -W error -m pytest -q -p no:cacheprovider "$p"
file="$PWD/$p/Translation.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$file")
~~~
