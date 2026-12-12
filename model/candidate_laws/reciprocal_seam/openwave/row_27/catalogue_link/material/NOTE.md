# A four-owner material clock predicts what two receivers will read

**The same stocks can change an independently sent pilot without a return controller.** The site where a marked lower stock starts measures its return probability with the pilot off. Two contrasts in those readings, together with a separate pilot calibration, predict a positive lag of the first changed component at both receivers and opposite turns of their three-contact displays. A second material exposure preserves every centre reading through this test and reverses both optical changes. One extra reading starting at a leaf distinguishes the two exposures.

[Calculation](read.py) · [Observer records and bounds](readings.json) · [Independent native exchange check](test_material.py) · [Finite algebra](Star.lean) · [Emitters and work](../../../row_26/catalogue_source/broadcast/NOTE.md) · [Passive transfer and clock calibration](../broadcast/NOTE.md)

The [balanced ordinary opening](launch/NOTE.md) gives two markers at the same contact count. The opening reduces one marker’s outward spread and increases the other’s.

## One aperture, no replacement

The patch and opening records are from **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. All exposures and subsequent readings here are simulated follow-ups. The two patch selections and exposure choices are exploratory.

| Source pair | Pilot face | Centre | Receiver A | Receiver B |
|---|---:|---:|---:|---:|
| 38077–38078 | 38069 | 1360103496 | 1360103494 | 1360104229 |
| 77348–77458 | 77461 | 1360241221 | 1360241596 | 1360241629 |

At paired local count zero launch the [assisted source](../../../row_26/catalogue_source/broadcast/NOTE.md) and, independently, the forward, reversed or parked three-unit pilot. Use the same clock calibration as the [two-endpoint comparison](../broadcast/NOTE.md), with fresh two-gap click records on the sender, pilot, centre and receivers. One c2 advance is paired to each c6 count. The replay checks the release labels and three later counts separately. This pairing is supplied.

The centre carries a lower stock of charge $-3$. Each of its three neighbours carries the same colour of charge $+1$. Set the three mean outward electric readings to $-1$ on calibration copies. This neutral star satisfies Gauss balance and its electric profile is a gradient with zero curl. As in the source calculation use fixed charge references on the other stocks, c5 transverse noise and zero additional incident mean at the star on the pulse-disabled calibration. A changed incoming background needs a new calibration.

Starting at count one, the same three contacts evolve with fixed exposure $t=2$ after each field comparison. Use the [dressed exchange](../../../row_26/vacuum_release/retarded/ASYMPTOTIC.md) generator $\sum_i(I-S_i)/2$ on these three contacts. Equivalently take the product limit of short equal exposures at the three gates with the free field parked during the exposure. The next free step is always taken. There is no sign switching, replenishment, feedback or intervening readout in the pilot run. Only the four owners are released this way. The choice of aperture, simultaneous generator, starting count and exposure are apparatus assumptions. The registered law supplies the exchanges and the intervening field advance. This does not establish an unscheduled motion of all material.

At one, the three outward electric increments at the centre from a positive source or pilot are $(s,-s,0)$ or $(l,-l,0)$. Call the corresponding neighbours $X,Y,Z$. The source shifts by either sign with probability $p/2$ each and stays silent with probability $1-p$. Its measured excess work fixes $\Delta p=\Delta W/W$. The earlier comparison includes pulses already present in the reference preparation.

| Pair beginning | $s$ | $l$ | $W$ | $\Delta p$ |
|---:|---:|---:|---:|---:|
| 38077 | 2/13 | 1/13 | 5/2 | 0.001149945 |
| 77348 | 10/57 | 1/19 | 3 | 0.001687226 |

## Predict with local stock readings alone

On calibration copies record the lower's location after the first exposure in four ways. Make no copy, copy only whether it is at $X$, copy only whether it is at $Y$, or copy both bits. Keep all trials and let the second exposure proceed. For any resulting list $R=(R_\emptyset,R_X,R_Y,R_{XY})$ use

$$
 R^{(1)}=R_X+R_Y-2R_{XY},\qquad
 R^{(2)}=R_\emptyset-R_X-R_Y+R_{XY}.
$$

The first combination retains interference of $X$ or $Y$ with the centre or $Z$. The second retains interference between $X$ and $Y$. The [finite split](Star.lean) cancels everything else. One contact exposure cannot detect this change because all paths to a given final word have the same write before any field advance.

* With the pilot parked, let $K_{i,h}$ be combination $h$ of the probability that the lower returns to the centre after the second exposure. Measure it for disabled source $*$, reference 0 and excited 1.
* With the source disabled let $J_{*,h}$ be combination $h$ of the pilot-odd part of $P_X-P_Y$ at the same final count. Here $P_X,P_Y$ denote final occupation probabilities. Pilot-odd means half the forward reading minus half the reverse reading.

Let $\Theta$ be any independent symmetric random angle added on $X$, subtracted on $Y$ and zero on the other paths. It multiplies both comparisons of order $h$ by $\mathbb E\cos(h\Theta)$. The two source preparations can have different distributions. Thus the predicted change in the outgoing signed write with **no intermediate copies** is

$$
 \boxed{\Delta j=-4\sum_{h=1,2} J_{*,h}\,
       \frac{K_{0,h}-K_{1,h}}{K_{*,h}}.}
$$

The factor four is the charge moved. Both denominators must be resolved. Neither the emitter's amplitude nor a free spectral fit enters this calibration identity. The [independent test](test_material.py) starts from all native swaps, sums the four possible intermediate orders and checks the formula also for a mixture with two nonzero amplitudes. Copying both leaves gives zero signed response.

## What fixes the signs on these patches?

In order centre, $X,Y,Z$ there are four words. The total electric write of any path within one exposure equals the difference of its final and initial labels $w_i$, where $w_0=0$ and $w_i=4e_i$ on the three leaves. This follows for every swap, including the identical-colour exchanges. Factoring out those translations gives the exponential of half the star graph Laplacian. Write

$$
 e=e^{-it/2},\quad z=e^4,\quad
 a=(1+3z)/4,\quad b=(1-z)/4,\quad w=(3+z-4e)/12.
$$

The centre amplitude is $a$, each centre-leaf amplitude is $b$, and the leaf block is $eI+w\mathbf1\mathbf1^T$. The first exposure therefore has no sensitivity to the incoming field. In the intervening c4 step, the magnetic factor commutes with electric translations and cancels in the comparison of paths to a common final order. The electric factor prices path $i$ by $\exp(-i\|E+w_i\|^2/108)$. Relative to the centre each leaf has phase $-\delta$ with $\delta=4/54$ from the calibrated $-1$ reading. The source adds $\mp\theta$ and the pilot adds $\mp\phi$ on $X,Y$, with $\theta=4s/54$, $\phi=4l/54$ for the positive launches.

Let $V_{ij}$ be the Gaussian visibility of this path difference. Put $A=V_{0X}+V_{0Y}$, $B=V_{XZ}+V_{YZ}$, $C=V_{XY}$. Direct multiplication gives

$$
\begin{aligned}
 r&=2\operatorname{Re}(\bar a^2 b^2e^{-i\delta}),&
 v&=2|b|^4,\\
 u&=-2|b|^2\operatorname{Im}(\bar a e\,e^{-i\delta}),&
 y&=2|b|^2\operatorname{Im}(\bar e w),\\
 (K_{*,1},K_{*,2})&=(rA+vB,vC),&
 (J_{*,1},J_{*,2})&=(-(uA+yB)\sin\phi,-2yC\sin2\phi).
\end{aligned}
$$

At $t=2$, $(r,v,u,y)$ is approximately $(0.02540,0.08545,0.02451,0.08211)$. All four are positive. Each $K$ falls by $K_{*,h}\Delta p(1-\cos(h\theta))$, so $\Delta j>0$. This uses the angular distribution of the actual source.

For the bounds, let $L=C_{\rm seam}A_F^{-1}C_{\rm seam}^T$ on the full native sphere. For $d=(w_i-w_j)/4$ in outward star orientation the known first moment is $m=d^TLd$. Subtract its projection on the all-ones star gradient to obtain squared norm $n$. The [native bound](../broadcast/NOTE.md) places the spectrum in $[0,9]$. There $2x/\sqrt{27}\le\sqrt{x/(1-x/36)}\le2\sqrt{x/3}$. The [electric c5 variance](../../../row_26/catalogue_source/broadcast/NOTE.md) along $d$ consequently lies between $2\sqrt3\,m$ and $6\sqrt{3mn}$ by Cauchy–Schwarz. Multiply the variance by $-(4/54)^2/2$ and exponentiate for $V_{ij}$. The receipt evaluates both corners of this enclosure. They need not be jointly realizable. The transfer and both centre losses increase in each relevant visibility. No missing exterior face is assigned a value.

## Two different transmitters and a work control

Use the [independently verified routes](../../../row_26/catalogue_source/route.py) on separate sender copies. Compose the common and confined tours with equal or opposite signs, giving $6C_0$ or $6C_1$ for the two source-face columns. Each has work six per pulse, by the sum of squared signed writes divided by 36. Feed both the same probability settings as a calibration choice. The visible component is the original common tour, and the opposite confined components are orthogonal to it. Their first-step exterior increments vanish. Thus both transmitters give the same two clock losses and the same two pilot changes here even though they act on different faces. This is a matched comparison on a pair that shares its exterior channel.

Doubling the common tour and quartering its probability keeps the mean emitted work identical. It reduces each loss by the factor $\cos^2(h\theta/2)$ relative to the original. The [work identity](Star.lean) gives the difference exactly. Both changes in the pilot are then smaller. Energy alone cannot fix this material response at finite amplitude.

## What the two receivers see

Both listeners use three outward contacts, with the other end recording the opposite sign. Each first sees the pilot at one. The first star exposure writes the same mean for both pilot signs. The second changes that mean at two. Neither receiver shares a stock with the star. One advance later their unit responses to the three branches are $b_{\rm tap},-b_{\rm tap},0$, as checked on the recorded chart. No future exposure can affect this comparison at three.

In the [three-contact convention](../broadcast/NOTE.md#what-the-receivers-can-infer-in-three-counts), the ratio of unit response to direct pilot is $(7\mp13i\sqrt3)/834$ and $(7\mp19i\sqrt3)/849$ respectively, with the upper sign at A. Both determinants are nonzero. The first changed filter coefficient is $d=\Delta j$ times this ratio at lag two. The reported turn and delay are $\arg(1+d)$ and $2\operatorname{Re}(d/(1+d))$ on this short filter.

| Pair beginning | Centre return drop, no copies | Turn at A, picoradians | Lag at each receiver, trillionths of a paired count |
|---:|---:|---:|---:|
| 38077 | $[3.99,4.14]\times10^{-8}$ | −69.07 to −66.69 | 41.46 to 42.95 |
| 77348 | $[7.51,7.81]\times10^{-8}$ | −128.44 to −123.58 | 52.57 to 54.64 |

These are conditional expectations in an exploratory test. If each local probability or signed mean has absolute error at most $10^{-10}$, each split has error at most $4\times10^{-10}$, and a difference of splits at most $8\times10^{-10}$. This preserves the signs of both losses (each above $1.56\times10^{-8}$), both signed calibrations (magnitudes above $0.00077$) and the denominators (above $0.080$). No bank of measured stock returns or apparatus precision at the indicated scale is claimed.

**A clock ambiguity that changes an actual reading.** Changing the positive exposure from $2$ to $2+2\pi$ takes $e$ to $-e$ and $w$ to $w+2e/3$. It fixes $a,b$, every centre reading here and the incoming work. It negates $u,y$ and therefore $\Delta j$. Both turns and both lag signs reverse. One can discriminate these exposures on fresh copies by starting the lower at a particular leaf and reading that leaf after one exposure. Its probability $|e+w|^2$ is 0.556755 versus 0.416552. The signed calibration also distinguishes them.

This finite test uses two persistent exposures on the actual patches. The [long-wave autonomous medium calculation](../../phase_source/stationary/medium/autonomous/NOTE.md) takes a different limit on a regular plane. Here the first pilot arrival stays fixed. The centre comparison measures material return probabilities, and the lag describes the first changed portion of the received pilot. A proper clock rate or delay and a gravitational bearing on the same reconstructed geometry remain open.

## Replay

From RER with the adjacent Collider and mounted release, run

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.material
python3 -B -W error -m "$m.read" --verify --full
p=$(printf %s "$m" | tr . /)
python3 -B -W error -m pytest -q -p no:cacheprovider "$p"
(cd Lean && lake env lean "../$p/Star.lean")
~~~

Without the full flag the replay uses the pinned source, pulse and patch records.
