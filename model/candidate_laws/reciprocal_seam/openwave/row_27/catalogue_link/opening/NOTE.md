# A single strict opening reaches the two optical panels

**The meter sees the same signal when the net change in field energy is negative, zero or positive.** On the second panel an exact loss of stationary field energy can pay for the outgoing signal. A reversed pilot separates a small change of gain from a much larger additive phase. The gain changes a controlled return. The passive pilot retains its phase.

[Source, prices and controls](../../../row_26/catalogue_source/opening/NOTE.md) · [Original panels and visibility bounds](../broadcast/NOTE.md) · [Replay](read.py) · [Records](readings.json) · [Independent checks](test_opening.py)

## A measured contact and a prepared comparison

Use release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. The contacts, slot orientations and archived positive writes identify where to ask the question. The following are predictions for new preparations on these contacts. The archive did not sample the experiment.

| Source seam in positive orientation | Pilot face $P$ | Meter face $G$ | Listener 1 | Listener 2 |
|---|---:|---:|---:|---:|
| 1360103518 → 1360103513 | 38069 | 38086 | 1360103528 | 1360103547 |
| 1360241572 → 1360241575 | 77461 | 77347 | 1360241596 | 1360241629 |

Prepare the double beside a vacancy, three compensating colours and the minimum gradient of the [source comparison](../../../row_26/catalogue_source/opening/readings.json), with the same radiative c5 blank throughout. Compare parking against one strict comparison. Summing squared amplitudes of the orthogonal stock and collar records gives $0$ or $+3$ on this one seam with equal probability. Retain both outcomes. There is no additional operation at the source.

The two source trials on the first panel have opposite signs of mean field work. On the second panel the three trials give $-35/2448$, **zero**, $+35/1224$ respectively. For zero the colours sit at 1360241573, 1360241241 and 1360241234. Even conditional on movement, the mean field work is zero there. All these changes of preparation affect only the static gradient for a given panel. The identical transverse response below distinguishes a moving current from its net field cost.

An independent calibration uses the [two local source phases](../../../row_26/catalogue_source/opening/phases.json) on matched copies. Writing $K=(CA^{-1}C^T)_{ee}$ for the source seam diagonal, the squared current in units of three is $108(\varphi_2-2\varphi_1)/K$. It equals one on every trial, even when the first phase vanishes. By linearity the squared count-three signal is this factor times the square of the unit-launch entry below. The calibrated magnitude suffices for the hand and the tagged gain. The passive offset also uses the positive seam orientation recorded on movement.

### Keeping the source price unchanged

For each of $P,G$ place a lower of charge $-3$ at the rim owner listed below and a colour $+1$ at each of its three neighbours. Two neighbours lie on the rim. The two groups, including the remaining rim owners, are disjoint from one another, the source, every choice of compensators and the listener contacts. For owner by seam incidence $D$ with outward sign positive, the stationary increment at centre $r$ is $-D^T e_r$. It has the required divergence and support on exactly three seams. Its inner product with the source gradient is $-\rho_{\rm source}(r)=0$, it vanishes on the source seam and its curl vanishes. The two increments are orthogonal.

| First source face | Pilot centre | Meter centre |
|---:|---:|---:|
| 38077 | 1360103492 | 1360103541 |
| 77348 | 1360241577 | 1360241362 |

Orient each six-cycle from the centre with stock labels $[5,1,0,0,0,2]$. Swap slots 1 and 2, traverse the cycle by six successive full exchanges starting at slot 0, then exchange $(j,j+1)$ for $j=4,3,2,1$, then undo the first swap. With field advance paused, these twelve exchanges restore every label and write $3 C_f$, with $C_f$ the face column of the oriented seam by face matrix. The replay verifies both directions. This replacement of the stock word preserves the pilot and meter writes of the original panels while localizing the added static gradients.

## A one-count lead

The original simultaneous appointment gives **zero** incident source signal at the meter. For this follow-up let the source open at count zero, launch the independently reversible pilot at count one and read the meter at three. The two listeners record the pilot at two and its first changed return at four. The source owner, the two centres and both listeners keep individually calibrated [two-gap records](../../../row_29/wave_clock.py) through count four. Pairing one c3 advance with each continuing c6 record and aligning the appointments are supplied calibrations.

Let $A$ be the diagonal of corner counts divided by six. For the positive source arm start at $E_0=3 e_{\rm seam}, B_0=0$ after subtracting the parked background. Apply
$$
 B_{n+1}=B_n-A^{-1}C^T E_n/3,\qquad E_{n+1}=E_n+C B_{n+1}/3 .
$$
Both faces carrying $B_1$ have complete neighbourhoods. Thus $B_2$ has no unlisted support, and $B_3$ at these stations uses only known entries. At one the cross terms of either pilot with the source vanish, including the shear term, since $C_P^T E_1=C_P^T C B_1=0$. Both stations read zero from this arm at one and two. Their count-three values and the separate two-count transfer of the positive pilot are

| First source face | $B_3(P)$ | $s=B_3(G)$ | Pilot transfer $\ell$ either way |
|---:|---:|---:|---:|
| 38077 | $-1/156$ | $-1/156$ | $1/13$ |
| 77348 | $-1/513$ | $-4/1539$ | $4/57$ |

The unit-area endpoints have symmetric two-count transfer by the matrix $C^T C A^{-1} C^T C$. The [Collider replay](check.mjs) checks the exact source fractions. Two different continuations of unlisted faces also agree through these counts.

## Phase, hand and gain are distinct comparisons

On passive copies read either endpoint with the opposite endpoint launching the pilot. Write $\theta=B_3/6$ at the receiving face, $\phi=\ell/6$ and $V$ for its blank visibility. In the same parked phase reference, the two signed fringe means are
$$
 Z_\pm=V e^{\pm i\phi}(1+e^{i\theta})/2 .
$$
The source adds phase $\theta/2$ and multiplies visibility by $\cos(\theta/2)$. At $G$ the offsets are about $-534.19$ and $-216.59$ microradians. The measured pilot phase $\arg(Z_+/Z_-)/2=\phi$ is unchanged. Conditioning on the opening record would instead give a known offset of zero or $\theta$.

Use the [two-exit meter](../broadcast/NOTE.md) at $G$ with $h=1/3$. With the pilot parked the hand reads $m_i=\cos h+i\sin h\, X_i$, where $X_0=V$ and $X_1=V(1+\cos\theta)/2$. Thus
$$
 \Delta X/V=-\sin^2(\theta/2)
 = -2.8535683\times10^{-7},\quad -4.6911600\times10^{-8}
$$
in panel order. With mixing angle $\pi/2$ and a signed pilot the mean writes on the opening copies are
$$
 J_\pm=\tfrac32\cos h\,V
 \frac{\sin(\pm\phi)+\sin(\theta\pm\phi)}2 .
$$
With no pilot the additive write is over $10^5$ times the tagged change on both panels. Taking half the difference on reversing the pilot, then subtracting the parked-source result, gives $\Delta j=\tfrac32\cos h\sin\phi\,\Delta X$. This removes the source-only signal and all static offsets.

The reference matters. Physically biasing the meter on **both** preparations by $-\theta/2$ puts the two arms at opposite phases with equal cosine. Then $\Delta X=0$. Recentring each preparation separately would give $\Delta X/V=\cos(\theta/2)-1$. All tabulated active results use one reference fixed to the parked source.

## What the listeners can infer

For each listener take the recorded outward triples $a,b$ after one count from the pilot and a unit meter write respectively. Both have a nonzero two-slot determinant, so the [common-filter identity](../Taps.lean) excludes a purely temporal reshaping of a fixed triple. In the registered slot display $D(a)=\sum_{k=0}^2 a_k e^{2\pi i k/3}$, the ratio of the two signed histories through the first changed return is $1+d z^2$ with $d=\Delta j D(b)/D(a)$ and $z$ one count of delay. Additive pilot-independent readings cancel on reversal. Other pilot terms through this order are identical on the two preparations and cancel in the ratio. Use the turn $\arg(1+d)$ and the short filter phase slope $2\operatorname{Re}[d/(1+d)]$.

| First source face | Hand phase change in nrad | Listener 1 turn in nrad | Delay in billionths of a paired count |
|---:|---:|---:|---:|
| 38077 | −67.08 to −66.76 | +4.65 to +4.68 | +2.89 to +2.91 |
| 77348 | −11.00 to −10.96 | −0.08666 to −0.08638 | +0.03674 to +0.03687 |

Listener 2 sees the opposite turn and the same slope. The ranges cover the [visibility bounds](../broadcast/bounds.py) at fixed calibration. These are ideal predictions. No sampling precision at this scale is claimed. At mixing angle $3\pi/2$ both optical signs reverse, and at zero the changes vanish. The hand reading survives both controls. The result establishes a one-encounter phase response and a direction-dependent controlled return. First arrival is unchanged. A recurring proper clock shift and a gravitational turn or delay independent of the instrument remain open.

## Reproduction

From RER with the adjacent Collider checkout, Node and the mounted archive run

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.opening
python3 -B -W error -m "$m.read" --verify --full
python3 -B -W error -m pytest -q -p no:cacheprovider "$(printf %s "$m" | tr . /)"
~~~

Omit the full flag for replay from the committed receipts. The independent two-exit comparison uses the Collider checkout.
