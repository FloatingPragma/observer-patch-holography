# A neutral timing signal on the charged guide

Observer **2661** can compare two releases using exactly the same inventory and path. In one, a weak lower carries charge across the cuts. In the other, the moving colour label leaves the charge on every site unchanged. The first pair of moving frequencies on each release gives a band edge of **0.041618 to 0.041715** in exchange units. The other 31 pairs pass the comparison. Halving the charged exchange gain makes all 31 fail. A separate field pulse distinguishes the neutral material signal from light. [Calculation](neutral_clock.py) · [Independent checks](test_neutral_clock.py)

## Making the reference with the same stocks

Use the [66-owner path](ALTERNATING_SOURCE.md) in `20261203-electric-seams-v1`, Level 4, seed 2026120113. The Level 4 manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The journal SHA-256 is `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. It supplies the enrollment and the sharp comparison of 2661 and 2663. Use replicas for both releases, with the same closures and branch preparation. Keep both collar coins. Place the charged lower at 2661 by exchanging the two stocks if the lower arrived at 2663, waiting otherwise. This gives the charged start. Use $t=n/3$ at $n$ matched comparisons on the continuing clock of 2661.

For the neutral trial, exchange all 66 mobile stocks with branch colours. Take the first colour 2 to index zero. In branch order take all 33 of colour 1 and the first 32 of colour 3 to the other sites. For each transposition move along the unique route from the receiving site to the donor, then retrace every link except the last. The [326 dressed swaps](neutral_clock.py) include every electric write. Take one free field step after each. Every intermediate word is sharp. The reverse sequence recovers the original labels and field. The energy of the parked field changes from $394/36$ to $654/36$. The controller supplies this difference. The two trials have different local backgrounds and no common absolute energy reference.

Every mobile site holds one colour with charge $+1$ third of $e$. On the positions other than the unique colour 2, prepare the normalized equal superposition of the $\binom{65}{33}$ assignments of the other colours. This preparation is supplied. One implementation sorts the two spectator colours and emits them in order. With $a$ ones and $b$ threes in the sorted suffix, split the next position into one and three with amplitudes $\sqrt{a/(a+b)}$ and $\sqrt{b/(a+b)}$. Exchange the first one with the first three on the latter alternative so either suffix stays sorted. Use a rotation between those alternatives controlled by the preceding prefix and compensate its relative phase. Deterministic suffixes require no split. Every complete assignment has probability $33!32!/65!$ by telescoping multiplication. Keep the controls coherent and remove all temporary records. The field step is common throughout because every label in the split has the same charge.

Denote the prepared vector with colour 2 at $j$ by $|j\rangle$. Any adjacent exchange permutes the spectator words bijectively and takes the tag to its exchanged position. The electric field is fixed. Thus this 66-dimensional space is invariant and each exchange acts as the corresponding transposition. A single unsymmetrized spectator word need not have this property. Every load is one, so even a meter retaining $8(n_i-n_j)^2$ gives zero contrast. With the supports parked and all 65 bonds active the generator relative to the parked field is $J_n L/2$, for the path Laplacian $L$. The tag moves with no charge current. During the charged trial the path contains one lower and otherwise upper singles. The charged trial retains its original background and dressed exchanges.

## Reading the edge without a momentum fit

Measure the [duration counter](BAND_EDGE.md#clock-protocol-and-finite-count-error) on each trial. Uniform starting addresses are prepared by the same booked routing of the unique tag. At the first position hold the tag for the complementary duration, with the field active. Unread intermediate addresses retain coherence. The neutral cosine modes have components $\cos[(j+1/2)k]$ at $k=\pi l/66$ for $0\le l<66$. Their frequencies are $J_n(1-\cos k)$, including both end corrections. On each trial subtract the sorted frequency at $33-r$ from that at $33+r$ and divide by two, for $1\le r\le32$. The [finite charged spectrum](BAND_EDGE.md#the-full-finite-spectrum) and the neutral cosine modes give

$$
q_r=\pi r/66,\qquad
E_r=\sqrt{M^2+J^2\sin^2 q_r},\qquad \epsilon_r=J_n\sin q_r .
$$

Here $M$ is the signed stagger. A scalar per conserved stock cancels in each difference. The proposed common propagation coefficient $J=J_n$ predicts that the **difference of the squared widths**, $E_r^2-\epsilon_r^2$, is independent of the index. The test only uses the two frequency lists and their common resolution. It does not need a value of $M$, a pitch length or a momentum assignment.

The [counter simulation](band_clock.py) uses seed 50175019 for three panels of 65,536 independent readings each. Require 66 recovered lines in each panel. Use the same frequency radius $b<0.000018$ for each half-difference. The [false enclosure bound](BAND_EDGE.md#clock-protocol-and-finite-count-error) for up to eight panels applies here. For positive widths exceeding $b$, the allowed squared edge lies between
$(E_r-b)^2-(\epsilon_r+b)^2$ and $(E_r+b)^2-(\epsilon_r-b)^2$ using the two reported central estimates.

| Trial | First charged width | First neutral width | First inferred edge | Other pairs consistent |
|---|---:|---:|---:|---:|
| Unit gain | 0.063247 | 0.047582 | 0.041618 to 0.041715 | 31 of 31 |
| Half charged gain | 0.047981 | 0.047582 | 0.005884 to 0.006442 | 0 of 31 |

The first neutral width divided by $\sin q_1$ gives $J_n$ between 0.999629 and 1.000385. Thus the unit-gain edge divided by $J_n^2$ gives **0.041586 to 0.041746** in neutral action times exposure per pitch squared. The first comparison alone would also admit a small positive edge in the changed trial. Every subsequent squared edge there has a negative upper bound. Analytically the changed law replaces $M^2$ by $M^2-\tfrac34\sin^2 q_r$. It keeps the neutral reference, signs, routing and alphabet.

## Predicting an arrival from the first comparison

A different test starts both tags in the [same window](CURRENT.md#can-one-rest-energy-explain-the-currents) on addresses 16 through 47 by index. Give the two sublattices **equal amplitude** at each cell before the carrier phase. The launch uses no gap parameter or selected band angle. Count the change in mean index over 12 comparisons and divide by four. Keep all addresses. The charged forecast uses the midpoints of the first edge and neutral-rate intervals, and the positive sign from the [signed pulse](CURRENT.md#inferring-the-sign-from-one-arrival-law). Include the free end diagonals on both releases.

| Carrier index | Neutral drift | Charged forecast | Charged drift | Half charged gain |
|---:|---:|---:|---:|---:|
| 1 | 0.990364 | 0.972064 | 0.972058 | 0.486025 |
| 11 | 0.858653 | 0.849673 | 0.849667 | 0.422113 |
| 22 | 0.495743 | 0.494631 | 0.494628 | 0.244963 |

The drift columns give the means of the full terminal address laws. Let $d_J,d_M$ be half-widths of the fitted intervals and $j$ the neutral-rate midpoint. After removing a scalar the generator error has norm at most $d_J+d_M$, since $\|L/2-I\|\le1$. Duhamel's estimate on the vector error at time $s$ is $s(d_J+d_M)$. The current error in operator norm is at most $d_J$ and the fitted current norm at most $j$. Integrating gives a forecast error at most $d_J+jt(d_J+d_M)<0.002081$ here. Independent finite counts of positions would add sampling uncertainty. For example, with $2^{27}$ copies per drift, the nine signed score means each lie within $(65/4)\sqrt{\log(1800)/(2\cdot 2^{27})}<0.00272$ of their laws with simultaneous probability above 99% by Hoeffding's inequality. All numerical spectra and drifts use floating point.

## A frequency-dependent speed comparison

For the separate [carrier current test](CURRENT.md#can-one-rest-energy-explain-the-currents) use a neutral packet with equal sublattice weights and the charged upper spinor set by the signed drift calibration. Measure the same two quadratures at each launch. In the velocity ratio the measured common window factor cancels. The neutral velocity is $v_n=J_n\cos q$ on the increasing branch. With $J=J_n$ the charged velocity satisfies
$$
\frac{v}{v_n}=\frac{\epsilon}{E},\qquad
E\sqrt{1-(v/v_n)^2}=|M|.
$$
These are carrier identities with the prepared spinors. The unaligned releases above test propagation independently. The neutral signal slows at higher phases. Its velocity is a measured material reference at the matched phase.

| $r$ | Neutral velocity | Charged velocity | Edge using matched speed | Edge using speed one |
|---:|---:|---:|---:|---:|
| 1 | 0.998867 | 0.751470 | 0.041667 | 0.041728 |
| 11 | 0.866025 | 0.863034 | 0.041667 | 0.253448 |
| 22 | 0.500000 | 0.499422 | 0.041667 | 0.751157 |

A constant speed $J_n$ would give the squared edge $M^2+J_n^2\sin^4 q$. For $0<q\le\pi/66$ the relative energy deficit against $\sqrt{M^2+J_n^2 q^2}$ is at most $q^2/6<0.000378$. The relative speed deficit against its derivative is at most $2q^2/3<0.00152$. Indeed $\sin q/q\ge1-q^2/6$ and the ratio of the two speeds lies between $\sin(2q)/(2q)$ and $\cos q$. Only the endpoint of that interval of phases occurs in the paired finite spectrum. The smaller phases describe the measured period-two interior continued to long wavelengths. No change of the common clock or ruler makes $v_n$ constant across these records.

## Does the light of the same guide give this speed?

Every path link of the tree is a bridge. A face boundary has zero coefficient on a bridge. No free face pulse can propagate from one path site to the next there. A connected external channel joining two distinct positions would form a cycle with part of the path. Preserving every path bridge precludes that comparison.

On separate replicas use the [registered face step](../../row_29/forced_step/forced_step.py). Place the lower at 5017 and an upper at 5019. Apply a dressed exchange or hold. The change on the oriented seam from 5017 to 5019 is $+3$ thirds. The next observer reads the resulting difference from 5019 toward 5016 one field step later. The response on this second seam is $-3h^2\sum_f C_{2f}C_{1f}/A_f$ for the oriented face incidences $C$ and areas $A_f$, $h=1/3$. A colour exchange on the same pair gives zero charge write and zero response in every setting.

| Field aperture | Response in thirds |
|---|---:|
| Guide tree | 0 |
| Reopen 1318 to 1319 | $-2560/7677$ |
| Full Level 4 enrollment | $-1/3$ |

The single reopening gives the hexagon 1318, 5017, 5019, 5016, 1316, 1319. The [area rule](../../../SPEC.md#declared-construction) gives areas 1 and 2559 on its two sides. There is one extra circulation. To minimize the squared longitudinal field for each sharp charge pattern, subtract the projection on the six-link cycle from the tree field extended by zero. The squared sum drops by the circulation squared divided by six. For the lower on the three consecutive sites 5017, 5019, 5016 the circulation magnitudes are 5, 2, 1. The minimum electric work readings for the two transfers become **$1/72$ and $7/72$**, replacing $-1/12$ and $1/12$. These are static comparisons on separately relaxed preparations. A dynamical exchange can excite the circulation too.

The matched material speed and band edge concern the tree. Reopening one link changes the very electric work that supplies the edge. The test identifies neither a vacuum light speed for this mode nor an absolute electron rest energy. The independent physical length and time calibration and a charge carrier with the required electron identity are separate measurements.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -m "$pkg.neutral_clock"
python -B -m unittest "$pkg.test_neutral_clock"
~~~
