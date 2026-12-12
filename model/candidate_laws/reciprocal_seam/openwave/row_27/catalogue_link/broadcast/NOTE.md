# One emitted work difference, a separate clock and two views of the pilot

**The measured work of the outgoing pulse predicts a phase loss at a disjoint meter in two paired counts.** A separately reversible pilot first reaches two more receivers after one count. At three they read a change in the pilot's direction relative to its first arrival. The receivers agree on the component along their first signal and see opposite transverse changes. Reversing the meter's mixing operation reverses both components while preserving its phase loss and the emitted work.

[Source and stock control](../../../row_26/catalogue_source/broadcast/NOTE.md#can-the-source-also-change-the-outgoing-work) · [Pilot and hand calculation](read.py) · [Records](readings.json) · [Independent checks](test_broadcast_link.py) · [Earlier three-unit meter](../NOTE.md)

## The same two catalogue sources

Use the assisted comparison on release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. The registered contacts and source openings come from the archive. The displaced c5 preparation, random phase, helper operation, pilot, controller and readings after release are commissioned calculations. The [source receipt](../../../row_26/catalogue_source/broadcast/readings.json) fixes the input before the pilot is read.

| Source faces | Pilot face | Meter face | Receiver 1 | Receiver 2 |
|---|---:|---:|---:|---:|
| [38077–38078](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0) | 38069 | 38086 | 1360103528 | 1360103547 |
| [77348–77458](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/77348-77458/0) | 77461 | 77347 | 1360241596 | 1360241629 |

Write $C$ for oriented seam by face incidence, $A_f$ for native corner count divided by six, $\kappa=18$ and $h=1/3$. Keep the helper and retain both terminal orders. The arrival branch emits either sign of $3C(1,1)$ on the source pair with equal probability. The other branch emits zero in this channel. The odd mode is confined and factors from the remaining c5 modes. Pulse probability is $p_0=(1-V_{\rm source})/2$ with an unexcited input and $p_1=p_0+\Delta W/W$ with the excited input. Here $W$ is the field work per emitted pulse. The blank comparison thus includes pulses. The sign-averaged excess $\Delta W$ is the work in this channel, independent of any added pilot. It excludes the controller budget.

On fresh copies independently reverse a three-unit winding around the pilot face, or leave it parked for the hand test. Use the earlier neutral six-stock word, lower against vacancy, also at the meter. Each cycle is simple. The replay checks that each set of 26 exchanges restores the stocks with the required signed write and checks its inverse. Both cycles, the original source support including its helper, and the two receivers with their three partners are mutually disjoint. These added stocks and the coherent controller are preparations. Subtract the matched parked background, including its deterministic phase.

One of the original partners, the first owners in the two recorded cycles and both downstream receivers keep separate [two-gap click records](../../../row_29/wave_clock.py). They read zero through three from four stamps each, using two different gains with separate calibration. Match the first two launches at zero and take one free c3 advance per continuing c6 record. The pairing and gain schedule are supplied. No absolute time origin or conversion to proper time has been inferred.

## An exterior comparison independent of the missing faces

For any one of the three circulation writes $u$ the first free step gives
$$
 B_1=-A^{-1}C^T u/3,\qquad E_1=u+CB_1/3 .
$$
At the meter $G$, $B_1=0$ for the source and pilot. The first nonzero reading there is $B_2=-(C^TE_1)_G/3$. Each side of $G$ has both faces indexed. Every incident edge of each launch carrying nonzero $u$ is present. These facts suffice to compute all the first-step curls entering $G$, even where a pilot side elsewhere faces an unlisted neighbour. The same check covers every receiver tap used at one step. The proof does not use three free steps on a truncated chart.

| Pair beginning | $W$ | $\Delta W$ | $B_2$ from source $s$ | $B_2$ from pilot $l$ |
|---:|---:|---:|---:|---:|
| 38077 | 5/2 | 0.00287486 | 2/13 | 1/13 |
| 77348 | 3 | 0.00506168 | 40/171 | 4/57 |

The responses in the table are for the positive arms. The [exact Collider comparison](../../../row_26/catalogue_source/broadcast/field.mjs) checks the first step. A matrix calculation with two different assignments of unlisted neighbours checks these inputs separately. The assignments change later fields. No infinite or periodic extension of the local patch is assumed.

## A local hand reading fixed by the work

Use the pilot parked. Let $V_G$ be the visibility at $G$ on a calibration copy with the common pulse disabled. The three-unit contrast averages to
$$
 X_i=V_G[1-p_i(1-\cos(s/6))],\qquad
 \boxed{\frac{X_1-X_0}{V_G}=-\frac{\Delta W}{W}\,2\sin^2(s/12).}
$$
In pair order the ratios are **−3.78002 × 10⁻⁷** and **−1.28208 × 10⁻⁶**. Thus the meter can infer the emitted work difference without seeing the terminal order or learning the sign. Without the helper, both preparations always send a pulse and the cosine difference vanishes.

**Tighter bounds before the calibration.** On the radiative blank the flux variance at the unit-area face is $\kappa/2$ times the local spectral mean of $f(x)=\sqrt{x/(1-x/36)}$ for $H=A^{-1/2}C^T C A^{-1/2}$. This follows by completing the oscillator square in the [source comparison](../../../row_26/catalogue_source/README.md). The zero mode makes no contribution. Thus $V_G=\exp(-\langle f\rangle_G/8)$.

Use the [full native chart identity](../../../../../../../Lean/Screen/AreaWeightedFaceStep.lean#L191) $18A-2C^TC=T^TT$, where $T$ counts each owner's corners on each face. For one owner's three corner values, three times the sum of squares less the square of the sum equals the sum of the three squared differences. Each seam appears twice and merged sides contribute zero. This puts the spectrum in $[0,9]$. This statement uses a native completion with all corner counts. It need not hold for arbitrary external extensions or a chart made by discarding unlisted neighbours.

Write $m_k=(H^k)_{GG}$. All walks of length at most three back to $G$ stay on $G$ and its neighbours. Each of their complete seam lists is present, including sides where only the interior face is indexed. These sides count in the diagonal entries. Thus $m_0=1,m_1=6$, and the next two moments are fixed. The [bounds calculation](bounds.py) uses no fourth moment.

| Pair beginning | $m_2$ | $m_3$ | Lower bound on $V_G$ | Upper bound on $V_G$ |
|---:|---:|---:|---:|---:|
| 38077 | 516/13 | 46328/169 | 0.717416161698 | 0.721166422135 |
| 77348 | 1457/38 | 183187/722 | 0.716405225627 | 0.718688535361 |

To see why these enclosures follow, let $a,b$ be the two roots of the monic quadratic orthogonal to $1,x$ for these moments. Interpolate $f$ and $f'$ at both. The cubic majorizes $f$. Interpolating at $0,9$ with a double node at $c=(9m_2-m_3)/(9m_1-m_2)$ gives a minorant. Indeed
$$
 \frac{f^{(4)}(x)}{f(x)}
 =\frac{432[(x-9)^3+243(x-9)-729]}{x^4(x-36)^4}<0
 \quad(0<x<9).
$$
The interpolation errors have this derivative's sign times the signs of $(x-a)^2(x-b)^2$ and $x(x-9)(x-c)^2$, respectively. Continuity suffices at zero since only its value is used. The cubic means are the two-node and three-node weighted sums of $f$ evaluated at the corresponding nodes. The replay brackets square roots by integer arithmetic and exponentials by alternating rational sums, then rounds the visibility outwards. Tests independently verify cubic exactness and the outward rounding. The bounds cover uncertainty in the unobserved chart with the stated c5 preparation. They do not include error on the source calibration.

At count two apply a controlled winding, mix the two arms by $\exp(i b\sigma_x/2)$ and undo the winding. Use $b=\beta\pm h$ coherently for the two settings of a hand, with common scalar phase. Both exits are retained. Their cross overlap is
$$
 m_i=\cos h+i\sin h\,X_i .
$$
The [two-exit calculation](../NOTE.md) gives this by multiplying the columns. The phase change is $\arg(m_1/m_0)$, independent of the common mixing angle $\beta$. It is the change on one scheduled encounter. Increasing $V_G$ increases its magnitude since the two arctangent arguments have product below one. The smallest change of the imaginary quadrature over both cases exceeds $8.87\times10^{-8}$. At $2^{55}$ independent signs per preparation the Hoeffding failure bound $2\exp(-n\,\mathrm{gap}^2/16)$ at half that separation is below $5\times10^{-8}$ for either pair. No sample bank of this size was taken.

## Remove the return entirely and exchange the endpoints

**Each endpoint can detect the increased pulse probability using only terminal comparisons.** The [passive replay](passive.py) switches which of the two simple hexagons sends the signed pilot. The other reads on fresh copies at count two. There is no intervening controller, no analysis of an exit's later field and no record selection. The pilot response is reciprocal. With $L=C^TC$ the first nonzero entry for the two disjoint unit faces is $(LA^{-1}L)_{GP}/9$, symmetric in $G,P$. Every intermediate face is known since $G$ has no missing neighbour. The same holds for the source response at $P$ since both source faces have no missing neighbour.

| Pair beginning | Source at $G$ | Source at $P$ | Pilot phase at either end, positive arm | Extra pulse probability inferred at both |
|---:|---:|---:|---:|---:|
| 38077 | 2/13 | 2/13 | 1/78 | 0.00114994 |
| 77348 | 40/171 | 10/57 | 2/171 | 0.00168723 |

At the terminal count compare parking with $j$ repetitions of that receiver's three-unit word with the field parked between them. Measure the two Ramsey quadratures on separate copies in the same reference. These are booked comparisons. A pulse-disabled copy with the **same** pilot gives the reference fringe. For one sign of the pilot let its phase be $\phi$, the incident source angle be $\Theta$ and the receiver's blank visibility be $V$. The complex sign mean is
$$
 Z_j=V^{j^2} e^{ij\phi}\, \mathbb E e^{ij\Theta}.
$$
For the assisted preparation, $\Theta$ takes $0,\pm s/6$ with probabilities $1-p,p/2,p/2$. This gives real positive attenuation at all three harmonics. The phase of the independently reversed pilot is unchanged, in accord with the [Weyl transfer identity](../../quantum_transfer/TRANSFER.md). The sign of the controlled return below cannot be inferred as a shift of this passive phase.

**What can be learned without knowing the emitter's pulse size?** Divide the fringe by its nonzero pulse-disabled reference, and let $D_j$ be one minus the real part of the ratio. The following test only needs an additive random phase independent of the common input, with the same law in all three settings. It allows an unknown distribution and cancels the common pilot and blank. For $u=1-\cos\Theta$,
$$
 D_1=\mathbb E u,\qquad 4D_1-D_2=2\mathbb E u^2,\qquad
 D_3=\mathbb E[u(3-2u)^2].
$$
If $D_1>0$, Cauchy–Schwarz gives
$$
 \Pr(u>0)\ge\frac{2D_1^2}{4D_1-D_2},\qquad
 D_1D_3\ge (D_2-D_1)^2 .
$$
The second inequality is the variance test for $3-2u$ under weighting by $u$. Equality holds exactly when all responding trials have one cosine. This is also precisely when the first bound is attained. Thus the first two readings predict a third for a single nonzero magnitude. An exact two-amplitude control reproduces the first two readings of a single-magnitude alternative and fails the third. Multiples of $2\pi$ remain indistinguishable from silence. In the tested mechanism every emitted pulse responds, hence this identifies $p$. Converting that number to work still uses the certified $W$ for the source. Matching probabilities alone do not identify a common emitting event.

The numerical inversion is sensitive to small errors. For the first two harmonics the in-phase reference at either end exceeds $1/4$. Both simple faces have $m_1=6$, and $f(x)\le3(x+4)/(5\sqrt5)$ on $[0,9]$ by squaring, so $V\ge e^{-6/(8\sqrt5)}>0.715$. With the symmetric source one can divide the real means directly. Errors of at most $e=2^{-42}$ on each mean cause errors below $2e/(1/4-e)$ in each loss. Substitution in the probability quotient gives a total span below $0.000085$ around each prediction. At $2^{90}$ independent binary signs per setting, Hoeffding's union bound on 24 in-phase means for the positive pilot is below $10^{-12}$. This is a sensitivity estimate conditional on a single magnitude. The third-harmonic equality is checked on exact expectations, with no claim to certify equality from finite noisy counts. No such trials were taken.

## What the receivers can infer in three counts

Enable the pilot. At each receiver subtract the reversed pilot from the forward pilot and halve the result. This removes the source's direct field. For either hand setting, the added circulation in this signed mean at count two is
$$
 j_i=\tfrac32\sin\beta\cos h\,\sin(l/6)\,X_i .
$$
Indeed the mean write for one incident angle $\alpha$ is $3\sin b\,\sin\alpha/2$ from the two exit derivatives. Taking the difference at angles separated by $\pm l/6$ and averaging opposite source signs gives the formula. This treats the fixed pilot exactly. The tests integrate the separate exit amplitudes over both signs and the blank. The local hand on pilot-free copies predicts the write through $\Delta X=\operatorname{Im}(\Delta m)/\sin h$.

Each receiver reads three outward electric means, agreeing with each peer after reversing its orientation. Let $a$ denote its triple one count after pilot launch. Let $b$ now denote the triple one count after a **unit** meter write on independent calibration copies. All three entries are zero at each corresponding launch. On the two preparations the tagged histories thus have the form

| Receiver count | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| Signed mean | 0 | $a$ | $u$ | $v+j_i b$ |

The two unknown triples $u,v$ are the same in both preparations by linearity before and after the encounter. Only the difference at three is needed. In particular, there is a two-count interval between the first pilot record and the first change. For any two contacts, convolution of one history against the opposite history on the other preparation and subtraction in the reverse order gives coefficient $(j_1-j_0)(a_0 b_1-a_1 b_0)$ at degree four. Each receiver has a nonzero determinant on slots zero and one. The [common-filter identity](../Taps.lean) excludes any common causal temporal reshaping of a fixed three-contact signal as the sole explanation.

For a display use slot number $k$ at angle $2\pi k/3$ and let $D(a)=\sum_k a_k e^{2\pi i k/3}$. This convention preserves the measured zero-sum triples. Their directional ratios are
$$
 \frac{D(b)}{D(a)}=
 \begin{cases}
 -7/18\ \mp i\,13\sqrt3/18 & (38077),\\
 -28/849\ \pm i\,76\sqrt3/849 & (77348),
 \end{cases}
$$
with the upper sign for receiver 1. The pairs were chosen after checking the available cycles and directions. The transverse changes reverse across each pair in the registered slot convention. No spatial embedding of the two display frames is required for the determinant test.

**Define the time filter explicitly.** Divide the occupied display history by the reference history as power series in the one-count delay $z$, after removing their common leading $z$. Retain only the coefficients available through count three. This gives $1+d z^2$ exactly through that order, with $d=(j_1-j_0)D(b)/D(a)$. No continuation of either signal enters. Report the turn $\arg(1+d)$ and the phase slope $2\operatorname{Re}[d/(1+d)]$ of this short filter, the latter obtained by taking minus the derivative of the phase at zero frequency for $z=e^{-i\omega}$. These are summaries of the first return. They are sensitive to the chosen horizon. Neither is a change in the first arrival.

| Pair beginning | Hand phase change, nanoradians | Display turn at receiver 1, nanoradians | Short filter delay at both receivers, billionths of a paired count |
|---:|---:|---:|---:|
| 38077 | −88.86 to −88.44 | +6.16 to +6.20 | +3.83 to +3.86 |
| 77348 | −300.46 to −299.60 | −2.37 to −2.36 | +1.00 to +1.01 |

These predictions use $\beta=\pi/2$. The intervals cover the visibility bounds with the source calibration fixed. Here $d$ scales linearly with visibility and has positive real part. The phase magnitude and the delay increase over this range, directly by differentiation. The predicted electric change at three is extremely small, of order $10^{-10}$ to $10^{-9}$ in the seam units. The replay treats the transfer coefficients as ideal and gives no experimental precision for resolving these turns.

**A discriminating control.** Use $\beta=3\pi/2$ in both preparations. The work and hand readings stay fixed and $d$ reverses exactly. The turn and short-filter delay both reverse sign. At $\beta=0$ the hand still responds and the pilot change vanishes. The light comparison therefore identifies a response to a charged meter on a common source. That source and this hand alone cannot force a gravitational turn or proper delay independent of the meter. No recurring proper frequency shift, exterior metric or universal coupling follows here.

## Reproduction

From RER with the adjacent Collider checkout, Node and the mounted release, run

~~~sh
export PYTHONPATH="$PWD/../large-defect-collider:$PWD"
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.broadcast
python3 -B -W error -m "$m.read" --verify --full
python3 -B -W error -m pytest -q -p no:cacheprovider "$(printf %s "$m" | tr . /)"
~~~

Omit the full flag for the committed source and patch replay. The Collider test requires that checkout and reads only the registered patches.
