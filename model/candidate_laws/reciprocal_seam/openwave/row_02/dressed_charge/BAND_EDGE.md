# Weighing one charged excitation from three moving lines

**Three moving readings predict a stationary frequency between 0.041428 and 0.041908. A separate nine-site clock reads 0.04166644 to 0.04166684.** Both measurements use one mobile negative weak lower. The measured edge is relative to the centre of two propagation bands. The inferred inertial coefficient at unit gain is 0.04139 to 0.04194 in neutral clock and contact units. The phase and work samples are simulations of [these two readers](band_edge.py).

The one-charge result is finite. The measurements discriminate two momentum conventions, expose the lower states and retain the supplier work. The free electron interpretation would require identifying the medium, the energy reference, spatial spin and family of this same excitation. [Filling the lower band](FILLING.md) and [the measured current](CURRENT.md) test two of the proposed identifications.

## The preparation

Use the [charged source and both path lists](ALTERNATING_SOURCE.md) in Level 4 of `20261203-electric-seams-v1`, seed 2026120113. The manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The first path goes from 2661 through 2663 to 333. The second runs from 10 through 11 to 313. At each first pair the journal contains a strict comparison. The enrolled links, their reciprocal copies and the sharp outcomes are original. Supply the branch returns, shutters, other stocks, exchange exposures and coherent counters on replicas. Use the continuing comparison clock of the first owner of each path, with $h=1/3$ against the neutral hand. Joint comparisons use equal record counts. All frequencies below are per unit of that exposure.

On either collar one branch of the strict write puts the lower at the first site with probability $1/2$. For the other outcome exchange the two stocks, waiting the same duration on the first branch. The read-and-correct preparation uses every outcome. The resulting word has one lower and otherwise upper singles on the path. Charges differ by three thirds, while the load of every path site remains one. During a dwell park all branches and turn on all consecutive path exchanges at gain $J$. Each hop writes the measured charge along its traversed edge. There is no free face in this aperture. Every cut is fixed by the position of the lower.

Number sites from zero. The [first arm](alternating_source.py) has $N=66$ sites. The spectator charge to the left of the successive cuts is $b_j=1,2,1,2,\ldots$ in thirds. With the lower at $x$, the outward field after $j$ is $b_j-3[ x\le j ]$. On moving from $j$ to $j+1$ the change in the c4 energy of this link is

$$
\frac{b_j^2-(b_j-3)^2}{36}=\frac{2b_j-3}{12}.
$$

Thus it alternately loses and gains $1/12$. The entire field has squared reading 394 at even positions and 391 at odd ones. Its energy is $C+(-1)^x M$ with $C=785/72$ and $M=1/24$. A phase added per stock cancels. No input from an electron energy enters the instruments. The support pattern supplies the alternation. In fact for a repeated two-link arrangement with integer spectator thirds, bounded work over any number of repeats forces the two prefix readings to sum to three. The edge magnitude $|2b_0-3|/24$ is then at least $1/24$. This is a bound within that construction. Other support periods need a separate comparison.

## The full finite spectrum

The [Lean derivation](ChargedBand.lean) checks the finite transfer factorization, the inverse equations, the two-component echo algebra and the integer field obstruction. [Starting with zero links](NATIVE_ARM.md) gives the same relative operator by a separate sequence of registered transfers.

The combined [meter](RELEASE.md) assigns $J(I-S)/2$ to each bond with its dressed exchange $S$. On the one-lower words its off-diagonal is $-J/2$ between neighbours. The diagonal is $J$ inside the path and $J/2$ at the two ends, plus the measured field. Let $t=J/2$. Subtract $C+J$ and call the resulting frequency $z$.

For $N=2m$ extend the amplitude one step beyond each end by the terminal value. This accounts exactly for both missing bonds. One pair of steps propagates successive amplitudes by the determinant-one matrix

$$
P=\begin{pmatrix}(-M-z)/t&-1\\1&0\end{pmatrix}
  \begin{pmatrix}(M-z)/t&-1\\1&0\end{pmatrix}.
$$

The end condition is $(1,-1)P^m(1,1)^T=0$. Cayley–Hamilton factors this expression into

$$
U_{m-1}\left(\frac{z^2-M^2}{2t^2}-1\right)
\,\frac{z^2+2tz-M^2}{t^2},
$$

where $U_{m-1}(\cos a)=\sin(ma)/\sin a$. The two exceptional lines are $-t\pm\sqrt{t^2+M^2}$. The first lies below every paired line. The second lies between zero and $M$. The remaining $2(m-1)$ lines are

$$
z_{\pm,r}=\pm\sqrt{M^2+J^2\sin^2 q_r},\qquad q_r=\pi r/N,\quad 1\le r<m .
$$

All are distinct for the two gains. The oscillatory factor is fixed by the number of ordered path comparisons and the two boundary conditions. It is the distance in phase from the folded zone edge. No momentum is assigned to the two exceptional lines. Sorted from zero, indices $m+r$ are the upper lines and $m-r$ the lower ones. The paired modes are standing waves built from counterpropagating components. The [packet comparison](CURRENT.md) tests transport independently.

On the periodic continuation of this same interior, the upper line has $z_+(0)=|M|$ and second derivative $J^2/|M|$ with respect to $q$. Its inverse curvature is the band inertia $|M|/J^2$. If the pitch is $a$ and unit exposure lasts $\tau$, the corresponding inertia unit is $\hbar\tau/a^2$. The finite inverse below needs neither assigned metres nor a laboratory energy anchor. It uses the demonstrated dispersion of the specified interior to infer curvature. The two propagation bands belong to the same negative tag. Their midpoint supplies an internal reference even with an unknown common shift.

## Clock protocol and finite-count error

Use a uniform choice of starting site and a coherent register of durations $l=0,\ldots,D-1$, $D=2^{24}$. The first owner keeps the sharp lower parked for $D-1-l$ comparisons. Route it to the chosen site on a fixed-length booking with padding, then release for $l$ comparisons. At the final record interfere the duration register in its Fourier basis. All histories of that trial use the same path to the chosen site, hence the same loading phase. This protocol requires coherent scheduling and retention of no intermediate record identifying the duration. Face evolution continues while parked. The parked arm pays the electric energy of the first position $V_0$.

For an eigenline of relative frequency $f=E-V_0$ the duration dependence is $\exp(-ihlf)$. Summing the Fourier amplitudes gives the probability of bin $k$,

$$
p(k\mid f)=\left(\frac{\sin(\pi d)}{D\sin(\pi d/D)}\right)^2,\qquad
d=k-hDf/(2\pi)
$$

with the continuous value at a removable zero. Averaging the starting-site probabilities gives weight $1/N$ to each eigenvector by normalization. Thus no energy-selective preparation or fitted eigenvector is needed. The [counter simulation](band_clock.py) samples exactly this mixture up to floating arithmetic. Only the bin counts enter the inversion. To sample efficiently, propose the nearest port with probability $1/3$ and each signed displacement $j\ge1$ with probability $1/(3j(j+1))$. Reject outside a single period. For displacement magnitude $j$ the circular distance from the true line is at least $j-1/2$. By the sine chord bound $p\le 1/(4(j-1/2)^2)\le 2/(j(j+1))$. Six times the proposal therefore dominates every bin, including the nearest. The [independent check](test_band_edge.py) uses a direct Fourier transform of every duration in a smaller register.

Take 65,536 independent trials per gain. Select bins with at least 230 hits, in descending count order. Skip any within 32 bins of an earlier selection. Require exactly 66 selections, otherwise abstain. A bin farther than 16 from all lines has probability at most $1/1024$. Writing $p=1/1024$, $q=230/65536$, the chance of any spurious selection across up to eight panels is bounded by

$$
8D\exp[-65536(q\log(q/p)+(1-q)\log((1-q)/(1-p)))] < 3\,10^{-48}.
$$

Every surviving bin then covers a distinct line and every line is covered. This bounds the chance of reporting a false enclosure, including the search over all bins. The absolute row sums for the generator relative to the parked reading put every line inside the central half of the clock. The resulting frequency radius is $32\pi/(hD)<0.000018$. This is a finite-count guarantee for the declared ideal clock. A drift or a timing mark during coherent scheduling would need a separate calibration.

## Predict first, then compare the other 63 readings

Use just $r=1,4,10$ on the upper branch. This is a retrospective test on a specified model. The [inverse](band_edge.py) receives the three readings, their resolution and the length. It gets neither the electric readings nor the gain. Let $u,w$ be the second and third frequencies minus the first. Set $y_r=\sin^2 q_r$, $a=y_4-y_1$, $b=y_{10}-y_1$. With $e$ the first positive frequency relative to the unknown centre and $v=J^2$,

$$
 2eu+u^2=av,\qquad 2ew+w^2=bv .
$$

Thus

$$
e=\frac{aw^2-bu^2}{2(ub-wa)},\quad
v=\frac{uw(w-u)}{ub-wa},\quad
|M|=\sqrt{e^2-vy_1}.
$$

Subtract $e$ from the first reading to recover the centre. Allow twice the frequency error on each difference. On the accepted rectangles $0<u<w$, $ub>wa$ and $e>0$. Both $e$ and $v$ decrease with $u$ and increase with $w$. For $e$ the numerator decreases with $u$ and the positive denominator increases. For $v$ use $v=(2eu+u^2)/a$ at fixed $u$, and $v=w(w-u)/(b-aw/u)$ at fixed $w$. Opposite corners bound the two parameters. Propagate the intervals independently through the remaining equations.

| Gain used in the run | Three readings, rounded | Inferred edge | Inferred band inertia |
| --- | --- | --- | --- |
| 1 | 1.021581, 1.152117, 1.418450 | 0.041428 to 0.041908 | 0.04139 to 0.04194 |
| 1/2 | 0.506314, 0.561727, 0.691205 | 0.041424 to 0.041906 | 0.16541 to 0.16792 |

The forecast covers all 63 unused readings at each gain, including the two exceptional lines. Repeat the same inverse with $y_r=q_r^2$. Both fits then miss all 61 unused paired lines. This rejects the ordinary square-root shell with momentum proportional to pitch phase at this resolution even with a free centre and speed. The lattice relation with $\sin q$ supplies a frequency prediction. Interpreting $\sin q$ as mechanical momentum requires a velocity check.

## Independent station at rest

On the second path the sum of squared electric readings is $(134,113,116,113,116,113,116,113,134)$. The extra 18 at each end contributes exactly $1/2$. This end treatment was designed to compensate the two missing exchange terms at unit gain. The [nine-site reader](band_edge.py) uses the measured cuts and all eight swaps, with no imported moving frequencies.

After subtracting the centre, the exact generator is $M\,\mathrm{diag}((-1)^j)-A/2$, with $A$ the path adjacency. The normalized alternating word $r=(1,0,-1,0,1,0,-1,0,1)/\sqrt5$ has zero current, vanishing neighbour sum and frequency $+M$. On the separate plane spanned by the normalized even and odd parts $u,v$ of $\sin(\pi(j+1)/10)$, the centred generator is real symmetric with trace zero. The plane and $r$ are orthogonal. Neither envelope contains the value of the gap.

Prepare $(r+u)/\sqrt2$. Supply a real quarter turn $Y$ taking $u$ to $v$ and $v$ to $-u$, identity on the complement. The preparation, turn and terminal readout are coherent pulse controls, with free exposure suspended during the pulses. Each operation can be decomposed into two-position rotations and phases on the one-lower words. Adjacent dressed swaps route each selected pair together and back. On the tree the flux is fixed by the destination, so no loop record differentiates histories. These controls are additional to the strict service.

Dwell for $n$ comparisons, turn, dwell for another $n$, then undo the turn. On the real plane conjugating the traceless generator by $Y$ reverses its sign. The two dwells there cancel after removal of the common phase. The $r$ component retains the relative phase $\exp(-2ihnM)$. For amplitudes $a,b$ on $u,r$ the terminal signs have probabilities $|a\pm s b|^2/2$ with $s=1,-i$. Keep every outside outcome. A second calculation compares two copies of $r$ to the determinant of the moving plane and obtains the same hand.

Use 32,768 independent trials for each quadrature at each of 19 delays $1,2,\ldots,2^{18}$ by doubling. Require zero leakage. The simultaneous complex error radius is $2\sqrt{\log(76/0.005)/32768}$ by Hoeffding, giving angular error at most its arcsine. The energy diameter is below 3 by row sums, so twice the first relative phase lies on the principal branch. Three times the angular error is below $\pi$. Choose the turn nearest twice the preceding reading. The last delay gives **0.04166644 to 0.04166684**, rounded out. The count bounds for the two clocks hold together at greater than 99% coverage. Numerical evaluations use ordinary floating point. At half gain with the same treatment of the ends, the probability of a result outside the selected plane and rest word exceeds 0.20 at delay eight. Applying the same inverse there fails.

## What has been weighed?

The [empty-arm work](EMPTY_ARM.md), [interacting reference](INTERACTING.md) and [neutral speed comparison](NEUTRAL_CLOCK.md) distinguish an energy above a spectral centre from an energy above a physical vacuum.

A single charge moves with its own electric writes and has a measurable band inertia. At fixed returns the measured rest frequency relative to the band centre is unchanged by halving the gain, while its inertia rises by a factor of four. The [current](CURRENT.md) and [filled-background comparison](FILLING.md) test the proposed physical interpretation. In the actual one-lower sector other negative-charge lines have lower energy. No exclusion rule in this measurement fills them. A moving tag on the upper branch and a particle above a physical vacuum are distinguishable claims. A calibration that identifies the centre with that vacuum, the same tag's lepton identity and a comparison with an independent physical mass standard are still missing. [Reproduction and scope](README.md#reproduction)
