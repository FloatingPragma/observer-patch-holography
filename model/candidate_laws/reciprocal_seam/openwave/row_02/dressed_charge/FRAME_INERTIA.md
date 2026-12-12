# Work and impulse on the selected 30-arm frame

**The unsplit stationary preparation gains zero mean energy from an electric kick. Its signed work distribution measures $1/24$.** A second preparation, chosen for maximal mean work at each imposed phase gradient, gives a low-gradient inertia of $5/96$ in clock and pitch units. Using a neutral transfer on the same nine-site aperture converts this to an energy of $1/24$. The departing signal has an energy spread more than 50 times its mean gain at all three weak settings. The results distinguish a preparation response from a freely moving spectral line.

[Electric replay and detectors](frame_inertia.py) · [Parallel writes and spectral tests](test_frame_inertia.py) · [Arm and store registers](frame_arms.py) · [Frame selector](frame_turns.py)

## Move one charge without reading the bearing

Use the 30 disjoint nine-site arms on the connected tree of `20261203-electric-seams-v1`, Level 4, seed 2026120113. The Level 4 manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The journal supplies the strict entrances. The [replica construction](frame_arms.py) supplies shutters, stores, preparations from zero links and coherent operations. Use matched comparisons at the first owners in `support()` with the neutral exposure $h=1/3$. All numerical readings below are forecasts.

One lower occupies a vacancy path in a superposition over the selected bearings. The other 29 lowers stay in their stores. Within an arm label the path $j=0,\ldots,8$, put $X_j=j-4$ and let $A$ be path adjacency. In the mobile space, relative to all thirty parked, every arm gives
$$
H=\tfrac5{24}I+M\Gamma+T,\qquad M=\tfrac1{24},\quad
\Gamma_{jj}=(-1)^j,\quad T=-A/2 .
$$
This uses the simultaneous release at unit gain without the optional load contrast. The starting orbital is $r=(1,0,-1,0,1,0,-1,0,1)/\sqrt5$. Its frequency is $1/4$. The frame label and the orbital are carried by the same occupied stock. Each operation below has equal amplitudes and electric phases across all thirty possible active arms. It therefore preserves any selected frame, including correlations with a reference.

## An additive kick from existing supplies

Take each cut $j,j+1$ in turn. Use a colour on the odd site's branch and an upper on the even site's branch. The [exact routes](frame_inertia.py) select the second branch holder at sites 0 and 1, the first elsewhere. Carry out all thirty transpositions in parallel along their unique paths, retracing every edge except the final one. Undo them. Compare waiting one field step before the transfer with waiting that step between transfer and undo. Each exchange round also has its free field step.

Closing the mobile material gates except for the booked swaps, follow each excursion by the eight consecutive swaps from 0 to 8. This cycles the occupied position by minus one modulo nine. Repeat nine times. Every position experiences every transient history once. The two time choices differ **only on the first repetition**. Use the same baseline choice for the remaining eight. The whole eight-cut program takes 1476 comparisons. The [tests](test_frame_inertia.py) also replay the concurrent histories directly on the connected tree.

For each cut the difference of the two squared-field totals at the wait changes by exactly six between the two sides. The replay includes the 29 inactive arms. Order the alternatives to make the step negative and subtract their midpoint with one control phase calibrated on sharp endpoint trials. No position measurement is made during a pulse. Because each comparison multiplies the field word by $\exp(-i\sum_e F_e^2/108)$, the second alternative adds $-1/36$ or $+1/36$ radians relative to the first. Prepare the time choice with probabilities $1-p,p$ coherently and project it back on the input. The two conditional amplitudes are conjugates. Omitting the midpoint correction can mark the position.

Writing $z=1-p+p\exp(i/36)$, all eight successful projections together give
$$
|z|^{16}\ \text{success probability},\qquad
u_j\longmapsto e^{iqX_j}u_j,\qquad q=2\arg z
$$
up to a common phase. Count all failures separately. Test the gradient on neighbouring superpositions by comparison with the zero-pulse hand. Repetition adds phases exactly. At $p=1$ the direct voltage pulse gives $q=1/18$ without postselection. At $p=1/32$ the accepted kick is 0.001735908 per pitch with success 0.99981315. The small setting comes from coherent timing, with no winding ambiguity. This calibrates a dimensionless impulse conjugate to the position index. A mechanical momentum transferred from a recoiling source would need its own comparison.

## What the stationary line records

Let $W$ be the signed change from the starting frequency when reading a final energy line. On the kicked orbital $e_q=\exp(iqX)r$, $(H-I/4)e_q=T e_q$ lies on odd sites. Hence
$$
\langle W\rangle=0,\qquad
\langle W^2\rangle=\tfrac45\sin^2q,\qquad
\langle W^3\rangle=-2M\langle W^2\rangle.
$$
The initial current also vanishes. The third identity follows because the odd diagonal of $H-I/4$ is $-2M$ and holds for every even-supported input measured against the same frequency. It detects the signed sublattice splitting. No fitted moving profile enters.

For a finite reading use the [duration counter](BAND_EDGE.md#clock-protocol-and-finite-count-error). In each duration branch wait on $r$ for the complementary time, apply the direct kick, then release for the assigned duration. Timing records may not distinguish the alternatives. Clip the signed frequency bin to $[-1,1]$ and call the result $w$. Accept with probability $w^2$, keeping failures in the yield. Average $-w/2$ on the retained trials. The ideal yield is 0.00246660 and the ideal mean is $1/24$.

The full signed spectrum lies inside $[-1,1]$ by the pair formula below. For $D=2^{34}$ durations the Fourier kernel gives at most $1/(4d^2)$ probability at circular bin distance $d>0$. There are at most two bins per unit shell beyond distance one. Thus the mean absolute frequency error is at most $\epsilon=(6\pi/D)[1+(1+\log D)/2]$, including clipping. An alias across the ends of the principal period already has circular frequency error greater than two. The second and third moments change by at most $2\epsilon,3\epsilon$. The ratio bias is at most $4\epsilon/[2(0.00246-2\epsilon)]$. With $2^{28}$ accepted trials the 99% Hoeffding allowance adds $\sqrt{\log(200)/(2\cdot2^{28})}$. Together these give **less than 0.000112**. These are resource estimates for an ideal detector.

## Current and work on a second launch

To probe the current direction, give the four odd sites equal amplitudes $i^j/2$, calling the resulting orbital $o_0$. Supply a coherent rotation from $r$ towards $o_0$ before the same pulse. Let $o_q=\exp(iqX)o_0$. The exact compression to $e_q,o_q$ has diagonal difference $2M$ and real coupling $g=C\sin q$, $C=2/\sqrt5$. Measure the means on $e_q,o_q,(e_q+o_q)/\sqrt2$. Half the first difference gives $M$, and the third mean less the average of the first two gives $g$. Choose $2\theta=\operatorname{atan2}(g,M)$ to maximize mean energy on this span. The angle uses that work calibration. It supplies no independent prediction of the splitting.

On fresh copies with $u=a e_q+b o_q$, $a=\cos\theta,b=\sin\theta$, read the work relative to $r$ and the initial current $i[H,X]$. The latter sums the imaginary coherence on each rightward bond, measurable by the two quadratures of its dressed exchange. In a separate neutral calibration leave every lower parked. Transpose the stored upper through the first store onto a vacant path and use equal even and odd entries at zero gradient. Every hop leaves the field unchanged. Its initial current reads $C$ in pitches per exposure. This is a finite material signal with the same profile normalization.

$$
K=\sqrt{M^2+g^2}-M,\quad v=2ab C\cos q,\quad
\lim_{q\to0}\frac{q^2}{2K}=\lim_{q\to0}\frac qv=\frac M{C^2}=\frac5{96}.
$$

Test a common relativistic reading by comparing $R_K=((Cq)^2-K^2)/(2K)$ with $R_v=C^2q/v-K$. These are mean-level tests with exact calibration.

| Preparation | Gradient | Work | Current | $R_K$ | $R_v$ | Energy spread |
|---|---:|---:|---:|---:|---:|---:|
| One weak kick | 0.001736 | 0.00002892 | 0.033306 | 0.04166671 | 0.04166675 | 0.006584 |
| Two | 0.003472 | 0.00011555 | 0.066474 | 0.04166683 | 0.04166700 | 0.013147 |
| Four | 0.006944 | 0.00046030 | 0.131857 | 0.04166734 | 0.04166802 | 0.026132 |
| Direct voltage | 0.055556 | 0.02316163 | 0.684162 | 0.04172148 | 0.04180025 | 0.149339 |
| One weak, half angle | 0.001736 | 0.00002169 | 0.016656 | 0.05556565 | 0.08335519 | 0.003382 |

For the first three rows $q\le1/144$ by the sine and cosine series in $z$. The excesses over $M$ are respectively
$$
(M+K/2)((q/\sin q)^2-1),\qquad (M+K)(q/(\sin q\cos q)-1).
$$
Both lie between zero and $1.4\cdot10^{-6}$ by $K\le C^2q^2/(2M)$, $\sin q/q\ge1-q^2/6$ and $\cos q\ge1-q^2/2$. This bounds the finite-gradient correction. The counting allowance above applies only to the unsplit work measurement.

## The finite arm resolves the alternatives

The coupling obeys $T e_q=g o_q$ exactly, while $T o_q=g e_q+f$ with $\|f\|^2=1/8-\sin^2q/20$ by summing the three interior and two end amplitudes. The true energy spread on the maximizing launch is $|b|\|f\|$, first order in the gradient. The mean gain is second order.

The exact [sine pairs](LINE_IDENTITY.md) expose this leakage. For $k=1,\ldots,4$, set $d_k=\cos(k\pi/10)$ and $s_k=\sqrt{M^2+d_k^2}$. Let $c_k$ be the overlap of $e_q$ with the normalized even part of $\sin(k\pi(j+1)/10)$. The odd overlap of $o_q$ is $-d_k c_k/g$ by the first coupling identity. Thus the probabilities at $\pm s_k$ about the centre are
$$
\frac{|c_k|^2}{2}\left[a^2+b^2d_k^2/g^2
\ \pm\ \frac{M(a^2-b^2d_k^2/g^2)+2ab d_k^2/g}{s_k}\right].
$$
The remaining probability $a^2|\langle r,e_q\rangle|^2$ is on the original line. It exceeds 0.994 for all three weak settings. The predicted gain is an average over resolved alternatives. No narrow moving energy line at that gain exists on this device. The calculations establish neither an absolute rest comparison against the suppliers nor independent electron spin or family identification.

~~~sh
python -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.frame_inertia
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_frame_inertia.py
~~~
