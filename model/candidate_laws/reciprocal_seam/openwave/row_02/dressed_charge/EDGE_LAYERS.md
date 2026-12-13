# Can disjoint exchanges preserve the small charging frequency?

On the [45-site guide](CHARGED_EDGE.md), a layer of disjoint exchanges followed by one complete electric step gives a resolvable shift above the parked charge. Matching the total exchange exposure over two comparisons gives **0.00088849 to 0.00088850 radians per comparison**. Halving that exposure reverses the sign. Both schedules exclude the $3.93\times10^{-23}$ line of the joint generator.

[Two schedules](edge_layers.py) · [Checks](test_edge_layers.py) · [All bonds before the field](EDGE_SPLIT.md)

## Two readings at observer 2661

Use the same strict 2661–2663 launch, cuts, parked reference at 2685 and early versus late transfer on replicas of Level 4, seed 2026120113 of `20261203-electric-seams-v1`. Manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archive establishes the contacts and the strict service. The exchange rotations and receiver counts are supplied experiments.

One period takes two matched comparisons on 2661's clock. Pair positions $(0,1),(2,3),\ldots$ on the first, $(1,2),(3,4),\ldots$ on the second. Let $L_r$ be the Laplacian on matching $r=e,o$. For each lower position the diagonal $V$ records the sum of squared electric readings minus that sum in storage, divided by three. Each comparison gives the [exchange](RELEASE.md) and then [c4](../../../SPEC.md), including the unpaired site,
$$
U=D S_o D S_e,\qquad D=e^{-iV/36},\qquad S_r=e^{-iJL_r/6}.
$$
Each active swap carries the signed electric change on its own cut. There is no added phase linear in the field. At $J=2$ each bond receives twice the unit exposure once per period. At $J=1$ the gain on an open bond matches the joint release and the bond opens half as often. Exchanging the order of the matchings preserves the spectrum by cyclic permutation.

The [receiver](edge_clock.py) scans zero and powers of two in **periods**. Add eight independent waits uniform from 0 to 63 periods, keeping both signs in both quadratures. The mean score is
$\langle 0|U^n(64^{-1}\sum_{a=0}^{63}U^a)^8|0\rangle$.
Every unwanted phase $2\theta$ satisfies $0.044<\theta<\pi/2$ by the bound below. Its wait factor has magnitude at most $(23/64)^8<(73/4096)^2$. Thus the same leakage allowance applies. Use $2^{22}$ trials per quadrature with seed $26612680+J$, the same simultaneous 99% count allowance and first resolved excursion. Divide the inferred phase by two.

| Gain | Last delay in periods | Simulated interval per comparison, rounded out | Independent spectral bound |
|---:|---:|---:|---:|
| 1 | 64 | $(-0.015236,-0.014154)$ | $(-0.01473727,-0.01473726)$ |
| 2 | 1024 | $(0.00087879,0.00089753)$ | $(0.00088849,0.00088850)$ |

## Full booked swaps

Replace the supplied rotations by full [booked swaps](../../../SPEC.md) on the same matchings. The period sends the sharp lower through a single cycle on $N=4m+1$ addresses, up the even positions then down the odd ones. The first sharp return is after $N$ periods. Each layer has visited every position once, so the control score is exactly $\exp[-2i(8m-2)/36]$ from $\operatorname{tr}V=8m-2$. Every phase per comparison has form $((8m-2)/36+k\pi)/N$ for integer $k$. Its absolute value exceeds 0.0014 on all sixteen lengths. Only $k=0,-1$ can minimize the magnitude, and $3.141<\pi<3.142$ suffices for the bound.

### Any repeating order of full swaps and holds

Keep the same single lower on the guide, supports and parked reference fixed. Allow any fixed sequence of full swaps on the guide and holds, with one complete c4 exposure per comparison and no other phases. Every period is a permutation with phases. If it takes $h\le2\times10^9$ comparisons, an orbit of $p\le65$ positions closes after $M=ph\le1.3\times10^{11}$. Its accumulated electric angle is $n/36$ for an integer $|n|\le4M$. Every per-comparison angle inferred from that period, including every frequency lift, has the form
$$
\theta=(n-72\pi k)/(36M),\qquad k\in\mathbb Z .
$$
**The only such angle with $|\theta|\le\epsilon=4.2\times10^{-23}$ is zero.** Indeed $|k|\le M/56$. The coprime integers $a=574608215261$, $b=2540326050$ satisfy $|72\pi b-a|<2\times10^{-10}$. Hence
$$
|bn-ak|\le M(36b\epsilon+2\times10^{-10}/56)<1.
$$
The integer vanishes. Since $|k|<b$, both $k$ and $n$ vanish. The [rational check](test_edge_layers.py) brackets $\pi=16\arctan(1/5)-4\arctan(1/239)$ by the alternating sums with 20 and 21 terms. This identity follows by tangent doubling and subtraction in the first quadrant. The exclusion concerns a single charging line against the fixed store. It imposes no bound on beat frequencies between two moving references, adaptive controls or coherent partial swaps.

## Counting lines without a small-angle approximation

Put $W_r=D^{1/2}S_rD^{1/2}=e^{-i\Phi_r}$. Each $\|W_r-I\|\le 2/3+4/36<1$ and $U$ is similar to $W_oW_e$. Thus every principal period angle $2\theta$ lies strictly between $-\pi$ and $\pi$, and $|\Phi_r|<\pi I/2$ in spectral magnitude. For such $\theta$ the equation $e^{i\theta}W_ex=e^{-i\theta}W_o^\dagger x$ is equivalent to singularity of
$$
K(\theta)=\tan((\Phi_e-\theta I)/2)+\tan((\Phi_o-\theta I)/2).
$$
Add $x$ to both sides to obtain the common Cayley vector. Each sum operator is invertible, so the two differences determine $x$ in reverse as well. The matrix decreases strictly. At the entrance the odd block is scalar. The nonzero off-diagonals of the tridiagonal matrix force a nonzero entrance component for each null vector, hence for $x$.

On a pair with diagonal readings $a,b$, put $g=J/6$, $c=\cos g$, $\alpha=g+(a+b)/72-\theta$ and $\delta=(a-b)/72$. Direct inversion of $I+e^{i\theta}W_r$ gives the contribution
$$
\frac1{\cos\alpha+c\cos\delta}
\begin{pmatrix}
\sin\alpha+c\sin\delta & -\sin g\\
-\sin g & \sin\alpha-c\sin\delta
\end{pmatrix}.
$$
An unpaired position contributes $\tan((a/36-\theta)/2)$.

At the tested points $|\theta|\le0.044$ and $|a|,|b|\le4$. Sine and cosine to degree 14 have error below $10^{-12}$ since all arguments have magnitude below one. Each pair numerator and denominator has error below $4\times10^{-12}$, denominator above one and exact numerator at most two in magnitude. The unpaired cosine exceeds $0.99$. Rounding each resulting entry to the nearest $10^{-11}$ gives error below $2\times10^{-11}$ per block entry. At most four such errors enter one row. The rounded matrix shifted by $\pm10^{-9}I$ brackets the exact matrix.

After scaling by $10^{11}$, count sign changes of the leading minors using integer arithmetic on both bounds. For every $m=1,\ldots,16$ both counts are zero and one at the ends of $(-0.015,-0.0145)$ for gain one and $(0.00088,0.0014)$ for gain two. Both counts are one at $0.044$. The table uses tighter endpoints for $m=11$. Strict decrease proves the claimed crossings. Independent matrix exponentials and geometric sums on the Schur modes check the counter scores.

## A local pulse that would preserve the scale

The positive decomposition in [the joint release](CHARGED_EDGE.md) gives bond blocks
$Q_t=\left(\begin{smallmatrix}t&-6\\-6&36/t\end{smallmatrix}\right)$.
Sum the even and odd blocks separately to give $A_e,A_o$, including the last-site projector in $A_e$. Their sum is $X=V+6(L_e+L_o)$. Consider the different pulse pair $e^{-iA_o/18}e^{-iA_e/18}$. At gain two its simultaneous electric diagonals would have to be $2A_r-12L_r$. They average to $V$ and differ between comparisons.

For this pair the same Cayley proof has $\Phi_r=A_r/18$. At zero,
$X/36\preceq K(0)\preceq1.064X/36$.
Indeed $0\le u\le15/36$ gives $1\le\tan u/u\le1.064$ by monotonicity and the endpoint bound $(1-u^2/6+u^4/120)/(1-u^2/2)$. Up to $\theta=0.01$ the derivative is between $-1.2I$ and $-I$ by $\cos u\ge1-u^2/2$. Thus for joint first phase $g_0<0.001$ the first phase per comparison lies between $5g_0/6$ and $1.064g_0$. Even this control misses the [clock benchmark](FRAME_REFERENCE.md#a-physical-clock-test) on all sixteen lengths. At 45 sites its upper bound is $4.179\times10^{-23}$.

A sharp detector can distinguish the pulses after one period. Launch at even $i$ and ask whether the lower finishes to its right. The odd matching cannot cross that cut. The ordinary partial exchange gives $\sin^2(J/6)$ at every even bond. A full booked swap gives one. The proposed pulse with trace $T=t+36/t$ instead gives $(12\sin(T/36)/T)^2$. At positions 2 and 4 on the 45-site guide these probabilities are 0.106365 and 0.104828. They differ because $\sin u/u$ decreases on this interval. Arbitrary diagonal phases around the swaps preserve the probabilities. No single gain realizes both. Extra controlled rotations or simultaneous diagonal drives would require their own calibration.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -O -W error -m "$pkg.edge_layers"
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_edge_layers.py
~~~
