# One record and a curvature test without the area scale

**2a.** The same monitored guide can implement the static de Sitter weight as an expected **integer number of disclosed source bits**. The rule uses a trial curvature and one extra independent random number. The [same four primary positions and independent rulers](README.md) suffice. This is a construction the observers can choose. It gives no evidence that a particular curvature is preferred by the records.

**2b.** With a common transverse survey at matched volume, the response at two radii would determine curvature within the static constant-curvature family. It predicts two further ratios without a fitted area conversion. [Exact calculation](curved.py) · [Conditional predictions](curved.json) · [Independent trigonometry and rounding checks](test_curved.py)

## Realizing one disclosure rule for all radii

Fix $y=Hd/2$, $z=\sec^2 y$ with proper contact spacing $d$, in the domain $HR<\pi/2$. At the launching contact on each ruler let $I_j$ denote occupancy on its own appointment $j$ before absorption and $B_j$ a right departure. Take $I_0=1$. The [local register identity](../meanexit/README.md#positive-weights-with-finite-variance) yields
$$
 Q=\frac{\tan y}{y}\sum_{j\ge 0} I_j B_j z^j,\qquad
 \mathbb E Q=\frac{\tan y}{2y}\mathbb E\sum_j I_j z^j
             =\frac{W_H(R,s)}{d}.
$$
Indeed, conditional on arrival, either end has probability one half. The static weight is $W_H=(\cos(Hs)-\cos(HR))/(H\sin(HR))$. Take continuous factors at $H=0$. The unweighted right count is recovered exactly.

Draw one independent $U$ uniformly on $[0,1)$ and retain $N=\lfloor Q+U\rfloor$ positions. For $Q=m+p$ with integer $m$ and $0\le p<1$, the extra bit is disclosed with probability $p$, so $\mathbb E(N\mid Q)=Q$. One common threshold preserves ordering across nested cuts. It can be realized by successive fair monitored outcomes on a separate prepared pair. For any finite set of trials with computable thresholds, the comparisons stop almost surely since equality has probability zero. In a finite apparatus with a fixed integer cap, the expectation error also includes the discarded tail. The finite second moment of the local count bounds $\mathbb E[(N-K)_+]$ by $\mathbb E[N^2]/K$ for cap $K>0$. [The floating-point illustration](curved.py) of the floor operation is separate from the exact moment proof.

Generate the primary position and continuation to the largest required count as in the [flat proof](README.md#one-monitored-source-for-all-cuts). Condition also on $U$. The same entropy sum and both slopes follow, now with expected lengths $W_H/d$. A change in the choice of $H$ changes the assignment of the recorded bits to the observed region. The physical rule for assigning those bits is still to be proved.

## Independent geometric prediction

Keep the centre at AC or BD. Let $D_m$ be the signed fixed-volume area derivative per transfer at radius $md$, with AC–BD separation $2d$. With a common, nonzero area conversion and the preceding physical identification, for $m\ge 2$
$$
 |D_m|=\frac{b[1-\cos(2Hd)]}{Hd\,\sin(mHd)},\qquad
 q=D_3/D_2=\frac{\sin(2Hd)}{\sin(3Hd)}
   =\frac{2c}{4c^2-1},\qquad c=\cos(Hd).
$$
At radius two the farther site is on the zero-weight rim. This needs the midpoint support model, or the corresponding limit with controlled smearing. If the excitation is extended the weighted moments must be recomputed. For $0\le 3Hd<\pi/2$ the ratio increases strictly with $Hd$, from $2/3$ to the limiting $\sqrt3/2$. Thus
$$
 c=\frac{1+\sqrt{1+4q^2}}{4q}.
$$
Ratios outside this range reject the identification on this family. Zero or unresolved derivatives cannot be divided. Test the undivided relation $D_3-qD_2$ with absolute errors bounded by $e_3+|q|e_2$ instead. The middle cut gives a separate null at both radii. For $P_m=D_2/D_m$ one has $P_{m+1}=2cP_m-P_{m-1}$ as long as all those radii remain in the static patch.

| Relative area responses | Flat limit | Supplied trial $\cos(Hd)=24/25$ |
|---|---:|---:|
| $D_3/D_2$ | $2/3$ | $1200/1679$ |
| $D_4/D_2$ | $1/2$ | $625/1054$ |
| $D_5/D_2$ | $2/5$ | $750000/1379041$ |

The two longer contrasts use centre AC, where the guide extends to both ends. With $\tan y=1/7$ the clock factor is $50/49$. Computing the two guide clocks by their registered appointment orders gives exactly the trigonometric values of $HW$ on **330** interior cut and launch combinations using rational arithmetic. The last two responses were withheld from the inversion of the first ratio. These checks reuse the supplied curvature in the generated clocks. The table tests the calculation and specifies an independent area experiment. It does **not** estimate $H$ from the archive. The [optical control](../meanexit/README.md#a-drift-control-and-a-radial-clock-test-on-the-guarded-opening) and [transverse ambiguity](AREA.md) remain applicable.
