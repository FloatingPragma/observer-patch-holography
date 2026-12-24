# A boundary comparison and two tests of its interpretation

[Geometry and small balls](README.md) · [Local measurements and finite arithmetic](ruler.py) · [Coefficient proof](lean/Ruler.lean)

**2a and 2b.** On the signed pentagon take four consecutive homes, for example 4, 0, 1, 2. Let $a,b,c$ be the indicators of repairs on the three successive links. The outer homes compare the first and confirmed sign on their own sides, correcting direction. Their agreement is $B=1[a=c]$. The inner homes have counts $X=3+a+b$ and $Y=3+b+c$. Each inner home can predict $B$ from the first two reciprocal words on the common side. After division by three these are $x=\sigma X$, $y=-\sigma Y$ up to exchange. Thus

$$
C=(x+y)^2/2=(a-c)^2/2=(1-B)/2,\qquad
D=(x-y)^2/2,\qquad C+D=X^2+Y^2.
$$

The ten cyclic comparisons on the two openings agree with the outer signs and with counts recovered independently from later means. For the window centred on 4–0 the two counts are $(3,3)$ on 321 and $(5,4)$ on 881. The two backgrounds thus exercise both outcomes. All sixty directed lanes also give the receiver's count independently on each opening. For normalized incoming lane $z$ at a home with count $X$,

$$
27(X+z_8)=24(z_2+z_6)-26 z_4 .
$$

To see this, let $J$ copy the launch vector onto the three lanes per home and $T$ be normalized propagation. Opposite signs give $T^2J=J+2TJA/3$, with $A$ the signed mean transport. Multiplying by further powers of $T$ gives the two-step recurrence on each band of $-A^2$. The polynomial $(u^2-14u/9+1)(u^2+2u/3+1)$ therefore annihilates every even subsequence. Its constant term gives the formula. The sixth incoming last digit has the same parity as the receiver's count since the unnormalized step modulo two only swaps opposite lanes.

## Exact ceiling on this detector

Assume independent fair opening signs, conditional on any fixed non-parent signs. The parent side at each processed face has yet to enter an earlier decision. Its sign is in one-to-one correspondence with the next reversal bit given earlier decisions and the non-parent signs. Thus the eleven bits are fair and independent for the [issued settlement](../issued/opening.py). The two archived seeds illustrate the detector, without establishing a preparation distribution.

Use natural logarithms. At this reference, $X$ and $Y$ each have two preimages exactly at four among four local choices. Their pair has two exactly at $(4,4)$ among eight choices. Writing $Q_X=1[X=4]$, $Q_Y=1[Y=4]$ gives $Q_X Q_Y-(Q_X+Q_Y)/2=(B-1)/2$. For any reweighting take the conditional entropy average $S=H(X,Y)-(H(X)+H(Y))/2$. Cross entropy at the reference minus divergence yields

$$
S+\tfrac12\ln(2)\,\mathbb E B
=\tfrac32\ln(2)-\left[D_{XY}-\tfrac12(D_X+D_Y)\right].
$$

Here $D$ with subscripts denotes divergence from the corresponding reference distribution. The bracket is the average of two conditional divergences. It is nonnegative and zero at the reference. Every smooth two-sided variation there satisfies $dS/\ln 2=d\mathbb E C$. This is an entropy identity on a fixed detector. To use $B$ as area requires independent evidence for a fixed **proper** volume and the area calibration.

Reweight two selected bits by adding $t$ to each equal pair probability and subtracting $t$ from each unequal one for $|t|<1/4$, leaving other bits independent and fair. The respective slopes of $(\mathbb E C,\mathbb E D,S/\ln2)$ are $(-1,1,-1)$ for $a,c$ and $(0,2,0)$ for $a,b$. Thus in the class of linear combinations of these powers only $C$ matches both slopes, apart from constants. These are analytic variations. They are not extra experiments.

## Two failure controls

* **One shared area for opposite regions.** On an open segment of $m$ count sites of degree two in the reversal graph, any sum other than one fixes its two incident bits and hence all $m+1$ bits. Only an all-four count vector leaves two alternating strings. For the full joint count entropy of 0–1, the $a,c$ tilt gives slope $-\ln2$. The three remaining pentagon counts have an ambiguous string only if four successive bits beginning at $c$ and ending at $a$ alternate. This event has probability $1/8$ and score $-4$. The other components are independent of the tilt. Thus the complementary joint count entropy has slope $+\ln2/2$. If both regions were fixed-volume variations with one common area and gain, one residual would have magnitude at least $3\ln2/4$. This exclusion uses joint entropies. The hypotheses of small-ball stationarity need not apply to both sides.
* **Two radii.** At fixed $q=P(B=1)$, vary the four probabilities $p_i$ of $(a,b)$ on agreement, with disagreement uniform. The per-attempt Fisher form is $q\sum_i dp_i^2/p_i$ with determinant $q^3/\prod p_i$ on the first three coordinates. Its [round patch](README.md#where-an-oph-gravity-premise-could-close) has radius $L\sqrt q$ by convention. Surveying disagreement gives $L\sqrt{1-q}$ and the opposite sign of the area response through the same uniform preparations. Even selecting agreement, keeping this same $S$ at every angular radius requires $\eta L^2=\ln2/(8\pi\Phi(\chi))$. This cannot hold at two radii. Indeed $(2\sin^2\chi\,\Phi'(\chi))'=8\sin^4\chi$ and the expression in parentheses vanishes at zero. The needed ratio of entropy slopes at $\pi/8$ and $\pi/12$ is about 5.02, while this unchanged detector gives one. The code checks the derivative and the conformal kernel integral symbolically, then compares a separate matched-volume solver with numerical quadrature at nine settings. A physical regional measurement with that radius dependence is open.
