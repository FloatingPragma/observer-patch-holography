# What variation would the clocks require?

**2a and 2b · OW-26 and OW-27 · bounded opening 1486.** On command zero at $X=312$ and $728$, 40 can measure a ratio on its own clock without synchronization. Compare the time to get a reply on 31 successive exchanges. The proposed square-root periods require a longest round trip **over 38.58 times** the shortest. This prediction allows arbitrary relay waits. The books establish the order of the readings. The durations still need an independent calibration.

[Native records](fronts.json.gz) · [Route identification](LATENCY.md) · [Exact checks](pilots.py) · [Fixed direct flights](PILOTS.md)

## The same 31 exchanges

Use the [common past](../PAST_93.md) of A = 19 and B = 40, one priority at a time, in the first lap. Start at B[1]. On the other book find the **first receipt whose mark covers that number**, possibly with a later version. Repeat in alternate directions. The B indices are

```math
1,3,7,9,13,15,\ldots,85,87,91,93 .
```

The intervening A indices are $2,5,\ldots,92$. Thus the measured order is $B_i\prec A_i\prec B_{i+1}$ for $0\le i\le30$, using subscripts for **positions on this chain**. An acknowledgement includes waiting up to the receipt. No direct light signal is assumed.

As in the [pulse test](PILOTS.md#what-was-compared), require identical local elapsed readings on identical histories through receipt 93, strictly increasing clocks and stationary conversion within each trial. In B units the same A interval takes q times as long at 312 as at 728. For fixed station gains and square-root periods, $q=15/11$.

Let $t_i$ be the duration from $B_i$ to $B_{i+1}$ on B and $T_{ij}=\sum_{k=i}^j t_k$. At 312, $T_{ij}$ contains the interval from $A_i$ to $A_j$. At 728 that interval contains $T_{i+1,j-1}$. Therefore $T_{ij}\gt q T_{i+1,j-1}$ for $j\ge i+2$. Start with the central seven trips and enlarge 11 times. Then

```math
2\max t_i\ \ge t_0+t_{30}>(q-1)T_{1,29}>7(q-1)q^{11}\min t_i .
```

A calibrated upper ratio of 38, for instance, would rule out the joint assumptions.

## Keep all the order information when comparing the 16 identical intakes

Here use precisely the [31 outward transmissions](LATENCY.md#which-messages) of the route experiment. Start at $40[1+3j]$ and arrive at $19[2+3j]$, $0\le j\le30$. A start can be **later** than the first acknowledgement of the preceding transmission. Only the 16 even j have the stated matching payer groups at all sending stations. Permit unbounded variation on the other 15. They still supply order.

In 19's units let $d_j^-,d_j^+$ be the positive outward durations at 312 and 728. Let $m_\pm$ be their minima **only on even j**. Let C be the larger of the two longest-to-shortest ratios on those same 16. Then

```math
C>\frac{K}{\sqrt q}>52.284,\qquad K=q+(q-1)(q^2+q^4+\cdots+q^{14})=\frac{q^{16}+q}{q+1}.
```

To prove this, put $D_j=q d_j^- -d_j^+$. For successive arrivals with gap b, $D_j-D_{j-1}=(q-1)b$ and $b\gt \max(d_j^-,d_j^+)$ because the preceding arrival precedes the new start in both trials. Thus

```math
D_j>D_{j-1}/q+(q-1)d_j^-, \qquad D_j>qD_{j-1}+(q-1)d_j^+ .
```

Apply the first inequality up to j = 14, the second from 16 through 30. Keep the minima only on the even steps and use the endpoint bounds. This gives

```math
q^{14}D_{14}>K m_- - C m_+,\qquad q C m_->q^{15}D_{15}+K m_+ .
```

At step 15 use $q D_{15}\gt \max(D_{14},q^2D_{14})\ge\sqrt q D_{14}$, valid for either sign. Combining gives $(C\sqrt q-K)(\sqrt q m_-+m_+)\gt 0$.

**Sharpness with only those 31 start and arrival comparisons.** Let $m_-=1$ and $m_+=\sqrt q$. Start with $D_0=q-K$. For step j from 1 through 30 take floors $(l,h)=(1,\sqrt q)$ on even j and $(0,0)$ on odd j. Choose

```math
D_j=\max\lbrace D_{j-1}/q+(q-1)l,\ qD_{j-1}+(q-1)h\rbrace +\delta .
```

At $\delta=0$ the first branch reaches zero at 14, both give zero at 15 and the second then reaches $(K-1)\sqrt q$ at 30. Indeed, going backwards from zero at 14 the preceding values are nonpositive, at most $-q(q-1)$ before each even step. This selects the first branch since $\sqrt q\le q$. Positive values thereafter select the second branch. These are limiting dates.

For positive $\delta$, put $d_j^-=\max(l,(D_j+h)/q)$ and $d_j^+=q d_j^- -D_j$. If either vanishes on an odd step, increase the first by a small positive amount and the second by q times that amount. Both can stay strictly below $b=(D_j-D_{j-1})/(q-1)$ by the strict recurrence. Start with $(d_0^-,d_0^+)=(1,K)$. With the smaller conversion set to one, the gap between starts is $b-d_j^-+d_{j-1}^-\gt 0$ and gives the required gap in the other trial too. In the limit the even-step maxima are $K/\sqrt q$ and K, with minima 1 and $\sqrt q$. Thus the bound is an infimum on this reduced comparison. Additional receipts may restrict it further.

## The time available for flight and a consequence for a release

Return to the 62 legs of the first acknowledgements. Write u and v for their lengths in B units at 312 and 728. The B gaps and A gaps imply

```math
u_{2i}+u_{2i+1}=v_{2i}+v_{2i+1}=t_i,\quad u_{2i+1}+u_{2i+2}=q(v_{2i+1}+v_{2i+2}),
```

where the second equality of intervals applies through i = 29. Let a be the mean of the two directional lower bounds on u legs and b the corresponding mean for v. These bounds are positive and may differ. Write $T=\sum t_i$ and $S=q+\cdots+q^{15}$. Then

```math
T\ge 2\max(a,b)+2(a+b)S.
```

**Proof.** Average each vector with its reversal. The interval equalities and T are preserved, with the $t_i$ also averaged. Now all u legs are at least a, all v legs at least b. Put $d_i=v_{2i}-u_{2i}=u_{2i+1}-v_{2i+1}$. Symmetry gives $d_{15}=0$ and

```math
d_i-d_{i+1}=(q-1)(v_{2i+1}+v_{2i+2})\ge(q-1)(b+a+d_{i+1}).
```

Thus $d_i\ge(q^{15-i}-1)(a+b)$ for $i\le15$. Use $t_i\ge a+b+d_i$ on the left, its reflection on the right and $t_{15}\ge2\max(a,b)$ in the middle.

Taking the actual directional minima as floors also gives a spread test. If every direction has longest-to-shortest leg ratio at most $C_u$ in the first trial and $C_v$ in the second, the averaged legs are at most $C_u a,C_v b$. Since $u_1\ge a+d_0$ and $v_0\ge b+d_0$, **each trial** has some direction with ratio above $q^{15}\gt 104.82$. At least one trial has ratio at least $2q^{15}-1\gt 208.65$. On this chain alone the joint bound is sharp. Put $a=b=1$, $d_i=2(q^{15-i}-1)$, take pairs $u=(1,1+d_i)$ and $v=(1+d_i,1)$ through the centre and reflect the legs.

**Physical implication.** Under the [static band and no-shortcut assumptions](RELEASE.md#what-must-be-true-of-the-records), at each setting every traversal costs at least $F_{40}J$ on B and T fits in $F_{40}D$. Substitute these floors for a and b respectively. At **both** settings

```math
D/J\ge 2+2S>780.71 .
```

In the [release comparison](RELEASE.md), with fixed radii, common vacuum parameter, the same freely released probe protocol and $\gamma=3/8$ for $n=1$, the absolute change in initial inward acceleration of local proper range times the larger-mass trial's proper duration at the selected endpoint exceeds $(780.71)(3/8)\log(15/11)\gt 90.80$. This strengthens the earlier 66.4 prediction. The geometry, free release and clock assignments remain hypotheses.

## What if direct pulses vary in time?

A long registration wait need not mean a long flight. Add the [immediate launch and latest delivered number](PILOTS.md) hypotheses but permit variable travel times and reordering. Use the largest delivered ordinal. Take a and b from **pulse travel** minima in each direction. A covering pulse, even if later than the requested number, still guarantees those lower bounds on the acknowledgement legs.

Let $W_u,W_v$ be sums of the two directional maximum flight times. Both stations lack the other's first pulse at their own first receipt. At receipt 93 their marks are 91 and 92, so again each lacks the other's pulse 93. At both cuts the signed separation lies strictly between minus one directional maximum and the other. If the interval between A[1] and A[93] is Z in the second comparison, then

```math
|qZ-T|<W_u,\qquad |Z-T|<W_v.
```

Let C be the worst maximum-to-minimum **flight** ratio within a single direction and trial. Then $(q-1)T\lt W_u+q W_v\le2C(a+q b)$. Consequently

```math
C>(q-1)\frac{\max(a,b)+(a+b)S}{a+q b} \ge (q-1)(1+S)/q=q^{15}-1/q>104.09 .
```

The second inequality follows by replacing the maximum with b and using $(q-1)S\gt 1$. This particular test requires that even an out-of-order arrival is available immediately. Dropped pulses or a delay between arrival and recording would change what the last two inequalities measure.

The [replay](pilots.py) checks the cuts, constants, chain equality example and a rational 31-launch comparison approaching the 16-intake limit. [The route replay](latency.py) independently checks the payer groups. None measures an optical flight time.
