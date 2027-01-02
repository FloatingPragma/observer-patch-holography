# When can the receipt dial run freely?

**2a and 2b · OW-26/27 · bounded Level 202 opening 1486.** On thirteen repeated grants, a price per receipt plus a price per unit of the incoming mark respects every required order precisely above a computable threshold in the range below. If a freely evolving **three-dimensional** clock must also give the native sector readings at 19, the price ratio must be rational with numerator divisible by three. The first two reduced pairs are **16 and 15** and **19 and 18**. The [20 and 19 or 79 and 77 proposals](CONTRAST_SWITCH.md) both pass the order test here and both fail this extra three-level test.

The [reference dial](../../../SPEC.md#observer-notebooks-and-agreement) advances on receipt. It needs no such free evolution to work. An autonomous clock with more levels or an external drive can evade this exclusion. For another opening see [the intake dial](../../switch/transit/intake/dial/README.md).

[Native records](six_cuts.json.gz) · [Exact replay](free_sector.py) · [Earlier price test](MARK_PRICES.md) · [A different grant that excludes all these additive prices](OPPOSITE_CUTS.md)

## What the orders permit

Use all thirteen rows of [the six purchases](SIX_CUTS.md), with no resets after first clearance. Keep command, shift and route zero, thresholds 113 and 118, both priorities separately. Count receipts i at 19 and j at 40. Subtract 122 from the opposite count delivered at 19 to get $f_i$ and 121 from the opposite count delivered at 40 to get $g_j$. Let L and R be the respective counts per purchase on the row.

For receipt price p and mark price q assume $0\le c=q/p\lt 1$, common to both stations and all rows. Permit arbitrary origins. Match the stationary periods $A=L+cR$ and $B=R+cL$ in units of the local receipt price, as in [the earlier comparison](MARK_PRICES.md). Express the two dates in one comparison by

```math
T_i=B(i+c f_i),\qquad U_j=A(j+c g_j)+w .
```

The offset w may be chosen separately on each row. Preserve every positive delivered count since the opening and the last-to-first order across each clearance. The readings enter as strict inequalities. No service step sets a date.

**Necessity.** Row 10 gives 260 to 8 and 780 to 23. Here $L=192,R=432$. The first clearance after purchase one puts $U_{432}\lt T_{193}$. Receipt 2380 at 40 carries 1124 from 19 relative to the opening, so $T_{1124}\lt U_{2380}$. The marks on 19 at 193 and 1124 are 430 and 2374, and $g_{432}=191$. Subtracting forces

```math
(1948+933c)(192+432c)>(931+1944c)(432+192c).
```

The difference is $48P(c)$ for $P(c)=621c^2+44c-587$. Its positive root r lies strictly between 0.937457974 and 0.937457975. Hence $c\gt r$.

**Sufficiency.** Set w to $2193-612c-1815c^2$ on row 10, $14400(c-1)$ on row 12 and zero elsewhere. Each required cross-station separation is a polynomial $a+bc+dc^2$. On the interval from r to one its degree-two Bernstein coefficients are

```math
a+br+dr^2,\qquad a+b(1+r)/2+dr,\qquad a+b+d .
```

The [replay](free_sector.py) checks the first coefficient is nonnegative and the other two positive. It substitutes $621r^2=587-44r$ and bounds the remaining linear expressions using the root interval. The Bernstein weights $(1-t)^2,2t(1-t),t^2$ with $t=(c-r)/(1-r)$ prove strict separation throughout the required range. Local dates increase. The [remaining postings](TRANSFER_EIGHT.md) admit dates by the endpoint order test because marks propagate by maxima and the clearance orders are included.

## Six receipts at 19 decide the three-level condition

Take the [first seven grants](SEVEN_PLAN.md). At 19 the first six adjusted marks are $-1,-1,1,1,1,4$. On separate copies stop a three-dimensional clock at these receipts. Ask a fixed measurement for the receipt count modulo three up to a fixed starting sector. Require certain answers on one undisturbed orbit $U(t)=\exp(-iHt/\hbar)$, with the proposed **local proper intervals** and no signal to the detector about the arrival. This is an additional hypothesis about an independent copy.

Three certain different answers require three orthogonal supports. In three dimensions each is a single ray. From receipts 3 to 4 to 5 both gaps cost p. Thus $U(p)$ cycles the three rays, since its action on two leaves only the third possible image. The gap 2 to 3 costs $p+2q$ and the gap 5 to 6 costs $p+3q$. Both carry the same ray to the same next ray. Hence $U(q)$ preserves the starting ray. It commutes with $U(p)$, so it acts by the same scalar on all three.

The eigenphases of a cyclic shift with arbitrary phase factors are equally spaced by thirds of a turn, by cubing the shift and using its zero trace. For any eigenvalue difference $\Delta E$ this gives

```math
\Delta E\,p/(2\pi\hbar)=k/3,\qquad 3\nmid k,\qquad k c/3\in\mathbb Z .
```

Thus $c=m/n$ in lowest terms with $3\mid m$. Conversely, for every such fraction take three equally spaced energies with spacing $2\pi\hbar n/(3p)$. In a Fourier basis one step of p advances by n sectors and q acts by a common phase. Since n is invertible modulo three, orient the labels to give one sector per receipt. The reading then works for **every integer mark change** on all rows after a common initialization at receipt one in the appropriate local sector. The construction is an effective instrument supplied for the comparison.

An important control is to omit the first two receipts at 19 on the seven. The later advances are multiples of three, as are all the advances between receipts at 40 on these rows. For a reduced fraction with $3\nmid n$ the same construction then works even if m is indivisible by three. The early change of **two** at 19 carries information the later records lack.

## A minimum width and a distinguishing test

Since n divides every k, the three energies span at least $4\pi\hbar n/(3p)$. The construction attains this. With $r\lt c\lt 1$ the smallest denominator is 16, attained at $15/16$. The next is 19, at $18/19$. Hence the occupied width times p in units of $\hbar$ must be at least **$64\pi/3$**. Minimizing width is a comparison criterion, with no claim that the repair law minimizes it.

At minimum width for each ratio, the two spacings coincide. A sector has equal energy probabilities because the cyclic unitary sends it to orthogonal sectors. A fresh copy stopped halfway through a p gap returns to the starting sector with probability

```math
[1+2\cos(\pi n/3)]^2/9 .
```

This gives zero for 16 and $4/9$ for 19 with the supplied quantum readout. Without a width assumption the [fraction of receipt 7](CONTRAST_SWITCH.md#one-local-timing-measurement-gives-both-predictions) on row 4 at 40 is respectively $16/77$ and $19/92$. Either test needs independent timing. The records establish the order interval and the sector sequence. They provide no free three-level evolution, half-gap stop or measurement of width.

Run **python3 -IBS free_sector.py** to check the dates, root, sector inputs and first two fractions.
