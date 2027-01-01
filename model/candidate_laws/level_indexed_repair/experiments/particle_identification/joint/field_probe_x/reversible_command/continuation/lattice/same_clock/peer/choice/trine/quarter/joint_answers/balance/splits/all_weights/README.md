# When do the split counts suffice?

**2a · One grant changes the answer.** F counts groups on its own receipts from P. On the [earlier timing runs](../../../../../../../two_returns/orbit/source/DETECTOR.md#how-to-reproduce-the-source), take F's eight split codes and four initial sign arrangements per code. In this replay **always flip the first sign when the code is odd**. This supplied operation agrees with the earlier home preparation. It applies the same toggle to the controls even where the earlier preparation differed. The junction at 1028 on complete Level 4 or 32674306 on either bounded Level 202 mount reads the product on its third receipt.

| Grants to F | Eight codes | Z | L | R | D | M | B | C | N | Squared length |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| One after group $r+67$, eight after 104 | 15621577 | 8 | 32 | 8 | 16 | 20 | 12 | 12 | 20 | 1 |
| All nine after 104 | 15621562 | 16 | 32 | 0 | 16 | 16 | 16 | 16 | 16 | 4/3 |

Here $r$ is F’s unique code 1 in groups 15–18. Entries count positive products per 32. Each row holds on 32 releases with F at 663005 or 1727667. Both pass the [two linear checks](../README.md), $D=0$ and $B=C$ in signed means. Both give certainty at L. The calibrated qubit then requires 8 positives at R. Delaying one grant gives zero.

Across all 288 releases under this sign rule, 160 fail the linear checks, 32 pass those checks but exceed unit length, and 96 pass both. These are exact counts of archive replays. The controller matches source records to existing straight writer trials on separate apparatuses. Transmission between sites and natural selection of this preparation remain open.

## Why these two cases differ

Write $f$ for unsigned split frequencies in order 1, 2, 5, 6, 7. The odd-code flip gives signed frequencies $(-f_1,f_2,-f_5,f_6,-f_7)$ and forces $L=1$. When the two checks hold, the [signed frequency equations](../README.md#why-the-checks-suffice) give

$$
u=(Z,L-R,M-N)=(-2f_7,2-2f_7,4(f_5-f_1)).
$$

The squared Bloch length exceeds one by $[(4f_7-1)^2+16(f_5-f_1)^2]/3$. Equality requires $f_7=1/4$ and $f_5=f_1$. Substitution fixes $8f=(2,1,2,1,2)$.

## A sharp test before choosing the signs

Allow **every** allocation of the two products within each split subject to the linear checks. Set $z=Z$, $p=(L-R)+(M-N)$ and $q=(L-R)-(M-N)$. Reverse all products if needed to make $z\ge0$. The signed frequencies are

$$
8w=(z-q,z+p,z-p,z+q,4z).
$$

The exact constraints are $|w_v|\le f_v$ since the two sign masses are $(f_v\pm w_v)/2$. For $p$ use $(a,b)=(f_5,f_2)$, and for $q$ use $(a,b)=(f_1,f_6)$. Each variable lies in $[z-8a,z+8a]\cap[-z-8b,-z+8b]$. Both intervals are feasible together for

$$
0\le z\le H=\min(2f_7,4(f_5+f_2),4(f_1+f_6)).
$$

The farthest endpoint has magnitude $V_{ab}(z)=\min(8\min(a,b)+z,8\max(a,b)-z)$, positive in sign if $a\le b$ and negative otherwise. Choose the two endpoints independently. The sharp maximum squared length is

$$
\max_{0\le z\le H} \left[z^2+\frac{V_{f_5 f_2}(z)^2+V_{f_1 f_6}(z)^2}{6}\right].
$$

Between the two possible bends the expression is convex. Test only $0,H,4|f_5-f_2|,4|f_1-f_6|$ in range. A maximum above one supplies an explicit violating preparation via the two sign masses. Rational frequencies allow a finite replication with four equally weighted orientations per product. This tests **all** reallocations. A particular preparation can still pass when its counts give no guarantee.

**Eight equally counted codes.** Of 495 possible histograms, 448 guarantee unit length or less, including **all 35 containing all five splits**. That coverage holds on 256 of the 288 releases. It matters that the count is eight. The two histograms $(3,1,1,2,1)/8$ and $(2,1,1,3,1)/8$ each have maximum one. Pool their unsigned counts and reassign the signs. At $(5,2,2,5,2)/16$, signed frequencies $(-5,2,-2,5,0)/16$ give $u=(0,7/4,-3/4)$ of squared length $29/24$. Mixing already valid signed preparations would preserve positivity.

Run `python3 -IBS check.py`. The checker independently intersects triples of constraint planes, realizes each extremum with archived detector products and replays F's comparisons. `bound(f)` returns the exact squared maximum and `witness(f)` returns an attaining $u$.
