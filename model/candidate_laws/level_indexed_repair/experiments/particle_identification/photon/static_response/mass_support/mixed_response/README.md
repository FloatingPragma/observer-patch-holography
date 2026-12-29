# The signed circulation predicted by two work receivers

**Moving one exterior collector gives opposite signed readings at the same source.** From the original six receiver books we predicted +3/136 units of circulation per grant when collector 2 could return a payment and −3/136 when collector 4 could return one. Both predictions hold on Level 202. Leaving every collector passive, or moving only collector 0, gives zero at that source. [Predictions](PLAN.md) · [New bilateral books](moved.json.gz) · [Receipt reader](read.py)

### 2a and 2b · What was signed and what was counted?

Launch one grant at station $s$, let it clear, and repeat until the prepared doors have completed their cycle. Use each actual payment's receiver coefficient from the [independent signed-stock calibration](../../../../charge/README.md). At the six stations in ring order these are $q=(0,-1,0,1,0,-1)$. Add each clockwise payment's signed reading and subtract each counterclockwise payment's reading. This defines the integer circulation $Y_s$ per launch in the specified lift. Local signed inventories are conserved modulo three. No elapsed-time or energy unit enters the comparison.

Let $G_{js}$ be outward payments made by station $j$ per launch at $s$, confirmed at the attached exterior observer. Each complete door cycle spends equally on its three payees. Consequently
$$
Y_s=\sum_j(q_{j+1}-q_{j-1})G_{js}=2(G_{2s}-G_{4s}).
$$
The reader checks this equality against each separately counted direction on every bond. For two equal-dose differences of source exposures, take $v_1=(0,1,1,0,-1,-1)$ and $v_2=(0,1,-1,0,1,-1)$. Their overlaps with the measured signed coefficients in this equation are $+4$ and $-4$. The corresponding normalized gains are $1/x$ at both spatial modes on each mounting.

| Boundary | Ring eigenvalues $x_1,x_2$ | Measured circulation $Y(v_1),Y(v_2)$ |
| --- | --- | --- |
| First exterior catches | $2,4$ | $2,-1$ |
| First exterior can forward | $5/3,11/3$ | $12/5,-12/11$ |

With a [common nonnegative static mass spectrum](../README.md), these gains select zero mass-squared support in the coupled channel. This particular signed measurement is completely determined by two ordinary receivers. Its agreement provides no independent measurement of a transverse propagating mode.

### A held change of the mounting

Allow just collector $m$ to return work. Its measured loss changes from 1 to 2/3. The measured near-boundary inverse predicts the new circulation
$$
Y'_s=Y_s+\frac{Y_m G_{ms}}{3-G_{mm}}.
$$
The twelve source cycles on the two new mountings agree with all twelve predictions, including both signs at source 0. Two physical collars return identical records. [Base mounting and loss calibration](../../README.md) · [New acquisition](acquire.py)

### Which source reverses the comparison?

Driving the work ports with the exposure difference $2(e_2-e_4)$ and reading either $v_i$ at the exterior reproduces the table entries in reverse. A [genuinely circulating signed preparation](../one_grant/solenoidal/README.md) answers a different experimental question. Its two four-release groups give a signed difference of +1 on every bond at equal net work, while every exterior catch total agrees. The change in total two-way traffic, in bond order, is $(-2,2,2,-2,-2,2)$. Thus these signed preparations have zero reverse signal at both exterior contrasts. Treating that preparation and the circulation meter as conjugate ports of a single reciprocal transfer would predict a nonzero signal. Their differing door histories supply an observable distinction between the two experiments.

Run `python3 -IBS read.py` for the comparison and `python3 -IB acquire.py` to reproduce the two moved-collector books.
