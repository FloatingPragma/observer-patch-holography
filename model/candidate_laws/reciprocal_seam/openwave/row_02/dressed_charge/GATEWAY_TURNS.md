# Can the weighed charge give a spin signal?

**Two patterns of one negative lower give the slow spin probabilities under programmed exchanges.** The same detector also sees the lower spread from eight ports to sixteen. The apparatus can make this signal from position alone. In fact no turn that just moves sharp positions and adds phases can act as this spin doublet anywhere in the tuned stationary line.

[Calculation](gateway_turns.py) · [Independent representation and field checks](test_gateway_turns.py) · [Weighing](GATEWAY_PAIR.md) · [Thirty-position comparison](frame_turns.py)

## What the two observers do

Use the [five A and H addresses, mouths and openings](GATEWAY_PAIR.md#two-observers-instead-of-one) on replicas of `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Hold the faces and use the same all-upper backing, sharp birth reading, outside guards and tuned contacts at $J_A=1$. The observers agree on four antipodal pairs in each cell. Number the forming axis 0 and order the three axes away from all mouths by their smaller port numbers. Write $e_i$ for amplitude $1/2$ at both ends of axis $i$ in both cells, zero elsewhere, with the corresponding electric write included.

Every normalized combination with coefficient sum zero has the same energy 3 in neutral exchange units. The internal Laplacian gives 6, the forming entries agree and the remaining mouths are quiet. Each chamber carries probability $1/2$. In particular the retained word is $(3e_0-e_1-e_2-e_3)/\sqrt{12}$. The observers select the odd result of simultaneously exchanging axes 0 and 1 in both chambers. This gives
$$
u=(e_0-e_1)/\sqrt2,\qquad v=(e_2-e_3)/\sqrt2
$$
as the selected pattern and its distinct comparison pattern. The conditional selection rate is $2/3$, hence $1/8$ from a sharp input including capture. The untreated coherent birth still has [zero capture](GATEWAY_PAIR.md#does-the-untreated-strict-birth-feed-the-line).

Between two axes each end has one neighbour on the other axis. Use both disjoint edges per cell. For each bank below $P$ is the sum of the odd projectors on its edges. There is only one lower, so comparing the parallel swap word with holding measures this projector without learning the edge.

| Bank | Axes exchanged in each cell | Restriction in order $u,v$ |
|---|---|---|
| $Z_+$ | 01 | $(I+Z)/2$ |
| $Z_-$ | 23 | $(I-Z)/2$ |
| $X_+$ | 03 and 12 | $(I+X)/2$ |
| $X_-$ | 02 and 13 | $(I-X)/2$ |

Here $Z$ is diagonal with entries $1,-1$ and $X$ interchanges the patterns. A contact of integrated strength $s$ gives $I+(\exp(-is)-1)P$. Use $s=\pm t/2$ modulo $2\pi$ on the two banks of one letter to obtain $R_j(t)=\exp(-itj/2)$. Each bank preserves the plane throughout its exposure. Park the weighing contacts during the pulses and restore them for comparison. Their original energy, the charge and the chamber probabilities stay fixed. The pulses require a controller.

## An independent target and a control

Use the [signed chart table](frame_turns.py) and the two generators chosen here, 112 and 2. Implement the first by $R_Z(\pi)$ and the second by
$$
R_Z(a)R_X(\pi/5)R_Z(a),\qquad a=\arctan(1/\varphi)-\pi,\qquad \varphi=(1+\sqrt5)/2.
$$
The second matrix has diagonal $-\varphi/2\pm i/2$ and both off-diagonal entries $-i\sin(\pi/10)$. Breadth-first composition gives all 120 signed turns in at most ten letters. On the two patterns the test compares each product with the earlier thirty-position representation projected from its north and south bearings. It checks all 14,400 products on each aperture. No extra charged position or internal spin register enters the pulse calculation.

* After one or two applications of chart 2 to $u$, the $Z_-$ frequencies are $(3-\sqrt5)/8$ and $1/4$. The ratio $(3+\sqrt5)/2$ is the slow value. The weak analyzer would give $(3-\sqrt5)/2$.
* Compare the two orders of 32 and 86 with a coherent control and equal arm phases. The minus frequency is one. Routing the transverse pulse through the diagonal bank instead gives zero. Halving every pulse contact strength at fixed exposures, keeping edges and symmetries, gives 0.99135.
* On fresh copies after one turn, read the occupied port. Initially eight ports can answer. Afterwards eight have probability $(3-\sqrt5)/64$ each and the other eight active ports share the remainder. Any phase-decorated port permutation leaves at most eight occupied.

These are simulated counters with seed 79044661258000 and $2^{26}$ accepted repetitions per setting, retaining both rejection totals. The [capture bound](GATEWAY_PAIR.md#capture-and-release) leaves an amplitude error below $10^{-14}$ even after the second selection. Use $\sqrt{\log(320/0.01)/(2\cdot2^{26})}+10^{-10}$ for simultaneous 99% counting coverage of at most 160 bins with a numerical allowance. The five ratio intervals lie inside 2.606 to 2.631. Every aperture resolves sixteen occupied bins, each above 0.0116. The half-strength intervals lie between 0.991 and 0.992.

## Could another plane carry the physical turns?

In the entire energy-3 eigenspace with the four exits quiet, the sharp position rows give just seven distinct nonzero functionals. The [exact rank check](test_gateway_turns.py) finds five dimensions. Equivalently use even amplitudes, four active axes per cell, one sum constraint per cell and equality at the forming axis. Restricting to any two-dimensional plane gives at most seven nonzero rays of rank-one position effects.

If all signed turns acted on such a plane by permutations of sharp positions with phases, they would permute those rays. A qubit ray is a point on the Bloch sphere. The slow doublet acts there by sixty proper rotations. The stabilizer of any point consists of rotations about one axis, hence is cyclic. The orders in the table are 1, 2, 3 and 5, so every orbit contains at least twelve points. Seven cannot suffice. This excludes that action on this fixed line and aperture. It leaves open a physical turn that mixes positions, changes the aperture or involves other records.

The [active field correction](GATEWAY_PAIR.md#what-happens-when-the-field-advances) still works for both patterns together. Match corresponding axes and signs in the 84 swaps. The field only records which chamber received the write. On either flag the spatial correction factors from the logical coefficients, even for an untouched entangled reference. Copying an individual occupied port would invalidate this argument.

The turns establish a controllable record on the weighed object. To identify intrinsic spin one still needs the relation to rotations established by observers with independent bearings. The energy remains relative to an occupied reference, and the three charged families remain tied.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.gateway_turns"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_gateway_turns.py
~~~
