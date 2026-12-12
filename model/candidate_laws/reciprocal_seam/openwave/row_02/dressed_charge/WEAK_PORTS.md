# Can an undirected release recover the full angular reading?

**On the three faces the original orientation limits recovery to below .735% at every wait in the symmetric release.** Rotating the preparation and the final comparison together raises the upper bound to 78.93% at the same exchange price. This is a limit on the probability of recovery. The dynamics determine how close the experiment comes.

[Port checks and counts](weak_ports.py) · [Independent integer and full word calculations](test_weak_ports.py) · [Steered transfer](WEAK_TRANSFER.md) · [Undriven release](WEAK_CORRIDOR.md) · [Earlier symmetry tests](ORBITAL_PASSAGE.md)

## Which slots are actually open?

Use [the same charged input](WEAK_TRANSFER.md#two-paths-with-equal-stationary-prices) on fresh replicas at footprint 79044661257994 on `20261203-electric-seams-v1/level202-r7904`. The manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The observer index SHA-256 is `3ab5fb46dfc9789fe5cb77fadcd2ad258faf16f4cf510b4e75f7800f4ae9600e`. Check the seven arrays in block 1486. Both owners must certify each slot and its reverse.

| Owner | Row | First inside port and peer | Second inside port and peer | Outside port and peer |
|---|---:|---|---|---|
| R 1553752999 | 48693952 | 0 to 1553752996 port 3 | 8 to 1553752998 port 10 | 2 to 1553752997 port 1 |
| T 1553752644 | 48693597 | 2 to 1553752968 port 1 | 8 to 1553752688 port 10 | 0 to 1553752647 port 3 |

Keep the outside ports closed to exterior exchanges. Allow all thirty internal exchanges at equal gain within each endpoint, total charge prices and arbitrary exterior motion through the indicated slots. The hypothesis on the release is that each step commutes separately with every local slot symmetry fixing all used mouths pointwise. Equal internal exchange sums satisfy it because the permutations preserve the edge set. Fixed mouth swaps and their electric translations satisfy it because the permutations leave those slots alone. A sequence that individually addresses interior edges can fail it even if the integrated gains agree.

## Two measurements before release

R starts with the [lower angular line](WEAK_SPLIT.md) and T a uniform double. Recovery requires the uniform double back at R and the original angular column at T. The field and intermediate owners may finish anywhere.

For each end average the slot permutations fixing its mouths. A coherent uniform control followed by a uniform return measures this orthogonal projection. Read its probability on the selected angular column. At T use a separate calibration bank with a complete [controlled transfer](WEAK_TRANSFER.md) along the first path and vacuum recovery. This supplies T with the same column. The calibration is finished before testing an undirected release on new copies.

Let $P,Q$ be the R and T projections. On the identically oriented unit column $v$, write $r=\|Pv\|^2$, $s=\|Qv\|^2$. The restored blank at R is invariant, so the final test eliminates every contribution from $(I-P)v$ at launch. T starts invariant, so its angular comparison sees only $Qv$. The remaining propagation and final projection are contractions. The **unconditional probability per launch** is at most $rs$, even when some intermediate records are required for success. Dividing by a subsequent selection rate changes the bound.

| U,L,L slots | R even fraction | T even fraction | Upper limit from counts |
|---|---:|---:|---:|
| 4,2,10 | .830383 to .830394 | .008829 to .008841 | .00735 |
| 1,3,8 | .929471 to .929483 | .849150 to .849162 | .78930 |

Each two-port group consists of the identity and one reflection. The invariant space has dimension two on the lower four at either end. The complete angular transfer map therefore has rank at most two. A single port at either end gives dimension zero and forbids recovery entirely. Including the third port leaves only the identity and removes this particular restriction.

The [integer calculation](test_weak_ports.py) uses the unordered pair matrix $h$ for twice the internal generator and the integer angular selector $C$. The lower projector on pairs is $(C+(10I-h)C/\sqrt{10})/60$. Lift both sides by the [weak column map](WEAK_ORBITAL.md) and divide by 66. For a sharp input, divide the group average of the corresponding column entries by its diagonal entry. This yields $r$ or $s$ without choosing eigenvectors.

All sixty proper rotations of the original sharp source give identical local prices and selection probabilities. Two maximize $rs$, with minority first at $(0,2,11)$ or $(1,3,8)$. The second is the port map $(4,11,8,7,1,5,6,2,10,0,3,9)$ in image order. The search compares the exact products in $\mathbb Q(\sqrt{10})$. It optimizes a necessary bound, with no transfer data used.

Even an arbitrary common unit column has $rs\le[(5+\sqrt5)/8]^2$. Indeed, for the two reflections $M,N$ put $U=MN$. On this four the integer calculation gives $U^5=I$ and $I+U+\cdots+U^4=0$. Hence $((M+N)/2)^2=(2I+U+U^{-1})/4$ has norm at most $\cos^2(\pi/5)$. Now use $P+Q=I+(M+N)/2$ and $rs\le(r+s)^2/4$. The common-column requirement matters. Choosing unrelated local charts after the flight would change the comparison.

## Does the charge detector work?

On other copies exchange one fixed port with a vacant neighbour. Keep the neighbour vacancy flag before the exchange, then read the reciprocal three-third change with no angular selection. On the original column R at 0 gives .11314 to .11316 and T at 2 gives .27613 to .27616. The same single mouths forbid recovery of the complete angular reading. A missing angular return alone would give a misleading mobility test.

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_ports --verify-public`. Omit the option for the bundled calculation. Seed 79044661258068 uses simulated banks of $2^{73}$ original starts in $2^{59}$ blocks per setting with the delivery and timing failures retained. At the two occupied neighbours, 1553752998 and 1553752968, the vacancy flags succeed with probabilities $10/12$ and $6/12$. For each accepted count $n$ use radius $\sqrt{\log(8192/.01)/(2n)}+10^{-9}$. The union bound gives simultaneous counting coverage above 99% at the supplied settings.
