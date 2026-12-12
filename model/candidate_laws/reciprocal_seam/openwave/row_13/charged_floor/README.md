# What does it cost to disconnect the positive preparation?

**0.600238532606** is the least mean field work for a disconnected set of nine preserving the measured pair products, with the compensating probe anywhere else on this complete Level 1 sphere. The connected preparation at its electric minimum costs 0.593015593348. The [actual released preparation](../uniform_release/README.md) includes residual radiation and costs 0.593015690972. All three numbers are rounded in the same work unit.

[Design](DESIGN.md) · [Census](readings.json) · [Exact calculation](measure.py) · [Neutral counterpart](../neutral_floor/README.md) · [Independent audit](../uniform_release/AUDIT.md)

## From a reading to a threshold

Each owner adds its outward electric readings in raw thirds. Peers compare opposite signs. For every pair of marked sites the two observers multiply their readings on the same trial and average across copies. Their products have means −1/3 within a triple, zero across triples and −1 with the external probe. The [signed source and detector](../uniform_source/README.md) establish these numbers on the connected placement. The algebra in the census checks them a second way on the 81 equally weighted assignments. The nine have net +3 and the external probe −3. Other owners read zero.

Write $D$ for the outward incidence matrix, $G$ for the inverse of $DD^\top$ grounded at observer zero, and $R_{ij}=G_{ii}+G_{jj}-2G_{ij}$. For any balanced sharp readings $q$, the field $D^\top Gq$ realizes them with the least squared norm. Every residual is perpendicular to this gradient. The face term and residual have nonnegative joint work by [completion of the square](../gradient_release/audit.md). The same lower bound applies above a common transverse vacuum. Thus the least mean work at a placement is
$$
\frac{\mathbb E(q^\top Gq)}{18}
=-\frac1{18}\sum_{i<j}R_{ij}\mathbb E(q_iq_j).
$$
At fixed probe $p$ this is the sum over triples $T$ of
$$
\frac{1}{54}\left(\sum_{i<j\in T} R_{ij}+3\sum_{i\in T}R_{ip}\right).
$$
No distance or connectedness constraint is imposed inside a triple. The nine are disconnected if the enrolled graph they induce has more than one component. The probe cannot serve as an internal bridge.

## Why the search is exhaustive

There are $80\binom{79}{3}\binom{76}{3}\binom{73}{3}/6$ placements. The code starts from an actual disconnected witness. It rounds each resistance **down** at scale ten million. In units of 54 times that scale, each site's contribution is at least three times its distance to the probe plus half its two smallest distances to distinct non-probe partners. These lower bounds can reuse partners and so can only underestimate the optimum.

For every probe, discard it only if the nine smallest such contributions already exceed the witness. For every possible triple add the six lowest bounds on unoccupied sites. For every surviving pair add the three lowest remaining bounds. The first twelve entries of the ordered site list suffice in both cases since at most six sites have been used. Sort the triples by price so that each subsequent one costs at least the current one. Equal prices retain distinct triples. Every surviving disjoint choice of three is checked in exact rational arithmetic against the unrounded inverse on all 81 assignments. The receipt lists the lower bounds and the numbers examined at every probe. The independent audit uses a different inverse and enumeration.

## Scope and control

The floor is for placements with the stated products **conditional on that placement**. The distribution over placements may be arbitrary. The result includes loss of phase and arbitrary relaxation of the fields at fixed products. If an observer first reads which region carries the lower label, the other observers can choose different new positions for each reading. Even changing just one site and freshly preparing the least-work fields gives a disconnected mean lower by 0.03866226. This gives a competing endpoint. The measurement, controller and intervening moves have separate costs.

Run from RER with the release observations directory in the environment.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.row_13.charged_floor.measure --archive "$OBSERVATIONS"
