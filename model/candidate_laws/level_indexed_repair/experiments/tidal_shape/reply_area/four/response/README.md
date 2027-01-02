# Can the four readers locate the extra payments?

**2a and 2b · Level-indexed repair v0.1.** On the [four-reader path](../README.md), a reference tour predicts how the next tour changes when another reader gets an extra unit at opening. With a known budget up to three, the shift distinguishes every placement. **At four units two different sources give the same later signal.** Their earlier books retain a difference of three payments at each end.

A single cyclic counter explains the shifts. The work distances encode the same arithmetic. This result leaves the final law, proper time, a propagating matter field and gravity open.

In the [live experiment](live/README.md) purchases continue while replies are still in flight. Its [two-contact test](live/ECHO.md) uses complete small spheres to predict when an observer can distinguish two settings in ordinary traffic.

## What the readers compare

Keep the seven working registers, absorbing exits, numbered doors and 5,400 extra units at T. Use both receiving priorities on Level 2 and the two bounded Level 202 placements of the [reference experiment](../PLAN.md). Use both apertures. Call the path U–B–W–D. With D at C this is A–B–C–D. With D at A it is C–B–A–D.

Count A's receipts from P, starting at one. Just before each such entrance the four readers report their last issued door numbers. Save the [reference books](../books.json.gz) at entrances 82 through 136 as a cyclic list of 55 reports. In each changed preparation predict **all four numbers at every entrance 137 through 191** by advancing that list. Use the same entry ordinal on every copy. The first six changes used one terminal exit count per reader. After those runs the [four-point comparison](../../../../../openRSI/switch/GROUND.md) suggested using pair distances for the last two.

| Extra units at opening | Shift with A at U | Shift with A at W |
|---|---:|---:|
| One at A | 1 | 1 |
| One at B | 3 | 21 |
| One at C | 8 | 7 |
| One at D | 21 | 37 |
| Three at B | 9 | 8 |
| One each at A and C | 9 | 8 |
| Three at U, one at W | 11 | 22 |
| One at B, three at D | 11 | 22 |

The [changed books](changes.json.gz) agree on 96 of 96 tours, or 5,280 four-reader comparisons. These are deterministic repeats. The earlier tour gives each reader 55 distinct cyclic shifts of its own word. With that template and the entrance origin, even one reader can distinguish the shifts. Without the origin any phase can look like a different starting point.

At B the first entry distinguishes three units there from one each at A and C. For the last two rows the total cost is identical. Through every tested cut the last row has issued three fewer payments at U and three more at D, with neither middle count changed. The later door numbers alone miss this difference.

## From six work distances to the phase

At each reference entrance follow last doors until a numbered exit. Let $H_{ij}$ count the chains from $i$ to a specified exit at $j$. At either endpoint the two individual exits give equal counts. In path order these are the [work inner products](../../../../../openRSI/switch/GROUND.md) times 55. The column for one D exit is $g=(1,3,8,21)^T$. The measured matrix satisfies $21H=gg^T$ modulo 55, entry by entry.

Write $d_{ij}=H_{ii}+H_{jj}-2H_{ij}$ for 55 times a squared work distance. Compute modulo 55. Since $d_{UB}=29$, division in the next expression is defined.

$$
t_i=\frac{d_{UB}+d_{iU}-d_{iB}}{2d_{UB}}
=\frac{g_i-g_U}{g_B-g_U}.
$$

Now $t_U=0$, $t_B=1$. The middle balance $3g_B=g_U+g_W$ fixes the missing offset $b=t_W-3$. Hence a unit at $i$ advances the A list by

$$
k_i=(t_i+b)/(t_A+b)=g_i/g_A \pmod{55}.
$$

This calculation uses no location for the accounting ground. It uses the supplied path, the middle balance and the period. The path alone already determines the weights. The prediction tests whether the actual releases realize that arithmetic. A larger residue need not mean a stronger force.

## Why the same shift predicts every later door

Take $k=0$ outside the four readers. At each reader add $k_i-k_j$ for paying door $i\to j$. A complete turn adds zero modulo 55 since $3k_i=\sum_{j\sim i} k_j$. The contribution through the most recent door, starting at numbered door zero, is therefore a function of that last door. Sum it across all four readers. Between cleared cuts the internal payments cancel against receipts. Each entrance from P advances the sum by one. For the same entrance count two preparations differ by the weighted sum of their extra units, since the initial hands agree.

The 55 reference quadruples exhaust the possible last doors without a mutual last payment. There are $3^4-3\cdot 3^2+1=55$. A mutual pair would require each payment to be followed by the other at clearance. The [ledger](ledger.py) checks that all four readers have issued before the cuts. The 55 sums run through all residues once. Thus a shift fixes the whole quadruple. The same argument applies even if some units returned to P and later entered again, because A counts those entrances too.

## Which information is missing from the distances?

**At the same work distances and shifts, a measured transition reverses.** Name each payee by its position on U–B–W–D, merging exits into one outside answer. At each middle reader count changes of last payee from its left neighbour to its right between consecutive entrances, minus reverse changes. Include the transition across the end of the tour. The signs survive a change of time origin.

| A’s position | Register numbers A, B, C, D | Net changes at B | At W |
|---|---|---:|---:|
| U | 7, 0, 33, 96 | −5 | 2 |
| U | 3, 0, 5, 12 | 5 | 2 |
| U | 76, 107, 138, 179 | −5 | 2 |
| W | 7, 0, 33, 4 | 6 | −10 |
| W | 3, 0, 5, 10 | −6 | −10 |
| W | 76, 107, 138, 51 | 6 | 10 |

Both receiving priorities repeat each row. Even the two bounded Level 202 placements with A at W differ. The two middle readers each have a left, right and outside door. Once left is fixed, right either follows it or precedes it in cyclic order. At an end both other doors go outside.

The [enumeration](read.py) considers all four choices of the two cyclic orders. For each, label each of the 55 possible last-door quadruples by its sum modulo 55. Reading in ascending order gives exactly the two magnitudes in the table, with a positive sign where right follows left. All four sign pairs occur in this mathematical family. Five of the eight combinations of orders and A positions occur in the archives. Thus at fixed A two bits are necessary and sufficient in that family to specify the named payee cycle up to rotation, given the path and the rule.

This second calculation uses the two signs from the earlier tour and one initial door quadruple to set the origin. It recovers the later payees for all 96 changes without copying the reference waveform. This is a retrospective check. The ordinary books give the door order directly too. The signs distinguish apparatus choices, with no inference of physical handedness.

## Why four is the first ambiguous budget on every longer path

This is a finite result for a path of $n\ge4$ with three doors at every reader and every spare door grounded. Use the full cyclic residue. If the entrance is internal, its weight must be invertible to read the residue as a shift on a single tour.

Number the path from one. Set $D_0=1$, $D_1=3$ and $D_j=3D_{j-1}-D_{j-2}$. The tridiagonal matrix $L$ with diagonal 3 and adjacent entries $-1$ has determinant $D_n$ by expansion at an end. The row with entries $D_{i-1}$ kills every column of $L$ modulo $D_n$. Its first entry is one, so its integer kernel modulo $D_n$ has index $D_n$ and equals $L\mathbb Z^n$. This extends the [path balance](../../../../particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/beat/locate/README.md).

If two different placements of the same budget agree, their difference is $Lz$ with component sum zero. Since all column sums are positive, $z$ has both signs. Sum $Lz$ over the positive sites. Each positive component contributes its sum of entries plus at least two, one at either boundary, counting an absent neighbour as zero. The result is bounded above by the budget. The same holds for $-z$.

With at most three units the only possibility is one $+1$ and one $-1$. Adjacent sites already require four. Otherwise the positive site uses all three units. Any neighbour of the negative site that is not also a neighbour of the positive site would require another. Interchanging the signs forces identical neighbour sets, impossible on a path of length at least four.

Four suffice. Take $z=e_n-e_1$. Then $Lz$ is exactly the difference between the last two purchases in the table. At matching cuts with the same last doors the difference of the full turn counts solves that same invertible system, giving the measured payment differences. The [enumeration](capacity.py) checks lengths 4 through 26. At length four there are 34 residues for 35 placements. At length three the two ends already tie with three units.

## Does a four-site wave explain the signal?

Suppose each site reports a fixed real function of its own last door. Consider an autonomous linear second-order update of four scalar coordinates with constant coefficients, a unique next step, uniform entrance sampling and linear readout. Its state has dimension eight. Any scalar output obeys a recurrence of order at most eight. Subtract the tour mean to allow constant backgrounds. Equivalently an affine system admits a constant extra coordinate.

**Every nonconstant local report needs at least 50 nonzero Fourier bins.** Write the centred report using the indicators of doors zero and one with their means removed. At a root $x$ of order 11 or 55 let $P,Q$ be their uncentred indicator polynomials on the reference tour. The means drop out there. The [integer check](spectrum.py) reduces

$$
P(x)Q(x^{-1})-Q(x)P(x^{-1})
$$

modulo the cyclotomic polynomial of that order, using $x^{-1}=\bar x$. The remainder is nonzero for every reader and reference word. By irreducibility it vanishes at no primitive root of that order. The two coefficients are independent over the reals at each of those $10+40$ frequencies. A recurrence must annihilate each active frequency separately. Two tours suffice to test every cyclic starting position of an eight-step recurrence.

The bound is attained after centring one door indicator at either middle reader. At the ends all four order-five bins also survive. The raw numerical labels 0, 1, 2 have all 55 bins including the mean. These counts do not count species. A nonlinear report of a collective phase, extra memory, nonuniform physical timing or a driven field can evade the exclusion.

## Replay and limits

Run **python -IBS read.py** here. The four settled books give the excess at each reader as total issues less receipts. For $m$ earlier entrances, count that excess and the $m$ inputs to A, add internal receipts from those issue prefixes and iterate until the prefix lengths stop growing. Each iterate counts only necessary payments. The cleared trip realizes the least solution since each actual payment needs funding. Check the incoming prefixes against the matching issue counts. This retrospective reader uses neither grant labels nor a scheduler clock.

Separately the replay checks all seven registers, including the openings, incoming priority, number of units collected and absence of work in progress when P next pays A. Six Level 2 changes overlap at entrance one only. All calibration and test cuts are clear. Run **python -IB acquire.py** with the native dependencies for both traversal orders. The bounded Level 202 placements and Level 2 paths have supplied collectors. No complete-sphere or continuum inference follows.
