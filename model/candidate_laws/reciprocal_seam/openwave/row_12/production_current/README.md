# Can three groups' charges be predicted before delivery?

**Yes, on the tested source.** Observer 37 sends its output into a vacant receiver on a fresh copy. Observers 0, 4 and 9 compare exchanges of their weak outputs. These weak readings predict $+2e/3$ for a group with an upper stock and $-e/3$ for a group with a lower stock. The three separated receivers agree. The combined reading is $+e$ or zero. A single calibration covers every tested orientation when the observers keep the records of reversing the preparation.

That calibration requires a specific inventory. An extra colour stock changes which coefficient passes the same vacancy test. The registered electric rule supplies the pulses used to establish the calibration. This leaves the independent selection question of [OW-12](../../solutions/row_12.md) open.

[Initial design](DESIGN.md) · [Probe and vacancy question](RECIPROCITY.md) · [Unequal-colour and reversal controls](COLOUR.md) · [Deliveries](readings.json) · [Vacancy comparisons](vacancies.json) · [Finite implications](Vacancies.lean)

## What the observers compare

The geometry comes from the complete Level 1 component of release `20261203-electric-seams-v1`. Its verified manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. All 80 owners compare both faces of the 105 enrolled seams. The preparation is commissioned on this graph. The calculation enumerates the native Collider kernel's signed terms. It models the specified coherent comparison on those terms. There is no sampling or estimate of elapsed time. Each observer orders its own home reading, contacts and returns, and matches a contact to the other end by the booked path and order. [Electric update and reference](../../../SPEC.md#electric-seams) · [Kernel reader](../../../particles/standard_model/quark_flavour/columns.mjs)

* Prepare the [signed six-tip comparison](../../row_13/recovered_constituents/README.md). It has 48 equally weighted words with signs. Compare idle with a full exchange of two tips on one tree, returning all intermediate stocks and retaining the electric shifts. Of the fifteen possible pairs, exactly (3,16), (7,8) and (6,11) have odd probability one. The others give one half. Copying the initial word leaves identical sharp electric readings but lowers the maximum odd probability to one half. Each detected pair has one common neighbour, respectively 0, 4 or 9. This defines the three regions before the weak readout.
* On (0,4) and (9,37) start with a double on one side and a vacancy on the other. Retain all four initial orientations. Each strict service produces one upper and one lower stock. Keep both signs and all collar records. In the [weak-only predictor](formation.mjs) the unit $e$ is the magnitude of a returned upper–lower swap, three raw units. No colour column enters that predictor.
* The [delivery test](measure.py) sends the nine stocks by whole exchanges, with the face step held, to (40,43,56), (44,47,48) and (49,46,51). The receiving pattern maximizes the minimum graph distance from the original ten owners over 80 matching addressings, breaking ties by owner order. This distance is six enrolled edges. The recipients measure the change of each outward boundary sum and its inverse. Sending the groups in all six orders gives the same final stocks and electric records. This tests transfer under booking. Free propagation and confinement require additional evidence.

## Why the outside probe matters

On matched copies let $d_{ij}$ be the signed change into group $j$ on swapping only centres $i,j$. This gives 9,216 contrasts over the three unordered pairs. All six tips are returned on each comparison. With $T$ the assigned total, the unique additive regional values satisfying $a_i-a_j=d_{ij}$ are

$$
a_i=\frac{T+\sum_j d_{ij}}{3}.
$$

The differences alone allow any common offset. The total alone leaves two independent differences. Even with both comparisons one must establish what the total describes. In particular an initial charge of the aperture shifts all three predictions equally.

At first the observers used the exterior **change** $T_{\rm pulse}$ as the total. For a vacant initial probe the forecast agrees with all 9,216 delivery histories. With a double initially at 37, each prediction is too low by $e/3$ in all 9,216 histories. Every individual opening change at formation is an integer in units of $e$. After removal the three locally vacant groups retain nonzero changes with total zero or $-e$. These outcomes are visible in the [original ledger](readings.json), including all nonzero final seam readings for each distinct case.

On separate copies send the probe to the initially vacant spare 69 before and after the two services and invert each exchange. The weak probe has recorded charges $p_{\rm in},p_{\rm out}$ relative to that vacancy. The measured pulse is $p_{\rm in}-p_{\rm out}$. If the whole component has a shared vacancy zero and every other site outside the nine is vacant, $T=-p_{\rm out}$. This identifies the missing term $-p_{\rm in}$. For example, with upper, lower, upper at the three centres and the lower at 37, reversing the initial probe changes the exterior pulse from $+e$ to zero. The total remains $+e$ and the correct assignments are $(2,-1,2)e/3$.

The [second replay](vacancies.py) checks all 3,072 alternatives for a fixed delivery order in each protocol below, including all 48 colour words and the sixteen signed strict terms for each of the four orientations. It compares the transported stocks, corrected opening cuts, all 105 delivery link changes against the original receipt and the probe forecast. The earlier six-order equality then extends this forecast to every delivery order.

## One common zero on a complete component

Each owner $v$ uses a local vacancy reading. Initially vacant owners take the home reading. The others take a reading after delivery and transfer of the probe into 69. Write $b_v$ for the sum of outgoing readings at that event. No common event or common clock is needed.

Seek a fixed set of offsets $z_{vw}=-z_{wv}$ such that the corrected sum $D(E-z)$ vanishes at every recorded vacancy. Here $D$ denotes the sum at each owner with signs facing outward. If a vacancy is observed more than once the sums there must agree. Under that condition such offsets exist **if and only if** $\sum_v b_v=0$ on each complete connected component.

1. Necessity follows by cancelling each pair of opposite offsets.
2. Choose a root on each component. Send $b_v$ along a path from $v$ to the root by adding opposite offsets at the ends of each path edge. Intermediate contributions cancel. The root receives the required sum by the balance condition. [Lean proof of both directions](Vacancies.lean)
3. The [seam update](../../row_01/seam_field/SeamField.lean) preserves $DE-\rho$, where $\rho$ is the material reading relative to a vacancy. The signed change at a service equals the change of each owner's reading. A source-free face step has zero divergence. Hence $DE-\rho=b$ throughout that same history. Subtracting any solution gives $D(E-z)=\rho$ at every recorded stage. Summing over any region cancels its interior edges. For the otherwise empty component, every cut keeping the three groups together reads a whole number of units, including cuts that also enclose the probe. Cuts through groups or between them can be fractional. Nothing here rules out a booked separation.

The calculation verifies both a tree solution and an exact gradient solution from the reduced graph Laplacian. Their difference has zero divergence. The gradient is orthogonal to any divergence-free difference and minimizes squared norm. A calibration of divergence does not fix the actual cycle readings or a unique field energy. Adding $e/6$ to the 0-to-4 reference with its opposite at 4 changes the vacancy vector and preserves the corrected prediction.

**Two ways to reverse the preparation give different records.** With independent counter resets each of the four orientations needs a different vacancy vector. With real booked swaps from the same doubles at 0 and 9, keeping the initial reversal pulses, the first vector works on every copy. In units of $e$ that vector has $+1$ at 0 and 9, $-1/3$ at each of the six tips and zero elsewhere. The [receipt](vacancies.json) gives its nonzero tree offsets.

## What fixes the third on this source

Allow arbitrary additive colour coefficients $x,y,z$ on the three letters. Keep the vacancy, upper, lower and double transfers at $0,0,-e,-e$. On the common sharp starting reference, an exchange of tips with unequal charges leaves a distinct field record on the returned path. Every unequal letter pair occurs with positive weight in each detected pair. The exchanged word has the opposite sign and can interfere fully only where the electric shifts vanish. Thus certainty of the odd result forces $x=y=z=c$ on this preparation. This argument requires a common, initially unmarked reference for the interfering colour words.

Each signed word contains two copies of each colour letter. With two doubles and no remaining source the vacancy sums give

$$
\sum_v b_v=2e-2(x+y+z).
$$

Combining the two tests forces $3c=e$ in this additive class. A single fixed calibration across the words is also sensitive to unequal colour responses. The [controls](vacancies.json) change the electric coupling while keeping the material words, weak columns and booked routes fixed. Each comparison uses 768 terms across the four orientations, the two weak outputs of each service and all colour words. The other collar choices give the same shifts.

| Colour coefficients in units of $e$ | Additional stock | Vacancy sum in units of $e$ | Odd probability on each pair | All three forecasts match |
| --- | --- | ---: | ---: | ---: |
| Each 0 | None | 2 | 1 | 0/768 |
| Each 1/6 | None | 1 | 1 | 0/768 |
| Each 2/3 | None | −2 | 1 | 0/768 |
| Each 1 | None | −4 | 1 | 0/768 |
| 0, 1/3, 2/3 | None | 0 | 1/2 | 0/768 |
| 1/6, 1/6, 2/3 | None | 0 | 2/3 | 0/768 |
| Each 1/3 | One colour | −1/3 | 1 | 768/768 |
| Each 2/7 | One colour | 0 | 1 | 0/768 |

The unequal balanced controls require 48 and 12 different vacancy vectors at a fixed home orientation. In the extra-stock controls owner 1 holds another colour through the test, then transfers it to 2 for the vacancy comparison. Omitting even one vacancy equation lets the missing owner absorb the entire residual. The code constructs such a solution with owner 2 omitted. The separate forecast success with a seventh stock at the deployed coupling shows why delivery agreement by itself cannot certify neutrality. At coupling $2e/7$ the complete source passes both the odd and zero tests, but the extra stock belongs in any reconstruction of the total around the nine sites.

**Scope.** This design uses the known target and a supplied six-tip, two-double source. The common-zero test uses the registered electric shifts, and the chosen inventory is essential. The [released component inventories](../closed_components/README.md) do not generally satisfy this absolute calibration. Neither reciprocity of changes alone nor the odd comparisons alone select the colour coupling. Independent selection of the source and its absolute reference remains open. The calculation establishes a conditional charge assignment and exact tests on that source. It gives no selection among same-charge flavours or free binding result.

## Replay

Set `ARCHIVE` to the release's `observations` directory as in the [run guide](../../../RUNS.md#local-data-and-collider). The default Collider checkout is a sibling of this repository. Pass `--ldc PATH` to override it. From the repository root run

```sh
row=model.candidate_laws.reciprocal_seam.openwave.row_12.production_current
.venv/bin/python -B -m "$row.measure" --archive "$ARCHIVE"
.venv/bin/python -B -m "$row.vacancies" --archive "$ARCHIVE"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_12/production_current/Vacancies.lean)
```

Both replays check the existing receipts by default. The exact enumerations do not assign error bars to a future finite sample.
