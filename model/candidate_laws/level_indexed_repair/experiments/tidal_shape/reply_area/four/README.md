# Eight or nine replies predict two changes of area

**2a and 2b · Level 2 and two bounded Level 202 placements.** A hears back from B eight times in one opening and nine in the other. On the next tour, B and C each check their last numbered payments. They find nine joint exits in the first opening and eight in the second. The three readers’ joint exits stay at three. In the [work geometry](../README.md) these records give a smaller triangular section at exactly the same surveyed volume. The other registered section grows.

## One source, two apertures

Use the [registered openings](PLAN.md). T has 5,400 extra units once. Q and P relay payments to A. Keep A,B,C fixed and put the fourth reader D at either C’s or A’s spare door. All outlets retain their order. A records the entrance of each trip on its own receipt from P. Compare the preceding last doors at A,B,C,D, with issues and receipts matched in local order.

The four readers form a path. A tour returning to the same doors must complete whole turns. In order A,B,C,D or D,A,B,C, their counts $t$ satisfy $Lt=m e_A$, where $m$ is the number of entrances, $L$ has diagonal 3 and adjacent entries −1, and $e_A$ selects A. For 55 entrances the solution is (21,8,3,1) or (8,24,9,3). In each case a component is coprime to 55, so every period is a multiple of 55. A separated trip advances deterministically on at most 81 door quadruples. The cycle therefore has length 55. It visits every admissible quadruple once, since excluding mutual last payments leaves $81-3·9+1=55$. Every door is paid in a cycle. No prepared sampling weights enter.

**Timing control.** The independent replay requires the four readers to have cleared the preceding trip before P issues a new entry. It then matches each tour on the books alone. Visits establish ordering in the replay. The clocks here count receipts. All 12 main records have 300–309 entrances with no overlaps. With the shorter feeder, all six D-at-A records fail this separation check, with 9, 5 or 15 flagged entries per record. The six D-at-C controls pass. The low-funding controls have only three or four entrances.

## Two ways to read the same section

The [prediction](PLAN.md) gave the matrices, counts and changes before acquisition. The following one-reader forecast is a subsequent deduction. Let $k$ be the number of replies from B on A’s first tour, entrances 82–136. This is B’s complete turns, eight or nine. On entrances 137–191 the four readers can check the following counts.

| Last-door comparison | D at C | D at A | Forecast |
|---|---:|---:|---:|
| B and C both use their selected exits | 9 | 8 | $17-k$ |
| A pays P and either B or C pays the other | 11 | 12 | $3+k$ |
| A pays P and B,C both use their selected exits | 3 | 3 | 3 |

Use the first numbered collector exits at B and C. Keeping C’s same numbered outlet across both runs gives the same counts. Follow each reader’s last-door chain to a selected exit. All nine frequencies from A,B,C to the three exits equal the [predicted matrices](PLAN.md) divided by 55, the A,B,C block $G$ of $L^{-1}$. This is a separate readout on the same tours.

In work units take all exits as one auxiliary ground O. With vectors $a,b,c$ from O, $G$ is their Gram matrix. The three joint frequencies above are the squared areas $|b×c|^2$, $|a×(b-c)|^2$ and squared volume $\det G$, respectively. Substitution of either matrix verifies the identities. The O,A,B,C tetrahedron has squared volume $(3/55)/36=1/660$ in both openings.

* Separating A from the other three vertices by the edge midpoints encloses one eighth of the volume. Squared area $|b×c|^2/64$ falls from **9/3520 to 8/3520**.
* Grouping A with O instead encloses half the volume. Squared area $|a×(b-c)|^2/16$ rises from **11/880 to 12/880**.

## Which entropy changed?

A’s counts by B door, spare door and P door change from (13,21,21) to (15,16,24). The mean change of the first reference’s fixed score $-\ln p_i$ is $(2/55)\ln(21/13)=+0.0174390$ nats. The relative entropy of the second distribution against the first is 0.0181878. Subtracting it gives a **finite entropy change of −0.0007487 nats**. Keeping only the yes/no answer “Did A pay B?” instead gives **+0.0391006 nats**.

On the three-door reading each opening saturates the counted stock of 55. Thus the mean log count of exterior completions rises. A single positive conversion from triangular section area to that capacity with the same offset fails even at fixed work volume. The second section has the opposite sign and groups A with an auxiliary ground. Exchanging A and C takes one measured Gram matrix to the other. The unlabelled tetrahedra are congruent. The changes concern the sections selected by these particular observers. The two openings change an active contact. They do not establish a differentiable change on a fixed physical aperture, a proper area calibration, or gravity inferred from motion and light.

[Books](books.json.gz) · [Independent replay](read.py) · [Native acquisition](acquire.py). Run `python3 -IBS read.py` here. With NumPy and the native compiler, `python3 -IB acquire.py` regenerates the archive in memory. Both inlet priorities and both service traversals were checked. Repeated tours and equivalent traversals are dependent.
