# The original X as a third displacement ruler

An independent retained-material return comparison rejects both archived
orbital rulers on the same near and intermediate ports. Keeping the
transfer operation and switching to the archived order gives a different
range on both measured targets. That setting agrees with the clear
orbital ruler at this precision. The two ranges therefore cannot establish
a schedule-independent displacement on this X route.

## Record the target before the first return

Use the original charge at row 6,396,870, port 8, in the 10M
Mamenas–Visser run. The archive check reproduces 1,488 posting bits and
240 terminal bits. The earlier independently sampled clear and marked
orbital rulers are pinned by their receipt.
[Orbital records](../x_orbital_rulers/receipt.json)

At each supplied retained contact, the moved branch places the original
mark on the opposite port and writes the signed link. It has probability
one half when an offered contact touches the mark, including both parity
outputs. The ordered orbital turn acts locally. Ordinary unreplaced
postings preserve the marked address. The first-return read compares
whether X reached each of ports 9, 10 and 11 after leaving home and before
first returning. It retains all eight possible receiver masks, including
no visits. This third ruler uses those visit frequencies alone.
[Marked contact calibration](../shared_gauge_link/) ·
[Earlier first-passage instrument](../../../../row_20/return_rod/README.md)

Under uniform seam offers the next move is uniform among the five
neighbors. The clock for this comparison skips waits. The exact
absorbing equations with home and each receiver held fixed give visit
probabilities 6/11, 3/7 and 2/5. Their reciprocals define the material
return ruler, up to a common factor. The finite first-passage identity
identifies that ruler with effective resistance on this uniform
comparison. The new Lean file checks the actual port equations and
normalized ratios.
[Finite first-passage identity](../../../../../../../../Lean/Screen/DiscreteCoulombGreen.lean) ·
[Port equations](ReturnRuler.lean)

Each station propagates 16,777,216 simulated markers through recorded
counts of the local transitions and retains the first-return masks.
A separate cohort uses the same retained transfer on the native
alternating forward and reverse booking order, starting with the first
sweep. It retains all idle offers until the mark leaves home.
All markers eventually return in the run. Set the 8–9 reading to one
in each bank. The simultaneous 99% intervals across the two stations are

- **8–10:** 1.26866–1.27628 with uniform offers and 1.70048–1.71166 with
  the alternating booking order.
- **8–11:** 1.35891–1.36720 with uniform offers and 1.74270–1.75336 with
  the alternating booking order.

The earlier clear and marked 8–10 intervals are 1.30696–2.00967 and
0.41750–0.86906, respectively. Both are disjoint from the uniform
material interval. At both longer targets the alternating-order intervals
lie inside the prior clear intervals and above the marked intervals.
Combining the new and prior count families gives at least 98%
conservative coverage. A physical displacement standard would require
independent evidence for transferring the read across the two schedules.

## Compare work on matched tagged returns

Rebook the archived local turns on two supplied four-contact paths.
Both 8→9→1→9→8 and 8→9→5→1→8 return the original X to port 8 after four
moves and visit only port 9 among the monitored receivers. Both complete
on exactly 1/16 of starts. Separate clear and marked rung sums are
preserved at each contact, with zero local rung work on both paths.

On the retrace every signed link increment is refunded. On the other
path four links retain a circulation with zero Gauss boundary. With the
same initial Coulomb field the static electric increment is zero for
the retrace and two for the loop in the supplied field units. These
increments are compared on the same tagged returns. The shortened
record of target mask, moved steps, arrival tag and local rung work
cannot determine the field increment. Lean checks the two exact signed
outcomes. A balancing external or carrier term would require an
independent common energy ledger. The native free X impulse and
motion-dependent energy remain open for the mass-shell test.
[Finite record implication](ReturnRuler.lean) ·
[Physical mass-shell premise](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean)

## Replay

From the RER root, verify the [receipt](receipt.json) in place.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.x_return_ruler
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search/x_return_ruler/ReturnRuler.lean)
```
