# Where does the added charge go?

**Two different receivers pick it up in their averages.** Compare a double with a vacancy at 1446750974, leaving every other opening, consent and service order alone. After three changed repairs both load differences have left the sender. Each receiver sees one extra load and a mean charge difference of −e/2. The charge difference summed over the whole path is always −e. Every single-trial sum over a subset of that path is an integer in units of e.

[Design and selection](DESIGN.md) · [Archived comparisons](archive.json) · [Changed openings](openings.json) · [Terminal reports](panels.json) · [Results](result.json) · [Proof](PROOF.md) · [Lean lemmas](Pair.lean)

## What the receivers can reconstruct

Use the radius 7,904 comparison of release `20261203-electric-seams-v1`, Level 202, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive provides one launch, including the signed first transfer. The alternative launches and exact repeated-opening distributions are simulated. Observers compare their own completed contacts. There is no booked exchange or field calendar. No claim is made that observer 0 receives the messages.

Here the four offsets share prefix 1446750. Positions below follow the recovered chain, which can grow at either end.

| Next differing service | Local contact numbers, in the order shown | Where the two units now differ |
| --- | --- | --- |
| Before opening | — | Both at 974 |
| 969 and 974 | 3 and 1 | 969 and 974 |
| 974 and 975 | 3 and 1 | 969 and 975 |
| 973 and 975 | 1 and 3 | 969 and 973 |

On fresh copies the observers first compare only their last charge readings. On a strict pair the two readings are opposite alternatives, one charged and one neutral. Elsewhere their covariance vanishes. Compare which links show this dependence on the two preparations. The changed links recover **969–974–975–973** among 74 contacts of 64 owners. Shuffling each observer's copies independently destroys the path. Radiation added to fixed charges cannot reproduce the changing material and closed-cut readings under Gauss calibration. A relay of local births can. Two later contacts of 973 corroborate its changed load. At 969 there is no further enrolled contact.

**The path alone does not identify who sent it.** Putting the double at 969 instead of 974 gives the same complete terminal joint charge distribution. These are the only two indistinguishable insertions among the vacancies on this recorded background. At the first differing service the signed contrast read from 969 is −2 for the original opening and +2 for its reversal. One such record suffices. The archived outward electric change there is −3 thirds. A zero electric change would fit either launch.

## Why half a charge can appear

A sharp cut through the chain once sees a difference 0 or −e with equal probability. An average over eight such cuts on the [longer example](result.json) gives exactly −e/2 on 70 of 256 equally weighted assignments. Its variance is e²/32, the smallest among linear weights on that path with the end sensitivities fixed at zero and one. The longer path keeps one end at its sender. Only the shorter example above sends both ends away.

This separates a sharp charge test from a mean or a spatial average. The calculation uses the declared charge calibration. It cannot force that calibration for OW-01. For OW-04 it identifies a conserved and moving **difference between preparations**. It shows how to distinguish this signal from pure radiation, and how the same pattern can arise from another launch. No single travelling stock, spin, mass or surviving private code has been inferred. The [prepared quantum](../quantum_flight/README.md) keeps its separate assessment.

## Replay from RER

The mounted command verifies both native kernels, checks the two ends of each recorded service and replays the 44 pilot starts. Omit `--archive` for the deposited comparison histories. The charge panels use a fixed neutral representative for initial spectator singles in both preparations. The actual spectator thirds are in the archive extract. Reinstating them shifts only constant offsets. The comparison retains every strict outcome, including those unrelated to the launch.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.two_fronts
p=model/candidate_laws/reciprocal_seam/openwave/row_04/two_fronts
.venv/bin/python -B -m "$m.acquire" --archive
.venv/bin/python -B -m "$m.read"
.venv/bin/python -B -m pytest -p no:cacheprovider --import-mode=importlib -o consider_namespace_packages=true -q "$p"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$p/Pair.lean")
~~~
