# Can a fresh detector distinguish the central sign?

**Yes, on a prepared chamber.** In eight comparisons, each of two disjoint panels distinguishes the two preparations by one positive arrival. Neither panel sees the preparation sequence, the survey clock or a grant count. Reversing the expanded list of grants with stopping disabled gives the same readings. This last result matters. The preparation leaves different allocations in the chamber. No intrinsic spin of the released unit follows.

This is level-indexed repair v0.1. The final law remains open. [Predictions made before acquisition](RELEASE_PLAN.md) · [Selection](choose.py) · [Native runs](release.py) · [Records](release.json.gz) · [Replay](release_read.py)

## 2a · What reaches a receiver?

Use the [six workers](README.md) with one resident each. During preparation, withdraw each payment that leaves the ring. Repeat each group of questions until workers 0, 1 and 3 all report that they last paid outwards. Check only at the end of a whole group. The first drive U uses 5 and then 00145. The second V uses 04 and then 2234. Each digit funds a question. The [table](RELEASE_PLAN.md) specifies eight preparations and the predicted action of each drive.

After the drives, give the selected catchers one resident each. Route their next payments through either zero or two additional occupied relays to fresh receivers. Ask at workers 1 and 4. Each panel sees exactly one arrival on one of its two paths. The table gives the receiving stations in the order of the path numbers.

| Mount | Additional relays | Panel watching 1 and 4 | Panel watching 2 and 5 |
| --- | ---: | --- | --- |
| Complete Level 1 | 0 | 19, 28 | 46, 31 |
| Complete Level 1 | 2 | 43, 26 | 12, 1 |
| Level 202 collars 4 and 5 | 0 | 33358338, 32674307 | 33363971, 32676866 |
| Level 202 collars 4 and 5 | 2 | 33358348, 32674317 | 33360925, 32670748 |

For endings 0, 4, 1 and 7 the two path numbers are **45, 12, 42 and 15** respectively. The two arms within each enrolled comparison differ at both panels. A panel told which comparison is being made can distinguish its arms. Together the panels identify one of these four endings without being told the comparison. The four pairs of addresses do not distinguish all eight possible endings.

Each comparison starts with the same opening, the same number of U and V commands, equal total grants and equal total payments. For example, from opening 0 the two programmes VUUVUUV and UVUUUVV both take 349 grants and 1,047 payments. The detectors read 45 and 12. All comparisons retain their answers when the probe questions come in reverse order. Removing the resident at the last relay of each long path leaves both panels without a receipt. The two collars cover the same local experiment. These are exact checks under the stated preparations.

## 2b · In what sense are the readings opposite?

On fresh copies, survey in the order 103245 after the drives finish. Use the longer paths from exits 0 and 1 for one panel and 2 and 4 for the other. The extra receivers on path 0 are 64 and 32670733 on the two levels. Each receiver counts its own paid marks before the arrival. Both pairs agree on every answer in the [survey table](RELEASE_PLAN.md). This is a separate measurement from the unmarked release.

Write $X,Y$ for the measured permutations of U and V. Compose in execution order. With $H=XY$ and $K=YX$, the action on the eight answers satisfies

$$X^3=Y^3=H^2=K^2=Z,\qquad HK=KHZ,\qquad Z=(0\,4)(1\,7)(2\,5)(3\,6).$$

All 24 actions and both continuations from each are checked on all eight openings. Relabelling the answers 0 through 7 by **45206137** gives exactly the two permutations in the [eight-position memory](TICKET_PLAN.md). Here the sign is visible to a later paid question without supplying that dial. The two equal-cost programmes in each comparison differ by Z on every input. The cost match is for the specified input.

### How the instrument was chosen

Use the [older single-grant records](../README.md) to compose the six translations on 320 recurrent openings. Apply each of the 320 resulting translations repeatedly until the three outward reports recur. Restricting to those 24 openings gives 189 distinct permutations. For a candidate drive keep each six-cycle with each disjoint two-cycle as an eight-answer set. Look for two drives on the same set with equal cubes Z, $H^2=Z$ and $HK=KHZ$. There are no such pairs among the 189. Products of two stopped translations give 34,826 permutations. The same test gives 64 unordered pairs of restricted actions on three sets of eight. We chose one allowing the equal-work tests above. These counts describe the search class. The pre-existing calibration predicts the ideal chamber, so native runs test implementation and transfer across preparations.

**What explains the control?** For a fixed list of grants, clearing in a different order preserves the final door counts in this absorbing apparatus. The reverse replay verifies the later readings directly. Stopping changes which grants are bought. The two matched arms spend different amounts at individual donors. That alternative remains even though each panel has only a single receipt.

Run `python -IBS choose.py` and `python -IBS release_read.py` here for selection and replay. Run `python -IB release.py` with NumPy and a C11 compiler to repeat all 1,464 trials. [Three rings on one sphere](THREE.md)
