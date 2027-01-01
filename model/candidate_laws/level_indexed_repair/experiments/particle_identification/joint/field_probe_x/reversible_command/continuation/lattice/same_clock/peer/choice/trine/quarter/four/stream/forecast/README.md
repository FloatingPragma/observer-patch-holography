# Nine earlier signs predict any chosen reading

**2a and 2b · An observer can defeat the single-trial calibration without inspecting a writer.** The readers save nine signs from three earlier trials. Before a colleague picks the next question, they can say what any of the twelve outlets will report. Even a much shorter test with a single repeated question contradicts the extension of the [sharp measurement calibration](../../PROOF.md) to these histories.

[Plan](PLAN.md) · [Exact replay](check.py) · [Source records](../books.json.gz) · [Detector records](../../books.json.gz)

## What the observers can do

Observer 0 counts receipts from 7 after [one deposit](../README.md) on Level 2 or bounded Level 202. The laboratory uses the [same decoder](../detector.py) to prepare fresh copies of the [four-group instrument](../../README.md). Keep the same signed preparation through the run, either sign of Z, L, R, M or N. A balanced preparation here mixes **whole runs** of opposite sign equally. Each copy offers U or V in each group. Turning the gate selects the other V writer, called V′. The chosen outlet reads its first receipt. Masks 3 and 5 mean plus, 7 means minus. Readers compare signs afterwards.

For example, on the width-five detector, D's V outlet is observer 32671772. Here is a forecast on positive L using the bounded 202 source. Columns are in A, B, C, D order.

| Receipt from 7 at observer 0 | Signs retained | Report |
|---:|---|---|
| 513 | V on all four | − + − − |
| 131,585 | U on all four | + + + − |
| 254,465 | V′ on D only | − |
| 262,657 | Prediction if the four readers choose V′ | **+ − − −** |

The reader needs neither the preparation label nor the starting position within a period. It needs the specified gaps. At the target a reader can choose any one question in each group. Predictions for alternative choices are checked separately. No pair of incompatible answers is collected on one copy.

**Source of evidence.** The replay composes the four actual source books with a response table checked on 192 paid releases on three detector placements. The laboratory supplies the conversion, contacts, copies and uniform counting of starting marks. The source has no autonomous connection to the detector here. Overlapping comparisons reuse those records. The earlier [turn experiment](../../README.md#one-question-holds-still-and-another-moves) still changes a second reading with the reference signs fixed. A history of the laboratory's preparations can explain that result.

## A short test of the calibration

On positive L ask for the product of four U signs, called Z. There are 524,288 starts from receipt 513, with actual later payments available. Each source book gives these counts.

| Comparison | Recorded | Predicted by extending the balanced calibration |
|---|---:|---:|
| Z positive | 131,072 | 131,072 |
| Positive now and at the next mark | 32,768 | 32,768 |
| Positive now and two marks later | **0** | **32,768** |

**Why the extension predicts this.** Use fixed binary effects, positive density matrices and the same matrix for the equal opposite mixtures of Z, L and R. The [three-axis argument](../../../PROOF.md#the-two-trines) applies to the four-group products because their sharp means and balanced mixtures agree on this table. On the common support the signed observables square to identity and $Z+L+R=0$. Squaring $Z+L$ gives $LZ+ZL=-I$. Thus with $P=(I+L)/2$,

$$P Z P=-P/2,\qquad P(I+Z)P/2=P/4.$$

Suppose earlier results sort the current positive L preparation into conditional states that average back to it, with no feedback to preparation and no dependence on the current choice. Positivity confines each to the positive L subspace, since their average is certain there. **Every prior report leaves probability 1/4 for Z positive**, including an earlier Z positive. This argument needs no independent-draw assumption and allows arbitrary extra dimensions.

**Why the measured count is zero.** In the [source calculation](../read.py) the residue $s$ modulo $2^{19}$ advances by $h=10448955$ on each receipt. Read $w$ as the low nine bits of $s$ shifted right by one on even starts or ten on odd starts. On positive L the U product is positive precisely for $32\le w\bmod128<64$. Two marks preserve the chosen shift. The increment modulo 128 is 59 on even starts and 56 or 57 on odd ones, so the interval never overlaps its image. This contradiction survives every change of clock units. It concerns this preparation protocol and the transfer of its single-trial equivalence to larger notebooks.

[Four deliberately spaced readings](SPACING.md) pass every pair and triple test. The fourth gives away the dependence even with independent sign errors.

## How to predict every outlet

For each of the 262,144 targets from receipt 262,657 through 524,800 use the following earlier signs. These are actual earlier marks, without wrapping. Write 0 for plus and 1 for minus. A string of four bits starts with A.

| Marks earlier | Obtain | Low bits of $w$ needed |
|---:|---|---:|
| 262,144 | V string $v$ | 8 |
| 131,072 | U string $u$ | 7 |
| 8,192 | D’s V′ bit $d$ | 3 |

Each gap is even. The corresponding increment in $s$ is divisible by the gap, so even after the larger shift of ten places all required bits agree with the target. For a fixed signed pole the [decoder](../detector.py) uses only these bits for the indicated answers. The last bit needed for V can change a split without changing U. D’s V′ depends only on bits zero and two.

Compute $p=u_D\oplus v_D$ and the three differences $a,b,c$ by taking $u_i\oplus v_i\oplus p$ for A, B and C. Set $q=u_D\oplus d$. The earlier $u,v$ are already the target U and V answers. The [writer rule](../../device.py) gives the remaining answers as

$$v'=u\oplus(a\oplus b\oplus c,c,a,0)\oplus(q,q,q,q).$$

The replay verifies the required residues on every target, verifies each local response on the paid books and checks the formula for every word. The dictionary from both signs of Z and L also covers both signs of R, M and N. Every low byte occurs 1,024 times per book in the target range. These are exhaustive checks of known arithmetic, with no statistical independence claimed.

**Control.** Let bit eight select the pole anew, as in the [earlier comparison](../README.md). On L the saved V then disagrees with the target V **131,072 times** per book. Mixing opposite runs and mixing signs within a run answer different questions.

## How much memory the prediction requires

Keep all target effects fixed across histories. The current state must account for every choice after the same earlier record. A forecast that gives one binary outcome with certainty is supported on the corresponding effect's eigenvalue-one space. A forecast giving the other outcome is supported on its kernel. Any two distinct forecasts therefore require orthogonal supports, even if the effects do not commute.

* For the twelve first-receipt questions there are **320** different forecasts, all realized. The reply consists of 16 U strings, five splits $(a,b,c)$ and two choices each for $p,q$. Thus nine is the minimum number of earlier binary answers for an exact forecast with no other information, even with adaptive questions at fixed gaps. Eight provide at most 256 leaves. Three earlier copies suffice and two could supply at most eight such signs.
* If the target asks only for the five straight products Z, L, R, M and N, **10** forecasts suffice and are necessary. The Z sign and the three split bits determine all five. The L, R and M signs relative to Z recover those bits. The first eight earlier signs already determine this forecast.

These counts are sharp dimension bounds for the **current** state with fixed effects. A diagonal model uses one label per forecast, with the recorded weights, and reads the selected answer. History can be supplied as classical conditioning information. This construction makes no claim about the memory to evolve the entire stream. A detector that consults a separate record changes the accounting.

**Even two pooled signs distinguish the mixtures.** On a separate run take the UUUU product 262,144 marks earlier and VVUU 131,072 earlier. The second product uses just the low seven bits. Their equality says $a=b$, which on the five observed splits means split 7. The table gives multiples of 1/8.

| Balanced runs | Split 1 | 2 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|
| Z | 1 | 1 | 1 | 1 | 4 |
| L | 2 | 1 | 2 | 1 | 2 |

Thus the two readings agree with probability **1/2 versus 1/4**. One trial alone distinguishes neither mixture. In either fixed-effect model above, orthogonality of the forecasts implies trace distance at least 1/4 between the two averaged current states by grouping the split-7 subspaces. The diagonal models attain this bound, as the total variation of their full label weights is 1/4. The two earlier readings expose the same gap publicly.

Run `python3 -IBS check.py` here. A physical phase calibration still needs a source and detector for which the relevant operational equivalences survive all the histories their users can retain.

[Changing the decoding alone](WINDOW.md) extends exact agreement to six consecutive product trials or three four-sign trials on the standard questions. An additional public choice breaks it in two.

[All 81 settings](CHOICES.md) give a sharper public test. When all four readers can share their signs, two consecutive trials are the exact limit for any common word rule under the stated preparation choices. One decoder reaches this limit and also preserves six standard products.
