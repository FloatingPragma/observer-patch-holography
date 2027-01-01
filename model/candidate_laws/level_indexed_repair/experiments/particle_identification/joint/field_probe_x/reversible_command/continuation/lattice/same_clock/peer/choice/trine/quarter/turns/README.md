# Turning a finished source

**2a and 2b · A controlled second measurement.** After all the private writing has finished, the experimenter can still choose which way to turn the signal. A later detector choice reveals the direction. For the positive L preparation, the Z sign stays the same on **each matched ticket**. The positive M fraction is **1** in one direction and **1/4** in the other. Each intervention costs four units. The observers need only their first outlet receipts and the fixed product rule below.

The [three-pair limit](../completed/README.md) was 33/40 on five equally weighted sharp questions. This experiment scores **40/40** on the same questions with a larger, supplied code. The first step can be done with five pairs. We installed eleven to test four successive steps on one preparation. The choice of detector is made after the last step. Different stopping points use copies.

| Calls after writing | Sharp positive question on L+ | Z positive | L positive | M positive |
|---|---|---:|---:|---:|
| None | L | 1/4 | 1 | 5/8 |
| A | M | 1/4 | 5/8 | 1 |
| B | N | 1/4 | 5/8 | 1/4 |
| AB or BA | R | 1/4 | 1/4 | 5/8 |
| ABA | N | 1/4 | 5/8 | 1/4 |
| ABAB or AA | L | 1/4 | 1 | 5/8 |

**Why composition matters.** If A and B were fixed opposite rotations on the measured state, AB would undo the first turn. It produces R instead. Even on the original eight questions, the L success fraction is 1/4 where reversal would give 1. Two A calls on fresh groups restore the L table. Alternating the groups does give the four-step sequence L, M, R, N, L. The control order and which groups remain available matter.

The [conditional energy test](clock/README.md) gives two sharp lower bounds for a repeatable unitary. A [later experiment on one live pair](../../../../two_returns/orbit/README.md) obtains opposite paid turns that cancel and a direct measurement that distinguishes the balanced mixtures.

## An actual comparison

On the width-five Level 202 patch take [chain 010123](books.json.gz), question M. The first three pairs and all auxiliary pairs have finished writing. The first call is optional. Consider just the fifth pair.

| Earlier call | Observer 32671759 | Observer 32671792 | Sign |
|---|---|---|---|
| None | No entry | 3c | − |
| A | 1b | 3c | + |

Entries are hexadecimal. When the first outlet has a receipt, use its first receipt. Otherwise use the second outlet's first receipt. Divide the byte by eight discarding the remainder. Masks 3 and 5 mean plus, 7 means minus. Here the first outlet saw mask 3 during the earlier call. Under M the other outlet later saw mask 7. The number of negative answers across the eleven pairs falls from four to three, so the product changes from plus to minus. At Z the same ticket gives plus on both copies. [Independent audit](read.py)

The receivers compare records after the run. Only the first receipt of a selected outlet matters, with no shared duration or universal origin. The extra mark remains available even when the second outlet later receives a payment. This comparison does not time communication between the receivers.

## Which calibration failed?

We first tried doubling the rate by exchanging the first two split bits. That gave the anticipated L, R, L, R, L sequence. Every measured question on the two L poles agreed with a half turn, including the complementary M and N questions. **Changing the input** revealed the mistake. The third split also has to change. The [original prediction and correction](PLAN.md) keep the two tests separate.

| Positive M fraction | Initial | First program after one call | Corrected program after one call | Corrected after two |
|---|---:|---:|---:|---:|
| L+ | 5/8 | 5/8 | 5/8 | 5/8 |
| M+ | 1 | 1 | **1/4** | 1 |
| T+ | 13/16 | 13/16 | **1/16** | 13/16 |

On the [positive representation](../PROOF.md) the first program reflects one transverse coordinate. The corrected program reverses both. At a fixed order and detector the entire list of post-writing payment locations and directions agrees for both programs and the quarter-turn program. These readings distinguish different operations at the **same cost**. A grant count by itself cannot specify their angular change.

## How far the result goes

* **Established on this apparatus.** The same quiet source supports a later choice, with unchanged detector grants for each setting. The eight specified comparisons and every enrolled input have the predicted quarter-turn or corrected half-turn table. The [finite argument](PROOF.md) explains the result, why two auxiliary pairs are needed for a quarter step here and how to test its limits.
* **A further question breaks the equivalence.** Ask M on the first three pairs, always choosing the first member on all auxiliary pairs. Turned L and freshly written M then give 5/8 and 1. The eight original questions cannot separate them. An observer with this extra choice can.
* **Supplied.** The preparation weights, code, funded calls and detector interface. A classical account with private instructions gives every result. The positive representation requires its own mixture premise. The four steps consume fresh groups. A persistent free clock, a reversible operation on all records, a generator energy and a period in seconds remain open.

## Replay

Run `python3 -IBS read.py` in this directory. It checks the [first runs](books.json.gz), [corrected program](second.json.gz), all earlier local signs and all eight logical questions. With native dependencies run `python3 -IB acquire.py` to reproduce both archives. Two acquisitions of the corrected program agreed after decompression and each reproduced the earlier archive.

Per placement the [acquisition](acquire.py) includes 16 local calibration runs and 72 chains of calls with 744 detector continuations. Across the complete Level 4 sphere and two bounded Level 202 collars this gives **2,232 assembled detector trials** in addition to calibration. The probabilities are exact finite deductions from the local records and specified enrollments. They are not sampling estimates from the 2,232 trials. No change to the repair rule is involved.
