# One release predicts replies, signal travel and work

**2a and 2b · Level-indexed repair v0.1 · Level 2 and bounded Level 202.** Observer P sees two branches through H’s combined report. While two donors can pay in full, P cannot tell which received one extra unit. When they run down, the difference becomes visible. **The continuing release receives all its grants at opening.** No later intervention sets a phase or tells P when to start measuring.

P can use its earlier records to predict **which branch will reply**, when a mark will make the trip out and back and how much H will save on a separate job. One early bit at P sets the timing for both travel and work. The predictions use the same two return patterns.

| Comparison | Checked result |
|---|---|
| Individual replies at H | 24,576 of 24,576 presence or absence predictions across 192 releases |
| [Round trips to the two outer stations](TRAVEL.md) | 1,024 of 1,024 arrival contacts and durations on P’s receipt clock |
| [Savings at H](work/README.md) | 512 of 512 job prices relative to a blank |
| [Vary both starting branches](ORDER.md) | 64 preparations separated by P. Ten pairs require information outside the main measurement window |

The travel and work comparisons use the **same 64 releases** at the largest tested reserve. For travel we change which dates are recorded and verify identical ordinary histories. For work we test disposable copies. These counts are deterministic checks on repeated patterns. The job measures a response to a supplied load. There is no independent measurement of excitation energy or proper time here.

## What changes when the reserve runs down?

Use the [ten stations](../README.md#what-p-and-h-see) with blank masks, default priorities and both orientations. P is 0, H is 33 or 3. P has branches A and B. H has C and D. Each branch has a near station and one outer station. Start with one unit everywhere and 1,024 extra each at P and H. Put $Q=84,223$ or $342$ extra at each of the outer stations on A, C and D. B stays uncharged.

For signed opening $d=-3,\ldots,4$, put $|d|$ extra at the near station of C if positive and of D if negative. At opening put **one additional unit** outside C or outside D, or omit it in the control. The reader knows the chosen destination, the allowed preparations and the apparatus. It does not get $d$, $Q$, the orientation or the other buyer’s private book.

P and H number their direct partner receipts. Let $r_j$ be the credit H delivers on P’s receipt $j$. Each buyer pays its three doors once per group throughout the measurement. H receives one from P plus the replies of C and D. Thus $r_{j+1}-r_j-1$ counts their joint replies over group $j$. A and B report to P directly.

1. **Read the early rhythm.** Each near station spends two units per group after the short initial transient. It misses its buyer once in three. If its initial extra was $m$, the missing group is $m$ modulo three, since the first door points to the buyer and the hand advances twice per group. One of C and D has the same missing position as A. Subtract A’s reply from H’s joint count in three consecutive groups. The displacement of the remaining miss from A’s gives $|d|\bmod 3$. Every starting group from 8 to 26 gives the same answer.
2. **Detect the transition locally.** Wait for A’s first disagreement with its reply three groups earlier. P detects this at $t=38,98,149$ for the three reserves. The reader discovers $t$ from its book. These numbers are checked afterwards.
3. **Read the late agreement.** At H, one or two returns from a branch in four groups give sign zero or one. For P the difference $r_{j+4}-r_j$ is 6 or 8 when the signs agree, 7 when they disagree. Sample eight windows five groups apart, starting at any of $t+16$ through $t+23$. P and H may choose separately. Each sign gives four ones in eight. This statement compares the late readings across preparations. The early payment rate itself changes.

The [previous one-unit calibration](../SINGLE.md) gives the cyclic agreement counts $M=(8,2,4,6,0,6,4,2)$. In the late rhythm a near unit advances the return pattern by one and an outer unit by three. The common $3Q$ cancels in the relative phase. Hence the new count should be $M(d+3)$ or $M(d-3)$ according to the chosen destination. Without the extra unit it should be $M(d)$.

| $d$ | −3 | −2 | −1 | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Early displacement | 0 | 2 | 1 | 0 | 1 | 2 | 0 | 1 |
| Later agreement with extra outside C | 8 | 2 | 4 | 6 | 0 | 6 | 4 | 2 |
| Later agreement with extra outside D | 4 | 6 | 0 | 6 | 4 | 2 | 8 | 2 |

Each pairing of the early row with a chosen later row distinguishes all eight leads. On $d=2$ and $-2$, P’s records agree through the first 30 groups. Without the extra unit they still agree through group 320. With it outside C, P sees **six agreements or two**, while each sign separately stays fair. Moving the extra unit to D exchanges those two forecasts. This intervention is a choice of preparation, made before release.

## Predict individual payments

Take A’s eight actual indicators starting at $t+16$. Repeat them from $t+64$ onward, advancing by the inferred near amount on each branch and three more places on the branch with the extra outer unit. The common orientation and common reserve let A serve as the reference. All 64 later groups on **each** branch agree with H’s private book on all 192 preparations with a chosen destination. The earliest sample choice uses P’s marks only through $t+55$.

Hiding the destination matters. Exchanging the roles of C and D, including where the extra unit goes, preserves P’s book through group 320 on all tested crossed pairs. With the two larger reserves the equality persists through settlement. At 84 some pairs separate near the end, as in the [late partial payment](../../../../../../../../../../../../../../../../openRSI/community/path/turn/PASSIVE.md). The [order test](ORDER.md) treats a different ambiguity with the destination fixed.

### An example on the bounded patch

P is 0 and H is 3. Take the first orientation, reserve 342 and two extra near C. At group 149 P detects the change at A. B replied in group three. By H receipt 204 P has the phase reading. Keep the same total supply but change the destination of the one extra outer unit.

| Extra unit | Late agreements | Predicted C and D replies in 213–220 | First new outer reports via C and D | Savings in 213–220 |
|---|---:|---|---|---|
| Outside C | 6/8 | 00100101 and 00101001 | 213 and 218 | 1 2 0 2 1 0 2 0 |
| Outside D | 2/8 | 10100100 and 01001001 | 216 and 215 | 1 1 0 1 1 1 2 1 |

For example, in the first row P's payment 211 carries its own credit 411 to H. That date reaches the outer station of C. P first hears of the corresponding outer receipt at its credit 416 on H payment 213. The prediction is **five ticks on P's receipt clock**. The separate job at H saves one grant on a copy at that payment.

## What moves the reading by 51 contacts?

Each full outer turn spends three. Over three early groups the near station pays six doors, returning two to the outer station. Each affected donor’s own record gives a net cost of **seven for three turns**. Adding 119 initial units therefore inserts 17 repeats, or 51 groups, before the transition. After each added repeat the near and outer doors and the pending payments recur. P and H remain fully funded on this interval.

The comparison from 223 to 342 checks all three return words on groups 16–239 against 67–290, across every opening and placement. The unchanged B branch instead matches at zero shift and fails at 51. This is a change in a recorded delay under a measured supply rate. It supplies no absolute duration per contact.

## Replay

Run with assertions enabled. The readers use only Python. Acquisition requires the native build dependencies and NumPy. Each acquisition checks both service traversals against the existing archive.

| Evidence | Replay | Native reproduction |
|---|---|---|
| [288 releases](books.json.gz) | `python3 -IBS read.py` | `python3 -IBu acquire.py` |
| [256 further releases](both.json.gz) | `python3 -IBS resolve.py` | `python3 -IBu both.py` |
| [Returned marks](echoes.json.gz) | `python3 -IBS echo.py` | `python3 -IBu register.py` |
| [Price records](work/prices.json.gz) | `python3 -IBS work/read.py` | `python3 -IBu work/acquire.py` |

[Payment reader](read.py) · [Two unknown allocations](resolve.py) · [Arrival reader](echo.py) · [Work reader](work/read.py)
