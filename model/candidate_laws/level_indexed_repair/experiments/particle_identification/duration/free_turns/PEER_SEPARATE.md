# Two separately funded clocks measure the same change

**Observers 52 and 73 can each read a change of one g using disjoint groups of listeners.** The instruments share a calibration. On eight new joint releases and six with just one instrument funded, the return paths matched the [advance predictions](PEER_SEPARATE_PLAN.md). No one supplied a grant after release. In eight further controls, withdrawing a payment on the second arm left the first reading intact. The second group still recognized the route but lost the timing calibration.

This is level-indexed repair v0.1, bounded Level 202, q97, seed 1477. We use paid settings on the same settled account. The [calibration of g](PEER_STEPS.md) requires a controller and repeatable delays for matching local histories since the cut. The readings include handling. The final law, proper time and rest mass remain open.

## 1 · What is independent?

Buy one payment at 33 to start the first return. Buy one each at 48 and 14 for the second. With only 33 funded we vary its route four ways. With only 48 and 14 funded we vary theirs two ways. With all three funded we try all eight combinations. Each instrument has exactly the same signed path of local responses on its joint and separate purchases. Later payments can reach the other listeners even when their own instrument had no funding. We make no independence claim about those later books.

## 2a · What the listeners read

At 52 the opening is always 33, pay 79, 79. At 73 it is 48, pay 102, 50, pay 48, 102. Compare the first and last receipts in each opening. Neither sequence reveals its own setting. Ask the following neighbours for the payers they heard before issuing the specified payment.

| Before 79 pays 52 | Before 110 pays 79 | Change at 52 |
|---|---|---:|
| 52 | No query | 0 |
| 52, 110 | 79 | g |
| 52, 110 | 79, 83 | 2g |
| 52, 110 | 79, 147, 83 | 3g |

Before paying 73, observer 102 hears 73 then 137 for the baseline, or 73 then 139 then 137 for an increase of g. Check the opening at 73 as well. Without the payment at 14, the receipt from 102 precedes the one from 50. The same two announcements by 102 continue to identify the routes. Only the last passage changes its timing arguments. Its recipient has a different history. The previous equations no longer imply an increase of g.

## 2b · The common increment and two different baselines

Use the original 60 releases through 67 and the four shorter returns for the circuit equations. Use the early 7/8 release through 67 for the two baseline intervals. The [reader](peer_separate.py) times one arm with only the books of 33, 52, 79, 110, 83 and 147. It times the other with only 48, 73, 50, 102, 137 and 139. Follow the payments by occurrence. Subtract each arm's own baseline and test the stated multiples of g by exact elimination. No new release calibrates either arm. The same paths also occur on the 64 earlier settings that suggested the test, including the two with disconnected marks at 7.

**Agreement on a change leaves an offset free.** Take the [strict example](PEER_CLOCK.md#2b--what-earns-a-number) with incoming slots two units apart. At matched settings 8 and 9 the two durations agree. Add one to the registration date of each receipt at 52 from 79. The change to any passage delay is the correction at its end minus that at its start. These corrections cancel around every circuit, preserve strict order and leave g unchanged. The two durations now differ by one. The observer groups have calibrated a difference across releases. They cannot infer a common absolute duration from these records.

Run `python -IBS peer_separate.py` to check the pinned books. In the native environment, `python -IB peer_span.py separate` reproduces the 22 releases under both service orders.
