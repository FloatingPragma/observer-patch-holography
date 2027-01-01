# Four questions recover every comparison at a fixed registration

**2a and 2b · One copy, straight gates, level-indexed repair v0.1.** On the complete Level 4 sphere and both bounded Level 202 placements, four grant choices tell the exterior observers when two source preparations agree on **every** permitted comparison. They can use this test without assigning a common duration to any pair of receipts.

The result sharpens the [two-question test](../CALIBRATION.md). Even with arbitrary exterior feedback, balanced Z and balanced M agree. Yet fitting positive matrices to every comparison while giving indistinguishable mixtures the same matrix has a [sharp nonzero error](FIT.md). The smallest worst error is **1.83%** for six standard preparations. It rises to **27.14%** if the operator can independently supply any of the 64 straight instructions. This excludes one proposed identification of observer records with quantum states on this apparatus. It leaves open which preparations and which reports a physical field interpretation should include.

**Changing the experiment changes the result.** With [one writer chosen before each trial](REGISTRATION.md), the twelve standard preparations admit an exact diagonal fit. [Two writer choices](TWO.md) suffice for those twelve and predict how often J will see matching split status. Across all 64 instructions one comparison remains hidden even when every writer can be selected.

## What the observers read

Keep the [three pairs](../../../README.md) A, B and C. Each has two possible first payers, U and V. Write their signs as $(x_0,x_1),(y_0,y_1),(u,w)$ respectively. Choose $i,j$ freely, label the setting $q=i+2j$ and fund the chosen side of A and B and the U side of C with two units each. Give the extra grant below at the same opening. All later payments follow ordinary service. Keep the [active writer E](../README.md) and receiver R fixed throughout.

Each selected outlet reads its **first receipt**. Mask 3 or 5 means plus, 7 means minus. R reads E's credit on the indicated receipt. Zero means plus and one means minus. Pool those four entries after the release.

| Placement | A outlets U / V | B outlets U / V | C outlet U | E → R, receipt | Extra grant |
|---|---|---|---|---|---|
| [Level 4](full4.json.gz) | 1565 / 1546 | 17 / 26 | 1085 | 90 → 2051, fifth | 64 at 1096 |
| Level 202 [five](choices5.json.gz) and [six](choices6.json.gz) | 32674417 / 32674426 | 33363993 / 33360902 | 32676945 | 32677266 → 32674329, fourteenth | 33 at 32674312 |

These records give $(x_i,y_j,u,w)$. The two products $x_i y_j u$ and $x_i y_j w$ predict the buyer's answers to the [original direct settings](../../../books.json.gz) $q$ and $q+4$. Both agree on **768 of 768** comparisons of paired answers, 64 instructions × 4 choices × 3 placements. Copies establish the calibration. Each trial in the comparison below permits only one release of its instruction. The two traversal orders agreed on every archived word and R report.

**Why these readers and grants?** A preliminary test found an early extra arrival at J for some Level 202 choices. The outlets can read the signals before that interference. On Level 4 the earlier grant of 51 missed the report in two choices. With [56 units](choices4.json.gz), R reaches receipt three in all four choices but gets a constant zero in settings 0 and 1. Treating it as a sign makes 64 of 256 second answers wrong. We selected 64 units after trying larger grants on a probe. The settings test a supplied instrument. They make no claim of minimal funding or spontaneous recruitment.

## Why four questions suffice

Fix a placement and the E,R registration. Begin after the 33 mounted payments and retirements. The controller may use any legal grants, mounted payments, pauses, ordinary service, independent randomness and feedback from exterior books, pages and registered reports. Keep the 39 private histories, input label, preparation controller and command order hidden. There is no extra report, controller using private information, reset or second copy of the same hidden instruction. Allocation failures are outside the experiment. Mixtures refer to a single draw. A visible order of repetitions could identify a source.

1. After the [writing schedule](../../../../device.py), the hands, balances, counts and pages agree. Every private helper ends at mask 7. At U the mask is 3 or 7, at V it is 5 or 7. The only registered credit that could have left a trace of the order is E's payment before or after its first receipt, determined by $w$. R has no preparation contacts.
2. As in the [independent first-door proof](../../../../../../../../../../../../../../../openRSI/measurement/clock/mark/ACCESS.md), grants and receipts cannot turn an unspent hand. The first payer must pay its partner. The two sides occupy opposite lanes, so even a three-payment visit delivers before the partner can issue. Mounted delivery is immediate. The partner's mask now contains 7 regardless of its previous sign. Earlier deposits only enlarge the masks. A mask with at least two labels cannot grow into a new two-label page. The [service rule](../../../../../../../../../../../../../../../service.c) never reads old words to determine a payment.
3. Give the controller both C signs for an upper bound. On each path it needs at most one sign of A and one of B. Fix its independent coins. Each terminal event on that path is a condition on one of the four quadruples, even when the choice of B depends on an earlier reply. Pad an unused choice arbitrarily. Summing branch probabilities proves that equality of the four laws suffices for every permitted transcript. The measured outlet and R receipts prove necessity.

In particular, a choice of common clock units cannot separate balanced Z and M. Each gives a C split on 48 of 64 tickets. Conditional on that split status the other three reported signs are independent and fair. N has 32 splits on 64 and is distinguishable. Here a balanced preparation gives equal weight to the two signs of its axis.

For arbitrary mixtures, expand functions of six signs in their 64 orthogonal sign products. Choose no A variable or one of two, no B variable or one of two and any subset of C. This gives $3\cdot3\cdot4=36$ independent comparisons including normalization. The other 28 involve both A signs or both B signs. The [replay](check.py) sorts tickets by each product in turn and compares complete exterior distributions. Exactly those 28 contrasts disappear.

## Replay

Run `python3 -IBS check.py` and `python3 -IBS fit.py` here. The first matches both ends of each transfer, reconstructs pages and E's reports and compares the original direct answers. The second checks both optimal fits. With the [native dependencies](../../../../../../two_returns/README.md#replay), run `python3 -IBu acquire.py` to check both traversals against all four archives. All counts are finite censuses with supplied preparations, funding, registration and pooling. No repair step serves as an observer clock.
