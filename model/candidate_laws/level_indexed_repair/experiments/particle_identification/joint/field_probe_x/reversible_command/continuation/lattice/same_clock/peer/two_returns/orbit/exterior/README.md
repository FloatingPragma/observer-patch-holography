# What one payee can tell from two probes

**2a and 2b · One observer's phase measurement.** P can recover the distribution of all eight payment phases from two experiments on fresh copies. The crucial reading is the **fifth response after one extra unit**. Waiting until the rhythm settles discards it. In the [feedback experiment](../README.md) P can already tell the mixtures apart from the first response after the decision.

These results exclude an explanation of the [three sharp questions](../../../choice/trine/README.md) by the eight phases alone if the mixtures must be indistinguishable to P. They concern two bounded Level 202 placements. They give no conversion to proper time.

## What P receives

Use the [same openings and service](../acquire.py). P, H and D start with 321 units each. F starts with $1+q$, Y with $1+3z$, S and X with one each. All other stocks, hands and masks start empty. Take $q=0,\ldots,7$ and $z=0,1$. P reads its own book, including the opening. A bit $p_j$ is one when F pays P between P's $j$th and next triples of issues. The replay matches these groups to F's own count of receipts from P. Neither F's private book nor D's answer is a detector input.

After F responds in group 16, do nothing on one set of copies. On another, give F **one unit once**, then continue ordinary service on both. The grant and its timing are supplied. The phase just before that choice is $r=(q+z)\bmod 8$ by the [payment recurrence](../PROOF.md). This labels the calibration trials. P need not be told the opening of a test copy. Keep the same phase weights on both sets of copies.

Each row below gives the phases consistent with one word. For instance, `05` means either 0 or 5.

| P | Free, groups 17–19 | Grant, groups 17–21 |
|---|---|---|
| 662994 | `111` → 05, `101` → 14, `110` → 27, `011` → 36 | `11111` → 0, `11011` → 16, `11110` → 25, `10111` → 3, `11101` → 47 |
| 1728332 | `011` → 05, `110` → 14, `111` → 27, `101` → 36 | `11011` → 03, `11101` → 16, `11111` → 2, `11110` → 47, `10111` → 5 |

At P 662994 the grant gives the weight of 0 directly. Subtract it from the free weight of 05 to get 5. Subtract 5 from the grant weight of 25 to get 2. Continue along **0, 5, 2, 7, 4, 1, 6, 3**. At P 1728332 follow **2, 7, 4, 1, 6, 3, 0, 5**. Each D can independently do the same with its own table. This recovers population weights across copies. One run can leave two phases possible.

**Shortest prefixes from group 17 through 104 for these probes.** Even the complete local words in that interval have just four free and five grant outcomes. Shortening either prefix by one loses an outcome. Two histograms each sum to one, so that leaves at most six independent numbers for seven independent phase weights. If P keeps only groups 25–104, uniform even and uniform odd phases give identical records on both probes.

## Why the three sharp questions would be visible

Prepare either sign of Z or L, with equal weights for the two signs on each axis. The target is certainty on the prepared axis and agreement with the prepared sign in one quarter of trials on each other axis, including R. Suppose each question acts on the eight phases with a fixed response rule independent of the preparation label. It may consume the phase. We can calculate all three possible answers for each phase, coupling any random responses independently conditional on phase. This calculation never asks for three measurements on one copy.

In the balanced Z pool, both L and R disagree with Z with probability $3/4$. They must agree with each other with probability at least $1/2$. In the balanced L pool they agree with probability $1/4$. Hence the total variation distance of the two phase distributions is at least $1/4$. The two observed histograms determine those distributions, so one probe must reveal a difference.

**How large?** Number the eight positions along either path from zero. Free outcomes pair positions 0–1, 2–3, 4–5 and 6–7. Grant outcomes isolate the two endpoints and pair 1–2, 3–4 and 5–6. Write the indicator of any phase event as

$$
f_{2i}=a_i+b_i,\qquad f_{2i+1}=a_i+b_{i+1},\qquad 0\le i<4 .
$$

Starting with $b_0=0$ determines the rest by subtraction. Neighbouring coefficients of each kind differ by at most one. The ranges of $a$ and $b$ are therefore at most three and four. A function's expectation changes by at most its range times total variation. Taking the largest event difference gives

$$
1/4 \le d_{\rm phase}\le 3d_{\rm free}+4d_{\rm grant}.
$$

**At least one observed distance is $1/28$ or larger.** These are population bounds. The replay checks all 256 events and a pair of distributions attaining the factor seven for inversion.

## If the controller remembers the opening

Keep the sixteen openings, ordinary service through group 16 and one deterministic controller per question. The only preparation freedom is how often each opening is used. Allow the controller to use private records, including z. Require the chosen sign to be readable by P. No extra tag tells the controller which preparation was used.

The first group in which F misses P identifies $q+z$ **without** reduction modulo eight. In order from zero to eight the groups are `1 2 3 5 6 8 9 11 12` and `1 3 4 6 7 9 10 12 13` respectively. Each class has at most two openings.

Within a class, either the event “L and R agree” is constant, or one of the two questions distinguishes the openings. Assign each class to a question that determines this event. The agreement probability is then the sum of two observable event probabilities, one on copies asked L and one on copies asked R. Each uses P's retained prefix. Its change of at least $1/4$ forces **at least $1/8$** total variation on one fixed question. No adaptive request to F is needed. Additional hidden preparation choices would require a new test.

## Direct control on the feedback records

Here the preparation procedure itself changes. Compare the sixteen free openings with sixteen copies on which F uses the [group 21 decision](../README.md#one-feedback-decision-prepares-a-turning-signal). These give the balanced Z and L preparations at index 30. P's complete groups agree on matched copies through 21. The later four grants start after group 37.

| P's reading, at either placement | Free | Feedback |
|---|---:|---:|
| Received from F in group 22 | 12/16 | 14/16 |
| $(p_{18},p_{19})\ne(p_{22},p_{23})$ | 0/16 | 4/16 |

The second comparison attains the entire distance of $1/4$ between the local word distributions through group 23. This is a direct distinction between preparations, independent of the proposed eight-phase description.

## Replay

Run `python3 -IBS read.py` here. The [reader](read.py) checks the archive digests, [replays](../verify.py) the 96 relevant releases through settlement and prints the two paths per placement. It also checks the complete P words within each opening class separately for each procedure. These are exact counts on archived trials, with no new sampling.
