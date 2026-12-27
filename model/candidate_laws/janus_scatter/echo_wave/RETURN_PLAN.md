# Can a choice after a return locate the next one?

**Janus Scatter · echo experiment with a controller · 1, 2a and 2b.** The [first test](PLAN.md) used a known contact chart. Here the readers must learn every reciprocal slot from fresh verdicts, without seeing the links. A second question asks whether a new choice two contacts away changes a later reading back at the sender. The final law remains open.

## 1 · Apparatus

Use the corrected [echo comparison](COMPARISON.md) with sign reversal. Number a home's own entries from the opening at zero. These numbers identify records. No elapsed time is assumed.

* Each home receives its neighbours' first answers to its opening at entry 2. Read the second sign on the fresh B answer on contact zero, addressed back to this home. A plus calls for a new question now, a minus at the next entry. Denote the local choice by $R=2,3$ respectively.
* After the local comparisons at $R$, let $k$ be the steering slot. Take the second reports of the outward and echo pages at $k+1$, then of the outward page at $k+2$, in cyclic order. These comparisons do not steer. Multiply the three planned outgoing signs by these three new signs in order. Call the proposed signs $X$. Record them even when the controller is disconnected. In the live experiment use them as the input orientations of the three sharp questions.
* At entries 4 and 5, on reflection only, let the outward second sign at $k+1$ set the multiplier $T$ in place of the usual minus. This switch makes its choice locally after receiving the preceding words. It has no effect on a turn.

Use three complete settlements per opening. The live arm makes both changes. A fixed reflector keeps the new questions but uses the ordinary minus. A sham computes both settings and applies neither. Compare the books up to the first possible change and require equal second signs and routes throughout. Replay every home with independent Python and Collider implementations, including the terminal receipt and forwarded openings.

## 2a · Blind chart

Use all 20 homes on seeds 54100000 through 54102047 and all 80 on 54200000 through 54202047. The first 1024 per size calibrate. Reserve the next 1024 for the tests below. Use disjoint lower seeds for software tests only.

For calibration give the reader only each author's $R$, proposed signs $X$ and fresh B verdicts authored at entries 3 and 4, in local slot order. No peer IDs on slots, wiring, route, forwarded copy or sharp payload goes to this reader. For each launch slot compare its proposed sign with every author's B verdict at the launcher's $R+1$. Report all pairs with mean product greater than $d/2$, where $d=1/\sqrt5$. Require a unique reciprocal chart on the live arm and no pairs on the sham. Check the chart separately against deliveries after inference.

On the reserved runs, for each launch contact use the inferred partner's B verdicts at entries 3 and 4. The sender receives them at entries 4 and 5. For $R=2$ and $3$ predict the two rows of $dI$ for the mean products with $X$ in the live arm, zero throughout the sham. The setting and launch are hidden from the verdict detector. Report both rows separately at each size, including a test at home 0, slot 0 alone. For that single contact use simultaneous 99 percent two-sided Hoeffding intervals across the 16 means. Counts pooled over contacts are descriptive.

## 2b · A second contact and a fresh switch

Use every directed path $h,j,l$ with no immediate turn back. Require $h$ and $j$ to have the same $R$, so the middle home cannot change an early signal with a later launch. Test the early case on both sizes and the late case on 80 homes. The late return would need a seventh receipt on 20 homes. Keep all denominators.

1. At $R+1$ require $j$ to turn the launch from $h$ toward $l$. At $R+2$ require $l$ to reflect. These two gates have joint probability $2/25$ given eligibility. In the word that $h$ receives from $j$ at $R+4$ take the fresh B verdict on the slot toward $l$. Predict mean product $d$ with $XT_l$ on the live arm, zero on the fixed reflector. At the same slot one word earlier predict zero on both. Do not select on the final turn for these B tests.
2. If $j$ also turns the reflected sign toward $h$ at $R+3$, the sharp sign that $h$ receives on that link at $R+4$ must equal $XT_l$ exactly. The three gates have probability $4/125$ given eligibility. The fixed reflector must give $-X$. Compare both predictions on all such paths, keeping the count of distinct switches. Include a setting-blind control that knows the launch, the path and all gates but no reports exposing the fresh switch.

Use conditional fair-sign bounds for the switch and fresh verdict tests with multiplicities accounted for. The path gates are checked after settlement. They are never supplied to the blind chart reader. A relay using classical communication can produce the readings. Include alternative histories with a different silent waiting time.
