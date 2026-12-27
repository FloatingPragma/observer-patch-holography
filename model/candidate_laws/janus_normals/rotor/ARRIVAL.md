# Can the first read mark arrival and the next one measure a turn?

**Janus Normals · arrival control · 1, 2a and 2b.** Yes, as a timing account of the early-read experiment. Test the incoming direction directly, then use the same turn as before at the last comparison. The first detector still identifies all 71 inputs across two sizes. Its phase now separates sharply from the late phase. The measured change concerns the response. Waiting before processing can still imitate travel. The final law remains open.

[Plan](ARRIVAL_PLAN.md) · [Service and replay](arrival.py) · [Counts](arrival.jsonl) · [Original comparison](LOOPS.md) · [Checks](test_circuits.py)

## One local change

The [earlier timing test](LOOPS.md) permits no positive transit around a complete circuit of full early turns. Keep the two [native forward choices](README.md) with no extra cycles. The identity is the only one of these two that can apply uniformly in the first interval with positive travel. This selection uses the stated clock interpretation and a homogeneous rule. It leaves the construction of that clock open.

At a home with both first tags positive and a return contact, read the incoming signed direction $v$ at the second question with the ordinary normal comparison. This removes one turn. Store the resulting signed direction $r$ in the usual page. The third comparison still turns $r$ about the original oriented reference by $\pi/5$. The contacts, dependencies, other settings, private draws and settlement are unchanged. The timing claim concerns only the branch with both tags positive. In particular it does not assign a physical duration to the unread forward and reverse settings.

## Read the signal again

The [two-bit reader](EARLY.md) starts over with new openings. Flags still have probability $1/48$ at active receivers because the projection along the reference is unchanged. The positive directional score now has mean $1/3$, from the second moment of the questions. On 20 homes all 11 inputs were recovered, and on 80 all 60. No abstentions or false assignments occurred. All 142 reserved intervals cover their targets. The smallest lower endpoint in the positive group exceeds 0.096.

When the second request uses the incoming axis the second signed direction must reproduce the input. All **49770** such cases agreed. These count every eligible link in the forecast and positive-tag panels, including aligned references and incomplete circuits. The phase estimates use only complete eligible circuits, as in the original comparison.

| Homes | First seed | Preparation | Complete circuits | Early count | Early sine | Late count | Late sine |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 20 | 51602304 | Ordinary | 36 | 180 | −0.1842 | 154 | 0.6208 |
| 20 | 51800000 | Positive tags | 402 | 2010 | 0.0491 | 1662 | 0.5497 |
| 80 | 51702304 | Ordinary | 355 | 1775 | 0.0776 | 1472 | 0.6279 |
| 80 | 51900000 | Positive tags | 19732 | 98660 | −0.0058 | 82251 | 0.5856 |

All eight [planned intervals](LOOP_PLAN.md) cover zero early and $\sin(\pi/5)$ late. On the last panel the early interval lies within $[-0.0421,0.0306]$ and the late interval within $[0.5459,0.6254]$. The original early interval lies above 0.5545. The late detector alone would have missed the difference. Each service has its own 95 percent family of phase intervals, separate from the input identification.

## How long before the turn starts?

Use the [same clock hypothesis](LOOPS.md#five-early-uses-on-the-same-opening). Write $q_j$ for the fraction of the first interval spent turning and $\alpha$ for the angle in a whole interval. Then $\sin(q_j\alpha)\ge q_j\sin\alpha$ by concavity. Let $U$ be the upper endpoint for the early mean and $L>0$ the lower endpoint for the late mean. Thus the mean of $q_j$ over the five homes and all selected circuits is at most $U/L$.

The fraction $D$ spent before joint processing starts is one minus the weighted mean of $q_j$ with the local intervals as weights. With equal lengths in a circuit this is the ordinary mean subtraction. With arbitrary lengths the weighted mean is at most the sum of the five nonnegative fractions. On the conditioned 80-home sample, using unrounded bounds,

$$
 \bar D\ge 1-U/L > 0.944\quad\text{for equal lengths},\qquad
 \bar D\ge 1-5U/L > 0.720\quad\text{for arbitrary lengths}.
$$

These bounds are averages over the selected circuits. The other three panels supply no positive lower bound by this test. Negative sample means are retained, and the intervals are intersected with the clock model only at inference.

## What would transfer a clock around a circuit?

A finite implication uses only **positive** transmissions. Consider one of the measured circuits. Let $b_i$ be the first answer time and $a_i>0$ the interval between consecutive marks at home $i$, held constant through the first collection after sealing. Identify the first mark with the launch of the effective message, an extra assumption discussed below. A seal therefore occurs at $b_i+3a_i$. For a recovered input $i\to j$ assume the contact has the same transit time $d_{ij}$ for a first answer and a subsequent seal. Let $W_j$ include any extra wait from the arrival of that input until the local turn starts, including waiting for the local reference. Then

$$
 b_i+d_{ij}+W_j=b_j+(1-q_j)a_j,\qquad
 b_i+3a_i+d_{ij}\le b_j+4a_j .
$$

The second inequality uses the next collection's direct receipt of the neighbouring seal. Subtracting gives

$$
 3(a_i-a_j)\le q_j a_j+W_j .
$$

In the exact arrival model the early sine vanishes. Each term is nonnegative, so $q_j=0$ almost surely. With no wait, $a_i\le a_j$ on every edge. Closing the circuit forces **one interval** without assuming equal clock origins. The inferred forward delays then sum to five such intervals.

If the same delays apply in reverse, the third reply from $j$ reaches $i$ by its seal. Write $a$ for the common interval. We have

$$
 d_{ij}=b_j-b_i+a,\qquad b_j+2a+d_{ij}\le b_i+3a .
$$

Thus $b_j\le b_i$ throughout the circuit. All origins agree there. Each direction takes one interval and the returned prefix reaches the sender exactly at sealing. For example, on the circuit through 8 and 0, the other marks at 0 put the first reply of 8 at 0's second mark and the reply from 0 back at 8's seal. These are predictions for independent arrival sensors under the stated assumptions. They do not synchronize different circuits.

With nonzero phase errors and no wait the test bounds the gain spread. For $G=\max a_i/\min a_i$ on one circuit, follow the arrows from a longest interval to a shortest one. Taking logarithms of $a_i/a_j\le1+q_j/3$ and adding along the path gives $\log G\le\sum q_j/3$. Thus the mean of $\log G$ on the last panel is below 0.094 under the same transit assumptions. The bounds use the late reading to calibrate the common phase rate per local interval. The clock interpretation, including that rate, still needs an independent check.

## Why waiting matters

The [counterexample](test_circuits.py) uses the contacts of each tested sphere and checks every required prefix and collection. Put the first answers at zero. With intervals 20 everywhere and transit time 20 each early input arrives at the second mark. In a second account give home 0 interval 21, the others 20 and every contact transit time 6. Messages arrive early. Hold the input until the second mark, then make the same comparison and start the same subsequent turn. Even at the last collection all required messages fit. These are accounts of page delivery. They allow the same pages, including the returned prefix. The rule has no independent duration for the constituent pulses.

The supplied rule allows a home to use a message at its next eligible reply. The book lacks a separate mark of availability. An independent comparison must distinguish the instant a contact can first affect a detector from the instant the home uses it. Until then neither a link length nor elapsed proper time follows.

## What if the questioner can use the product immediately?

The questioner already knows the direction $v$ when it computes the product and sends confirmation. In the [actual transaction](../return_net.py) that happens **before** the author completes its page. To test the other ordering, take $b_i$ at that completion. Suppose each receiver can access the product as soon as it computes it, at time $u_{ij}\le b_i$. Suppose the clocked turn can begin from the receiver's first mark, once both inputs are available.

In every circuit some link has $b_i\le b_j$. Otherwise the first marks would strictly decrease around a closed loop. For that link, $u_{ij}\le b_j$. With immediate use at $b_j$ the early turn would have the entire first interval. Thus the mean early sine would be at least one fifth of the mean late sine under the common calibration. But on the conditioned 80-home sample $0.0306<0.5459/5$. This immediate-use interpretation fails even if the remaining links turn by zero.

More quantitatively let $H_j=s_j-\max(b_j,u_{ij})$ be the wait after both inputs are available. At the indicated link $H_j/a_j=1-q_j$, so each circuit has $\max_j H_j/a_j\ge 1-\sum_j q_j$. The mean of these maxima exceeds 0.720 using the same intervals. This bound applies only to the earlier availability assumption. A stored product might become accessible to the comparison later. No elapsed time follows from the atomic transaction itself.

To ensure at least one needed fact originates after confirmation, the [challenge control](CHALLENGE.md) sends a new sign at that point. The earlier product alone cannot determine it.

## Replay

The first identification panels start at 51600000 and 51700000. Both use 2304 openings followed by the reserved openings above. The two positive-tag panels use 1024 and 4096 fresh releases respectively. The [prepared first orientations](positive.py), two collectors and independent settlements follow the [same procedure](EARLY.md#replay). The intervention changes the local comparison in a temporary kernel and in the independent Python implementation. The repeated-axis counts store eligible cases, matches of axes and wrong directions in that order.

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.rotor
d=model/candidate_laws/janus_normals/rotor
python -B -m "$m.arrival" "$OPH_REPLAY_KERNEL" | diff "$d/arrival.jsonl" -
python -B -m "$m.arrival"
python -B -m pytest -q -W error --confcutdir="$d" "$d/test_circuits.py"
~~~
