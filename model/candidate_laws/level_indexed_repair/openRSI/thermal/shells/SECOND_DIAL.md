# A neighbour changes the answer to a clock test

**2a and 2b · OW-03 and OW-27.** On 13 trials the observer at 6118 has exactly the same journal and incoming packets before the question across three preparations. It asks the same question. The answers are **no, no, yes**. Every answer has a closing event on 6118's own book. The changed input is a grant at 6369.

This resolves an ambiguity in interpreting a free-clock fit. Under the [echo dates](FIVE_RINGS.md) and a common reset on ordinary launches, the least number of sampled frequencies needed to give both local sectors and the answers is **55** for either of the first two instruments and **39** for the third. One fixed 55-position clock fits all three when its detector knows the setting. An elementary rule using payment records also gets every answer.

**Scope.** The numbers on this page concern the original 89 cuts. Following the private change to every additional receipt gives [seven new questions and a failed transfer at 36 round trips](ONE_MORE.md).

[First plan](SECOND_DIAL_PLAN.md) · [Closing issue plan](CLOSING_ISSUE_PLAN.md) · [First archive](second_dial.json.gz) · [Closing issues](closing_issue.json.gz) · [Three preparations](relay_dial.json.gz) · [Exact replay](second_dial.py)

## How to record a negative answer

Use the [single releases](COMMON_RATES.md) on bounded Level 202, opening 1477, stock one and placement zero after jointly clearing 8192 each at 732 and 2124. Of the 520 launches, 49 give 6118 a new receipt. Its initial credit is 69. Number its new receipts from one. The grant initiating a release adds no receipt. Probe one receipt per fresh copy. Keep intake priorities separate.

1. **Ask.** On that receipt give 6118 one unit before it issues, as in the [question at 5170](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/parallel/BIT.md). It issues twice. Does 6369 pay it back before its following issue? Count a joint arrival. On the first receipt of each of 48 ordinary releases the answer is yes. Withhold the unit and in each case 6118 instead pays only 5873. On 13 copies another issue closes a negative answer. On 35 the book ends. The absence of a payment in those 35 completed simulations is insufficient for a local negative.
2. **Require an endpoint.** In the first paid archive, among 89 questions, 62 have the reply, 20 have a following issue without it and seven have no following issue at all. The seven are receipt four on 4941, 5166, 5397, 5632 and 6114, and receipt five on 5636 and 5877. The [independent control](../../../openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes/parallel/RELAY_CONTROL.md) identified this distinction. Silence alone leaves the local answer open.
3. **Supply the endpoint.** Repeat all 89. Among the two targets take the first other than 6369. Give that neighbour two units when it receives this payment. It now issues three times including a return to 6118. In every trial 6118 records at least that return and a following issue. All 62 positive answers and 20 completed negative answers persist. The seven open cases now give seven recorded negatives. The new instrument includes the prepared neighbour. Now [withhold only the unit at 6118](helper_alone.json.gz) on all 48 ordinary first stops, keeping the supplement to 5873. All 48 give a reply from 5873 alone before the following issue and hence a definite no at 6118.
4. **Change 6369 privately.** Keep the endpoint procedure. On the first new receipt at 6369 let it receive zero, one or two extra units before it issues. This can occur before the question, or on the first payment to 6369 during the question. Compare the complete pre-question journals and all delivered message fields at 6118 within each launch, cut and priority. They agree at all three settings. The [acquisition](acquire_relay_dial.py) checks the journals before advancing. The archive retains the words and input fields.

Write k for prior issues at 6118 since the joint clearance. Count the initial issue if it launched the trial itself. The table gives all cases per priority. Every entry in the last three columns is read through a following issue.

| k | Cases | Extra 0 | Extra 1 | Extra 2 |
|---:|---:|---|---|---|
| 0 | 48 | yes | yes | yes |
| 1 | 14 | yes | yes | yes |
| 2 | 14 | no | no | no |
| 3 | 9 | no | no | yes |
| 4 | 4 | no | no | yes |

**Predict it from payments.** The doors at 6118 start with 5873, 6369, 5877. Only k = 2 misses 6369 on both issues. At 6369 the first door goes back to 6118 and the other two go to collection. Its first receipt thus gives a return with every setting. The extra payments on that occasion go only to collection. On the next contact its very next door goes back to 6118 exactly when the earlier supplement was two. At k = 3 or 4 this is the second contact. Changing the private setting leaves every observable input tested at 6118 before the question intact and switches the reply in **all 13** cases.

No predictor using only that prior local record can give every answer across settings. On each switched triple even a randomized predictor confined to that record has worst-case error at least one half. On those trials 6369's own grant record is sufficient extra information. The local preparation and the apparatus together predict the answer.

## How three answers change the clock bound

Use the dates of the [five-loop comparison](FIVE_RINGS.md). Assume the echo calibration applies to the pre-question paths, including any extra issues to collection while forwarding a payment. Give 6118 the same reset on its first receipt on all 48 ordinary launches. On fresh copies ask either for the sector or for the paid answer at the chosen receipt. To infer a size for a free clock require both detectors to act on that clock alone, with fixed evolution, no intervening operation and no extra information apart from the chosen instrument. A detector which also uses the prior door at 6369 need not satisfy that premise.

Seven ordinary launches suffice for the lower bound. Use 4941, 5401, 5632, 5636, 5873, 5877 and 6114. Their sector differences force the sampled overlaps $m_j$ to vanish at all lags from 1 to 54 except 29, 39 and 53, and also at 58. Compare just these **three paid readings** with zero or one extra at 6369.

| Release | Credit | Elapsed round trips | Sector | Paid answer |
|---|---:|---:|---:|---|
| 6114 | 70 | 0 | 1 | yes |
| 6114 | 73 | 39 | 1 | no |
| 5632 | 73 | 53 | 1 | no |

They force $m_{39}=m_{53}=0$. The only remaining off-diagonal terms in the first 55 Gram matrix are disjoint pairs at lag 29. Orthogonality at lag 58 bounds their modulus by $1/\sqrt2$. Hence the rank is 55. Two paid answers cannot force this bound on the ordinary panel. Both the 39- and 53-position shifts fit the sectors, and a positive difference between observed dates is smaller than $39\cdot53$. At least one cycle separates the two dates, so the required binary labels can be assigned.

Add the fourth-stop no on 5873 at date 29. The first 55 vectors are now orthonormal. At equality the next is the initial vector up to phase. With the complete archive this same dimension bound survives error below $1/(4\cdot54^2)$ per answer at fixed dates, by strict diagonal dominance as in the [sector proof](FIVE_RINGS.md). Exact orthogonality requires exact answers.

At two extra units the bit on ordinary launches is yes precisely at the first two relative sectors. Thus the 39-position sector realization already gives both answers and the sector lower bound still applies. If a **single** clock must support all three settings the minimum stays 55. Assign the three binary labels at each visited position. The reader checks the complete table. This argument concerns separate stops on separate copies. It supplies no account of a sequence of invasive measurements on one clock.

## A failed transfer and two surviving preparations

When 6118 launches, at credit 71 it has already issued twice. On 5636 at 71 it has issued once. Both stops are one round trip after credit 70. The paid answers at zero supplement are no and yes. With the same reset and fixed detector these are incompatible in any dimension. Conditioning on whether 6118 launched permits a shift of four positions on its own launch in the 55-cycle at zero supplement. Twelve whole shifts fit. A shift of ten fits all three settings jointly. At two extra alone the 39-cycle works with shift three.

Alternatively allow only the first payer to determine the reset. Start at zero after 5873 or six after 5877 on a cycle of size 42. The reader verifies every baseline sector and paid answer including 6118's own launch. Thus the common preparation across payers matters even on the ordinary launches.

## Can the two observers use the same detector?

Use one sampled unitary, allowing different initial preparations at 5873 and 6118. First let each observer calibrate its own sector detector. A 55-position shift works for both, with all three paid settings at 6118. Now strengthen the requirement. Use one fixed sector detector giving the sector **relative to the first receipt** at each station. At 6118 include the paid answer with zero supplement. The minimum common Hilbert space dimension is **85**.

For the lower bound take pure vectors $x,y$ from the supports of the two preparations. Exact answers hold on these supports. Whenever sector labels at dates i at 5873 and j at 6118 differ, $\langle U^i x,U^j y\rangle=0$. The reader verifies that the differences $i-j$ cover every integer from $-42$ through 41. In dimension at most 84 this forces all cross overlaps to vanish. Indeed the span of any 84 consecutive translates of x contains its entire orbit by invertibility and the characteristic polynomial. Then the two orbit spaces are orthogonal and each needs at least 55 dimensions, a contradiction. A cycle of size 85 starting at positions 0 and 42 respectively works. For the separate preparation when 6118 itself launches, position zero also works.

The labels matter. The reader checks every permutation of sector names. At dimension 55 the orbit at 5873 is a full basis with sampled ray period 55. For any of the six relabellings, the incompatible differences cover all residues modulo 55. Thus no common sector detector works at 55 even with an arbitrary second reset. With **absolute** sectors a cycle of size 80 works, using positions 0 and 57, or 10 on 6118's own launch. No minimality is claimed for 80. The common-detector bound is on dimension. Orthogonal invariant subspaces can share frequencies.

## Replay and physical scope

Run `python3 -IBS second_dial.py` with the supplied archives. The reader reconstructs the words, including the closing issue and both neighbours' records in the remote test. In the native environment run the following commands to compare fresh copies without rewriting any archive.

```sh
python3 -IB acquire_second_dial.py
python3 -IB acquire_second_dial.py --close
python3 -IB acquire_relay_dial.py
python3 -IB acquire_relay_dial.py --withhold
```

The first two commands compare both service traversals at both priorities. The last two use both priorities on the ordinary traversal. In the three-setting test the full signed words at 6118, 6369 and the helper, plus the fields delivered to 6118 up to the cut, are sufficient for an independent check of the reported comparisons.

The experiment settles who can predict a local return on this preparation. Conditional on the stated clock model the three paid readings imply [zero normalized interference contrasts](FIVE_RINGS.md) at the two indicated gaps. No fringe data or independent elapsed readings were collected. The surviving explanation by a remote door is directly testable and succeeds. A claim about a field causing a gravitational clock shift still needs an independently identified source and an implication to a change of the calibrated rates on the same records.
