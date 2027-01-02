# Which clocks can the same arrivals support?

**2a and 2b · OW-27 calibration · bounded Level 202, opening 1486.** Two arrivals reverse order although each receiver has seen the same list of payers. Even a timer counting both incoming and outgoing contacts fails if it adds their durations independently of order. The result allows each flight to take a different positive time. A second test asks how much extra information is needed when the laboratory waits for clearance.

Use the [38 late choices](RELAY_DELAY.md) with reversed priority, shift, route and command zero and thresholds 113 and 118. After first clearance give 10 another 66 units. At entry 114 of this segment add n units, from 0 to 37. Let this run clear. Then give the remaining $37-n$ at 10 and clear again. Count entries continuously from the start of the segment. Write 3[107] for the 107th signed entry of 3. Match the jth payment on a directed contact to its jth receipt.

[Native acquisition](acquire_delay.py) · [Payment records](delay_trials.json.gz) · [Independent comparisons](catch_up.py)

## Two opposite arrival orders before any catch-up grant

Only choices 35 and 36 are needed. Let A be receipt 39 at 10, on ticket 21 from 23. Let B be receipt 63 at 23, on ticket 47 from 10. Use a plus sign for a receipt and minus for an issue.

| n | 10[178], 10[179] | 23[124], 23[125] | Causal chain |
|---|---|---|---|
| 35 | +23, −23 | −10, +10 | 23[124] → A → 10[179] → B |
| 36 | −23, +23 | +10, −10 | 10[178] → B → 23[125] → A |

The incoming sequences through A at 10 and through B at 23 agree between the two trials. The complete signed prefixes also agree through 10[177] and 23[123]. The next two entries at each station exchange order. The records establish this reversal before the later clearance, using just the payments.

**Clock hypothesis.** Compare copies of one preparation through the late decision, with the same initial reference events, relative placement of the clocks and conversion of elapsed intervals into common units. Use a comparison in which an issue precedes its receipt by a positive duration and local dates increase. There is no requirement of equal flights across directions, choices or tickets. A repeatable duration rule using only a given local prefix must give the same date on equal inputs in this comparison. It gets no funding marks, further detector responses or trial labels. If a clock rate or the conversion can change independently of the admitted inputs, the following exclusions need not hold. A common shift of the entire comparison is immaterial.

A clock using only the local ordered payer list at receipts would repeat both A and B dates. This contradicts their strict reversal. It matters that these clocks ignore the issues and the local funding. Observer 10 can distinguish the grants directly.

**A quantitative test including issues.** Take $D_{10}$ from 10[177] to 10[179] and $D_{23}$ from 23[123] to 23[125]. Require only that the relative date of the two starts repeat. Put $f_{35}$ equal to the duration from 10[179] to 23[125] in trial 35 and $f_{36}$ to the reverse flight from 23[125] to 10[179] in trial 36. Subtracting the dates gives

$$
 D_{10}(36)-D_{10}(35)+D_{23}(35)-D_{23}(36)=f_{35}+f_{36}>0 .
$$

At least one observer must measure a longer interval in the indicated direction. If the initial relative date drifts by at most b, the right side has an additive uncertainty at most b. In particular fixed additive durations per signed peer at each observer cannot work under the clock hypothesis. Such a rule would repeat both starts and give equal totals for the two permutations at each station. The test also excludes any order-insensitive two-entry total on those matched prefixes. An order-sensitive response can escape it.

## What clearance adds

A separate question uses a **laboratory gate**. Require all entries through the first clearance after the decision to precede the catch-up grant, with all subsequent entries later. The [acquisition](acquire_delay.py) implements this separation on copies. Using it as a physical comparison requires the laboratory to attest the separation, for example by waiting for the specified reports before releasing the funds. A scheduler count alone supplies no duration.

Let X be receipt 54 at 3, ticket 46 from 10, and Y receipt 21 at 40, ticket 21 from 23. Compare choices 32 and 33. Their complete payment books through both clearances agree byte for byte at **both** receivers, 114 entries at 3 and 44 at 40. Neither receives a grant. In trial 33 the native path is

$$
 X=3[107]\to3[108]\to10[174]\to10[175]\to23[122]\to23[123]\to40[41]=Y .
$$

In trial 32, Y precedes the gate and X follows it. At the first clearance 40 has 42 entries and 10 has 172. The catch-up grant at 10 enables its next issue, 10[173], which reaches 3 as X. Thus a laboratory that certifies Y before this grant obtains the reverse order. There is no claim of a return message from Y to 10. In fact 40[42] pays collector 42. Without the gate, the signed order alone need not put Y first.

Consequently even timers using their full signed prefixes fail on the two receivers if the gate applies and remains hidden from both rules. The smallest distinguishing report for this pair is one bit at 3 saying whether X followed clearance. Six complete signed books agree. Only 10 and 23 have different books. At 23 both record an arrival from 38 at entry 121. Entry 122 pays 40 in trial 32 and receives from 10 in trial 33. This also distinguishes these two arms. Neither report is available in the two receivers' unmarked prefixes.

## Exactly which sites need a clearance flag?

Allow each selected observer one current bit at a posting, indicating whether it is past the gate. Let its date depend arbitrarily on its site, its signed prefix and this bit. No grant amount, time of the gate or prior sequence of flag values is supplied. Under the common comparison and the laboratory gate, **3, 10, 23 and 40 must all receive the bit**, and these four suffice for the recorded order constraints on all 38 choices.

For necessity follow the same seven entries from X to Y above in trial 30. All seven are now after the gate. At every one of the seven entries its entire local signed prefix agrees with trial 33, where all seven are before the gate. The table gives the number of entries before catch-up.

| n | 3 | 10 | 23 | 40 |
|---|---:|---:|---:|---:|
| 30 | 106 | 170 | 118 | 40 |
| 32 | 106 | 172 | 122 | 42 |
| 33 | 108 | 177 | 124 | 42 |

If any site on the path lacks the bit, its matching entry has the same date in 30 and 33. Follow the path from X in 30 to this entry and from there to Y in 33. This forces X earlier than Y. But X in 30 matches X in 32 even with the bit, and Y in 33 matches Y in 32 even with the bit. Trial 32 requires Y earlier than X. This proves necessity without assuming a bound on the complexity of the date rule.

**Sufficiency and failure control.** For each identical clock input make one vertex. Impose the local orders, paired issues before receipts, and one common laboratory cut at the late choice. For each trial place its clearance vertex after all local endings of the first run and before all starts of the continuation. With the four bits the resulting graph has 2,782 vertices and admits a strict ordering. Assigning successive distinct dates in this order satisfies every inequality. With the clearance constraints removed, even the unmarked signed prefixes admit such an assignment on 2,611 vertices. Run `python3 -IBS catch_up.py` here to check both orders, the two reversals and the marked path.

These are existence results for dates with unrestricted positive transmission and local delays. The lookup uses the menu to choose its dates. It establishes no autonomous implementation, calibrated proper time, fixed geometry or gravitational strength.
