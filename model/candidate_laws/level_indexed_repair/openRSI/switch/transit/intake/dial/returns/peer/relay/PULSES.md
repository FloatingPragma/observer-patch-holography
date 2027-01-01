# Can two regular pulse clocks share a repeatable delay?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · q97 · seed 1477.** No, on the payments below. The test needs no common clock origin. Each observer times two successive intervals on its own clock, divides the second by the first and compares the answer with the other observer. If these particular pulses tick regularly, 131 gets **4** and 170 gets **5**. If their three matched payments take the same time after constant conversion of local units, the two answers must agree.

[Check the matches and intervals](pulses.py) · [48 further purchases](challenge.py) · [Four observers with only one pulse clock](small.py) · [The later return at 131](README.md)

## Three payments before the return

Start the [same purchases](README.md#three-events) at 18’s lifetime receipt 57, arms A, B and C. Number pulses from one after that cut, counting **all** receipts from the specified sender.

* Observer 131 marks $A_i$ when it receives from 170 for the $i$th time.
* Observer 170 marks $B_j$ when it receives from 135 for the $j$th time.

For each of these three payments the $B$ pulse closes an intake at 170. The payment leaves in its first service, within the next three issues. Match its ordinal on 170→131 in the two signed books. The $A$ pulse is the receipt of that payment and closes its intake too. Earlier receipts in the same intake are allowed. The test uses the **actual receipt** at both ends. No pulse is moved to a later close.

| At 170 | At 131 | Delay between closes |
|---|---|---|
| $B_2$ | $A_1$ | $D_1$ |
| $B_3$ | $A_2$ | $D_2$ |
| $B_8$ | $A_6$ | $D_6$ |

Example on C/0-31 and C/12-31, in local lifetime credits, the pairs are 19→28, 22→31 and 34→46. The credits change on other purchases. The three pulse matches hold on **2,664** purchases, the **321** reversals of receiving priority at 264 and **48** new purchases with six or seven buyers. These are counts of signed observations. No physical elapsed time was supplied by the replay.

## What observers can rule out

Let $a$ be 131’s duration from $A_1$ to $A_2$ and $b$ be 170’s duration from $B_2$ to $B_3$. Let $R_A$ and $R_B$ be their respective second intervals divided by their first. Compare elapsed times after constant positive conversion of units on this purchase. Offsets cancel. Each delay includes waiting and handling.

$$
D_2-D_1=a-b,\qquad D_6-D_2=aR_A-bR_B .
$$

If the delays all agree, $a=b$ in these units and $R_A=R_B$. One can check the ratio prediction even without knowing the conversion. Equally spaced pulses would give $R_A=4$ and $R_B=5$. Neither a change of origin nor a rate adjustment can reconcile the two. This exclusion uses **one direction on one contact**. An affine assignment of pulse dates respecting order alone can still exist.

**Tolerance.** With regular trains $5D_2-4D_1-D_6=b$. Thus the delay range is at least $b/5$. More generally, let $h$ bound both $|R_A/4-1|$ and $|R_B/5-1|$. This compares the mean spacing over each second interval with the first spacing of the same observer. Write $\delta$ for the range of the three delays divided by $b$. Then

$$
(5+4h)\delta + 9h \ \ge\ 1 .
$$

Indeed $a/b\le1+\delta$ and $\delta\ge (D_2-D_6)/b\ge 5(1-h)-4(1+h)(1+\delta)$. If the delay repeats, at least one observer’s mean spacing changes by **at least one ninth**. The bound is sharp for these three comparisons alone. For $0\le h\le1/9$ put $\delta=(1-9h)/(5+4h)$, $b=1$, $a=1+\delta$, $R_A=4(1+h)$ and $R_B=5(1-h)$. The three delays can be $1,1+\delta,1$. No extension of these boundary examples to all the other payments is assumed.

## A common ratio from a wider set of records

Apply the [same timing hypothesis as for the later return](README.md#the-prediction-for-131). On each purchase allow a distinct positive delay for each directed contact, repeated across its matched payments. Use the 36 resident readers within four contacts of 131, 170, 215 or 264. Let $U$ be the duration from lifetime credit 28 to 29 at 131.

The [elimination](pulses.py) writes each close as a component origin plus a signed sum of directed delays. Every closed path gives a homogeneous equation. Exact integer elimination shows that the first gap at each reader is $3U$ and the second is either $13U$ or $12U$. It also checks $U$ against the sum of the two opposite delays between 131 and 170. The [signed handoff count](check.py) supplies a positive assignment on the original purchases. It checks existence. It does not measure proper time.

| Extra buyers | Purchases | Both get $13/3$ | Both get $4$ |
|---|---:|---:|---:|
| Two | 198 | 198 | 0 |
| Three | 660 | 657 | 3 |
| Four | 1,485 | 1,458 | 27 |
| Five, selected | 321 | 291 | 30 |
| Six, new | 24 | 18 | 6 |
| Seven, new | 24 | 18 | 6 |

The original prediction of $13U$ missed three triples, exactly 44-50-71 on the three openings. We then tested $12U$ if all three of those buyers received extra grants, $13U$ otherwise. This classified the four- and five-buyer menus on the existing records. The reversal at 264 preserved all the matched close arrows on the five-buyer controls.

For a fresh test keep 0-12-29 or 5-14-31 fixed and choose three from 27-44-50-71 on each opening. Each comparison with 44-50-71 moves one grant to another buyer. The prediction passed all 24 purchases under both traversal orders. At 131 alone a ratio of 4 could agree with regular pulses. **At 170 the alternatives still differ**, 4 under the repeated delays versus 5 under the regular pulses. An independently calibrated interval or phase reading over the three stops would decide this comparison. The theorem does not choose which timing assumption holds in nature.

## Can the observers identify the shorter interval?

On the [24 six-buyer records](six.json.gz) the two observers can each infer the predicted class before their own third pulse in the table. The following comparisons were selected **after** inspecting the 24. The measurements are the delivered credits. Calling either class a duration still needs the wider delay hypothesis.

* At its receipt 32, 170 has heard exactly 39 from 131 on all six short cases and none of the eighteen long ones.
* At its receipts 35, 37 and 44, 131 has heard respectively 22, 25 and 32 from 170 on the same six cases and only those six.

In particular compare A/0-12-27-29-44-71 with B/0-12-29-44-50-71. The two ordinary signed prefixes of 131 through $A_6$ agree entry for entry. At receipt 44 the incoming mark from 170 is 31 in the first and 32 in the second. The matched payments predict $13U$ versus $12U$. The mark is read before $A_6$. This example compares two openings and claims equality only for the stated signed prefixes.

**Test after selecting the marks.** Freeze both rules. [Reconstruct](earlier.py) each delivered credit by following signed payment ordinals back to the latest reachable receipt of the reporting observer. The rules separated all 60 shorter intervals from the 2,604 others on the earlier purchases. Those purchases had been used for the duration study. The reconstruction uses their existing signed words.

On 2,343 of those purchases (two through four buyers) the [existing registrations at 131 and 170](../../../radar/README.md) also permit a [direct check](challenge.py). Both registered decisions identified the same 30 short cases with no false positives. On the remaining 321 five-buyer purchases this pair of marks is inferred from the signed records. The registered pair there was 264 and 131.

For a [new test](seven.json.gz), keep either 0-14-25-31 or 5-12-29-46 fixed, then choose three from 27-44-50-71. Predict that both rules fire exactly six times, on 44-50-71. Repeat both service traversals. On all 24 purchases the **directly registered** marks gave the two predicted decisions and agreed with the reconstruction. The three payment matches also held. The repeated-delay proof gave $3U$ then $12U$ in those six and $3U$ then $13U$ in the other eighteen.

There are two distinct predictions here. From its mark 39 at credit 32, 170 can predict which three reports 131 will have at credits 35, 37 and 44 on the tested menu. Conversely the three readings at 131 predict whether 170 has 39 at 32. Each answer is available before the third matched event **on that observer’s own clock**. Neither claim orders the two observers’ decisions relative to each other. The predicted duration additionally requires the delay premise. All the timing equations may use later records.

## Could 131 test regular spacing without a second pulse clock?

On C/0-31 and C/12-31 use only pulses at 131 that are the sole receipt of their intake. Keep their ordinal among all the payments from 170. Pulses 7, 8, 10 and 11 occur at credits 49, 52, 58 and 61. Two paths have the same six directed contacts.

* 131[49] → 96[83] → 131[50] → 168[32] → 131[51] → 170[40] → 131[52].
* 131[58] → 96[95] → 131[59] → 168[39] → 131[60] → 170[47]. Then 170[49] → 131[61].

With the same delay on each paired use, the second gap exceeds the first by precisely 170’s positive interval from 47 to 49 in common units. This contradicts equal spacing at 131 alone. If 131 instead records equal gaps, at least one of the six directed delays must fall by at least one sixth of that extra wait. This last statement follows by summing the six changes.

Four observers suffice here and are necessary **for this restricted test**. Take connected sets of resident readers containing 131, using the matched payment graph with directions forgotten for connectivity. Keep repeated delays only within the set. Require the inherited causal order between its matched closes, including paths via omitted readers. Place the seven single-receipt pulses of 131 on their original ordinal grid. Leave the other pulse dates unconstrained by that grid. The [exact rational assignments](small.json.gz) verified in [the replay](small.py) satisfy those demands on every set of one, two or three readers, respectively 1, 3 and 9 sets per purchase. This minimum does not apply to the first test, which asks for both pulse trains.

## Reproduction

With Python 3.10 or newer, run `python3 -IBS pulses.py`, `python3 -IBS challenge.py`, `python3 -IBS earlier.py` and `python3 -IBS small.py` here. Run [`check.py`](check.py) for the positive assignment and priority comparison on the earlier purchases. The [native acquisition](six.py) uses NumPy and the reference build tools. Run `python3 -IB six.py` to compare both traversal orders with the retained archives. The optional `--record` creates only a missing file.
