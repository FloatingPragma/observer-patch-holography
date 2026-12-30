# Can two groups find the missing unit and the extra one?

**A missing unit changes the first payments. An extra unit can leave every payment unchanged while its station is already paying all three doors.** On a Level 202 patch with traffic all around, both groups found the shortage in all eight tests. They located the extra unit in two of the eight at the first comparison.

[Leaving room for one more payment](RESERVE.md) breaks the six ties with a supplied return instrument. A third group checks the effect on its own receipts.

This is unmarked **level-indexed repair v0.1**. The final law remains open. Here a shift means removing one unit from one opening and adding it to another before service. Its ends are a donor and a recipient. We test recognition of this joint difference. The preparation supplies no trajectory between them. [Plan and controls](JUNCTION_PLAN.md#disjoint-reporters-in-ordinary-traffic) · [Payment reader](paired_stock.py) · [Partial records](paired_prefix.py)

## 2a · Two groups with different evidence

Use the [calibrated meter](JUNCTION.md#2b--reading-a-single-release-without-a-challenge). Group A contains the 36 stations with nonzero stock coefficients. Group B contains their 49 working neighbours. Each group combines its own compact records and knows the contact lists. The laboratory supplies access to those reports. No grant addresses, opening directions, repair dates, marked payments or paired blank enter either answer.

Put four units at each of the 85 stations. Allow one shift between distinct members of A with three working doors, or no shift. There are 33 eligible stations. Start service on the even lane. Other stations can affect later traffic.

**Read the donor.** At A stop at each first receipt. Exactly one issuer used just two doors instead of three. Its unused door identifies a missing receipt at B. Independently at B stop at each first issue. Every B station pays on its first opportunity. Its earlier receipts therefore show precisely which A contacts paid it on their first visit. The missing contact identifies the same donor and door. With no shift neither group sees a gap. All B stations pay all three doors on their first visit, so A always has a receipt to stop at.

**Read the recipient at clearance.** At each eligible A station count issues less receipts. Since the station still has its last resident, the result is its initial surplus above one. B can compute the same number solely from its own opposite entries on the three contacts. The donor gives two, an ordinary station three and the recipient four. The difference between the recipient and donor coefficients gives the change modulo three. Even if those coefficients agree, both groups see both addresses.

This comparison uses original records. The [earlier two-group survey](../neighbourhood/panels/ordinary/README.md) instead measures the absolute settled residue with fresh payments.

### What the second group needs for a general deposit

Start each of the 85 with one resident. Let \(N\) count grants there, \(Z\) those at the 49 relays and \(M\) those at negative stations. B reads \(Z\) from its own balances and \(M\) from the reverse balances, since every negative station has three working doors. The sign is

\[
(N-Z-M)-M=N-Z-2M\pmod 3 .
\]

Thus a known batch size modulo three suffices. On all 618 earlier [single and triple releases](junction_region.json.gz) this agreed with A. For the shifts \(N=255\) throughout. The address readings on the 33 sites do not require \(N\).

The only collecting doors at A are at 32676932, 33358340 and 33360932, all positive. Start each at four facing its collector or at three facing the following door. In both cases it pays both working neighbours and ends the visit with one resident facing its collector. The collector records no receipt in a working book. All eight choices gave identical books outside the three, at each priority. The signs ranged over all three values. A relay-only reader therefore needs at least three possible additional messages in the worst case when the batch size is unknown.

## 2b · Detecting the recipient before clearance

A station proves it started with at least five as soon as its issues exceed its receipts by four. Could its three neighbours establish this without its book? The neighbours need to know which receipts could already have funded which payments. A silent visit leaves no timestamp.

The [reader](paired_prefix.py) tests the ordinary opening of four units at each eligible station other than the identified donor. It uses only the first 180 available entries per reporter. This limit was chosen after inspection of the first experiments.

1. Try all three initial directions at the hidden centre. It has three spendable units. Its first visit pays each door. On later visits it pays up to three in cyclic order from the available surplus.
2. At each reporting neighbour, count three initial spendable units plus receipts less issues in the prefix already consumed. The next uninterrupted group of receipts must be a single intake. Any nonempty intake forces an issue before the next intake. Check which of these receipts came from the centre. Also allow a silent visit consuming no entries whenever neither an incoming payment from the centre nor a spendable unit requires an entry.
3. The next issues of the reporter are fixed by the available surplus, up to three. Check their entries and return any payments to the centre. Allow arbitrary other incoming traffic consistent with the words. If a prefix runs out, leave that alternative possible unless another report already contradicts it.
4. If the test still ties, take the smallest other eligible centre sharing a reporter and include its two other neighbours. Allow all three directions and two, three or four initial spendable units there. Require the common reporter to read both on the same visits.

Each option tracks only directions, available units and positions in the five or fewer reports. Repeated configurations have the same possible continuations. Every actual run with the proposed funding traces an allowed path by induction on visits. Exhausting the options rules out that funding. A surviving option need not describe a complete sphere. The first comparison already excludes a shortage at that centre. Under the one-shift preparation, rejecting four units therefore identifies the station with five.

### Empty exterior

With all other stations vacant, test all \(33\times32\) ordered shifts and a blank at each of two receiving priorities. At fixed donor all 32 choices of recipient agree on both first reports. At clearance both groups identify both ends in all 2,112 shifts. The sign changes are 1,032 zeros, 540 positive and 540 negative. Neither blank gives a detection.

On those same runs, A's local spending test identifies all 2,112 recipients within 180 entries. The three-neighbour exclusion succeeds in 2,018. Five neighbours cover the remaining 94. These are counts on the discovery data. The tests share preparations and are not estimates of accuracy on new backgrounds.

### Traffic beyond the patch

Keep the same 85 reporters. Start the surrounding working stations with four units each. Use two new openings, seeds 83601 and 83602. Keep the donor and recipient choices from the [plan](JUNCTION_PLAN.md#recognizing-the-extra-unit-before-clearance) hidden from both groups.

In the first 84 half-services both groups recover the donor and the missing contact for every shift. Only one of the four directions gives a recipient on both openings. When 32674326 loses one and 33358336 gains one, station 33358336 reaches 48 issues against 44 receipts on seed 83601. On 83602 it reaches 42 against 38. Both times the decisive payment goes to 33358343. Without that station's book, 33363969, 33358343 and 32670721 independently locate the excess from their combined reports. Both blank openings give neither a gap nor an excess.

These windows use the physical Level 202 chart. The interpretation extends to Levels 12 through 202 for the same openings in the region. All addresses of homes used are inside a single Level 12 root face, the reciprocal doors agree there and none is exempt from collection by a special address. One half-service can transmit an influence across at most one contact. Every retained register lies within 14 contacts of the centre. The two comparisons use radii 100 and 106 for 84 half-services and 176 and 182 for 156. In each case even the smaller radius exceeds the prefix length plus 14. The records therefore agree with the corresponding complete spheres for any continuation of those openings outside the measured region. These are local computations. They do not sample the distribution of such preparations, establish a length scale or constrain larger collective excitations.

### Why the first comparison can miss a shift

In the surrounding stock-four test assume the donor is known and every other candidate starts with four except one with five. Fix the opening directions for the argument. Compare only the payment histories, excluding any direct stock reading. By a specified acquisition cut each eligible centre has had the same number of payment opportunities. The following is a statement about what even the complete collection of these histories can establish by that cut. The readers never use the number of opportunities.

* If any station spent four beyond its receipts it is the recipient.
* Otherwise the recipient paid three on every opportunity. A first shorter visit would have left one resident and hence a net expenditure of four. This includes a silent visit. If the threshold was first reached in an earlier full visit, the earlier book would already show it.
* Remove the extra unit from this station and give it to any other eligible station that also paid every door every time. The original recipient still has enough at every payment, since it never exceeded three net. The replacement cannot pay more. Induction therefore gives the same payments, receipts and turns everywhere. Any eligible site with a short visit is impossible as the recipient.

This gives the exact ambiguity among the 33 sites at a fixed acquisition cut. It concerns a change to the opening. It does not erase the difference in funding logs or in what a separate instrument might read.

For the other six shifts we predicted a second opening with a different sign and the same payments. For donor 33358336, swap the recipient from 32674326 to 32674318. For donors 32674318 and 32674404, use 32674326 in place of the other member of the pair. All six changes agree on all 85 books through 84 half-services. Extending to 156 still leaves the complete books through that cut identical. This holds even when the readers use every available entry. The number of indistinguishable destinations falls from 24 to 18 for donor 33358336 and from 23 to 17 for the other two. Thus the later records constrain a change that the first reports missed, without yet locating it.

## Reproduce

Run these commands here with Python 3.11 or later. The readers use the standard library. The native acquisitions require NumPy and a C compiler.

```sh
python3 -IBS paired_stock.py --replay
python3 -IBS paired_prefix.py --all
python3 -IB paired_stock_run.py
python3 -IB paired_window.py
python3 -IB paired_window.py --extend
```

The [first acquisition](paired_stock_run.py) repeats every settlement with vacant exteriors of 14 and 19 extra layers. The archives agree byte for byte. The independent replay reconstructs every unmarked entry including payments outside the 85 stations. The [full-stock acquisition](paired_window.py) reverses traversal on the second region in each pair and carries both to clearance. Only the interior records through the stated cuts are compared. The ten early comparisons also repeat inside the longer runs.

| Uncompressed archive | SHA-256 |
|---|---|
| [Empty exterior](paired_stock.json.xz) | `0e6d7252d9c8edea2fe436e4c0e8144c47900923b3bb848d91bb70491499fe04` |
| [First comparison](paired_window.json.gz) | `dee4340675f1e5246d5f5e67d41b5c903143456e54fdbbc046fa75ce871829bb` |
| [Later comparison](paired_later.json.gz) | `c70acf0da5f890c57c60ca50833333ba93cd731560fffc0621e5770a7fb05e2c` |

A shift in a calibrated preparation need not occur spontaneously or persist as a travelling object. A local credit measures receipts. Converting it to proper duration still requires independent calibration. These observations supply no electric deflection, spin or rest energy.
