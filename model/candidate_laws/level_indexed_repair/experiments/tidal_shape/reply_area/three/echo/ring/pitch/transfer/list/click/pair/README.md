# When can 8 and 3 read the phase without asking for a scan?

**2a and 2b · Bounded Level 202, unmodified 1486 opening.** All forty readings occur unambiguously in the long quarter-chance books. Some readings remain ambiguous however far the two readers continue. Even all seven signed books can miss one intermediate step.

[Replay the ambiguous readings](https://ldc.floatingpragma.ai/?view=openwave&experiment=missing-mark) · [Compare three clocks](../passive/README.md)

Use the dial value just before mark t that a scan starting there would return. It starts at 37 and advances by 29 plus the next grant bit modulo 40. The preparation gives the initial doors and a full sponsor payment from 19 at each mark through the tested window. Observer 8 uses its two channel indicators from 21 and 3. On every issue to 3, match by directed ordinal. Observer 3 reports two things on this receipt. How many separate intakes from 10 intervened since the previous receipt from 8? Did 10 also pay it in this same intake? Count from the opening before the first receipt. Finish on such a matched intake. Neither reader sees the grant list. Comparison may happen later.

The [reader](passive.py) tries both grants at each step. Its 92 cases keep six door positions, three pending excess counts and the number of intervening intakes. At each mark retain the cases that explain the prefix. Independently work backwards from all possible endings using the later observed letters. Intersect at the mark in question. This produces exactly all compatible dial values because any two paths meeting in the same case concatenate.

* At the last matched mark the answers span at most four steps on the cycle. At every earlier mark they span at most **three steps**. Thus four consecutive values always suffice once a later matched intake is available.
* After 64 marks the possible prefix sets are unchanged as a family from one length to the next. Each of the 40 values is the **only** answer for some record ending within 15 more marks. Fourteen more give just 39 possible singleton answers across the records. This is an existence bound. It does not guarantee success in every record.
* The [original books](../../records.json.gz), reconstructed at 3 and matched to the seven-book digests, give 41,515 unique readings across all forty values in the 64 long quarter-chance lists. At half chance there are 49,832 across 34 values. Use marks 65 through just before the last matched mark, ordinary priority. The laboratory can check every set against the list after decoding.

## What more records cannot resolve

In the first six opportunities grant at any three and then skip twice. All twenty patterns give the same two signed books and end in the same case. The fourth mark admits exactly 4, 5, 6 and 7, so even identical future choices cannot improve the bound. In a separate control compare 1110 with 1101. Each of the seven signed books agrees after four marks and the counting cases agree. The dial before mark four would have read 7 and 6. The third issue at 23 goes to collection in both trials. No recorded contact fixes which of the two opportunities paid for it. The ambiguity concerns where a hypothetical intervention would start. The two actual records agree.

## A comparison that works every time

If the laboratory supplies a stretch with no further grants at 23, 8 can read its starting dial value from **20** more marks. The pooled comparison needs **19**, using 3’s reports through the last matched receipt within that stretch. No changes to the sponsor or scan payments are needed. Check all reachable cases by grouping their quiet continuations. Even retaining the full preceding comparison, one fewer mark admits both 9 and 10. Try grants at 8 and 10, then add one at 9 on a second copy. Stop grants after mark 10. At mark 29 the two copies agree at 8, but 3 reports zero and one intervening intakes from 10. At mark 30 only the second copy pays 8 through 3.

Run `python3 -IBS passive.py` for the finite tests, add `--archive` for the original lists, or run `python3 -IB passive.py --native` for all 96 control releases, both priorities and traversals.
