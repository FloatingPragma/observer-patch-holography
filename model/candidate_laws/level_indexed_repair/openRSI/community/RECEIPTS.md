# The extra bit on C's own clock

**2a and 2b · [Two released openings](../switch/aperture/README.md) · [Predictions from the trees](TREES.md) · [Focused replay](receipts.py)**

Just before A's entrance **10,845** in both openings, C has received **2,177** payments. Its last 31 receipt and issue pairs agree byte for byte. C's next older receipt came from root 14 in the first opening and from B in the second. That one additional reading distinguishes these two histories.

On the two complete tours, both A and C identify their opening at **every** scored cut from eleven branch answers. A second prediction, whether the adjacent root last paid the reader, agrees with the root's own book from just **two** local receipts. A single receipt mark can give either answer. All 1,224,780 endpoint comparisons passed, with two endpoints at each of 612,390 matched entrances.

## What each endpoint read

Use the 17,200,000-unit releases at 1. A is 3 and C is 5. Mark each receipt with one for the local root, 10 at A or 14 at C, and zero otherwise. Use only the prefix before the matched entrance. For the root's return answer, ask whether either of the two newest marks is one. The counts below use the root's last issue as the answer key.

| Opening | Entrances starting at 8,193 | Root 10 paid A | Root 14 paid C |
|---|---:|---:|---:|
| First | 309,894 | 85,596 | 100,650 |
| Second | 302,496 | 97,896 | 83,895 |

The replay also verifies all four splits by the endpoint's last door in the [predicted table](TREES.md#predictions-on-the-two-preparations). Thus the endpoint conditional entropy differences there use the observed counts.

**Which opening?** When the reader pays its root, the next receipt gives one branch answer. Score one for a return and zero for another sender. The last eleven such answers with a subsequent receipt present in the book identify the opening. The [classifier](receipts.py) uses the twelve words from the first A branch. Membership means the first opening at A and the second at C. At each endpoint the other opening produces 29 distinct words. The two sets are disjoint on the tours.

The same test works on receipt marks alone. The most recent one fixes the alignment. Take every third mark on that alignment. With 33 marks this gives eleven answered sends directly. At a **cleared** cut 32 marks suffice. When they give only ten answers, the last issue went to the root and no return occurred before clearance. Append zero. The replay checks both conventions separately. A silent interval during a trip does not certify a loss.

## Where shorter readings agree

In chronological order the sole shared ten-answer word is `0101001010`. The sole shared 31-mark suffix is `0000010000010000000010000010000`. These occur together at matching entrance numbers across the two openings. The extra bit in the final two columns precedes each shared suffix.

| Endpoint | A's entrance | Prior local receipts in first, second | First bit | Second bit |
|---|---:|---:|---:|---:|
| A | 11,422 | 15,330 and 15,705 | 0 | 1 |
| C | 10,845 | 2,177 and 2,177 | 1 | 0 |

These bounds concern consecutive binary histories on these two tours. The control at C also keeps the local count and the last 31 issue choices. C can maintain the history without knowing A's entrance number. Matching the two books is retrospective. These repeated comparisons give no number of independent trials or duration in physical units.

## How the cuts were matched

Run `python3 -IBS receipts.py` here. The [service replay](../switch/aperture/books.py) supplies trip clearance and checks the decoded archives. This separate test pins the compressed bytes with SHA-256, streams the hash in 64 KiB blocks and extracts only the pages for 3, 0, 5, 10 and 14, at most 1,100,000 bytes per page.

* [First archive](../switch/aperture/tour1.gz) `838c425bf64fdd3bfc54d777afcde2b434fa2971a002b511e55cd0b6dd0d6d83`
* [Second archive](../switch/aperture/tour2.gz) `2806cb427671a6ebad783116b829e73d2bcdcf52b23d5e1e93aea57e8583033d`

A's receipt from P delimits each prefix. Count its issues to B on that prefix. After that many entries from A, all excursions below B have cleared, so B's prefix ends just before its next receipt from A. Apply the same rule from B to C and from each endpoint to its root. The replay checks matching totals in both directions and the local issue cycles. Only the matching procedure uses the next delimiter. The endpoint predictions use earlier local readings. No new native run or feeder simulation enters the check.
