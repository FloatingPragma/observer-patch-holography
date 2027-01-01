# The same payment forecast predicts the two modular readings

[Fixed-contact follow-up](fixed/README.md) includes a measured three-valued record. It reverses the answer on the enlarged set and restores the record when repeated.

**2a and 2b · A control for the [shared transition test](../../calibration/modular/JOINT.md).** Use the same [continuation](README.md) that gives D's bill. Move the initial comparison back to P's 24th ordinary intake, before all 64 starts on each placement. Keep H's last Y report date and number and one bit from P. The remainder of the forecast uses only the prescribed extra payments and the known doors. The [check](flip.py) compares every prediction through ordinary count 128 with F deposits at D, F arrivals at P and report dates and ages at H on all 16 active releases.

At each start P reads B, whether F paid it. H reads C, whether there was **no** new Y number on the matched receipt from P. Use P's ordinary intakes 25, 37, …, 109 in each of eight openings. At start j, beginning with zero, H counts j extra payments. Read each of the next three ordinary intakes too, before the next intervention. On all 128 starts the predicted four pairs match the registered answers. Counts are in order 00, 01, 10, 11.

| P | At the start | At any one fixed offset 1, 2, 3 | Choosing the offset from B, in three copies |
|---|---|---|---|
| 662994 | 0, 16, 16, 32 | 0, 16, 16, 32 | 0, 144, 16, 32 |
| 1728332 | 8, 8, 8, 40 | 8, 8, 8, 40 | 72, 72, 8, 40 |

## Why 7/12 alone would be ambiguous

In each group of four readings there is one B miss and one C miss. If the start has B zero, take offsets 1, 2 and 3 once apiece. If B is one, take the next B miss on all three copies. Thus B always reverses. At the second placement H sees no new Y number on **112 of 192** selected receipts. This agrees even cell by cell with the proposed covariant flip, whose weights multiply the first two original counts by three and the other two by one third. At the first placement this selection gives 176 of 192. The earlier faithful joint construction already fails there.

The selection keeps the same registration but changes which contact is read. These are retrospective comparisons with supplied weights. A permutation of the original 64 equally counted starts can reverse B on at most 32 of them. Only 16 start low and only 16 can end low. This finite obstruction concerns reversible maps within that census. It allows additional memory or a larger set of preparations.

**What would distinguish the two accounts?** Fix the contact before the operation. Keep H's registration, record every attempt, and compare a separately calibrated reversible action with its inverse and an idle control on the same inputs. A fixed delay alone leaves C at 3/4 here. An actual reversible transition with the required covariance remains open.

Run `python3 -IBS flip.py` alongside `python3 -IBS check.py`.
