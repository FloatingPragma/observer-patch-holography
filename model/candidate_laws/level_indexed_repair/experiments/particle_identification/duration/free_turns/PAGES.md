# A clock report that survives the relays

**Observer 44 can tell which of two replies reached 5 first.** On the second payment from 27, it reads a page with author 5 and credit 163. The pair named by that page tells 44 which reply won. With one fewer source label the page it retains always says 44 at credit 76. The extra label lets the original time stamp through.

This uses level-indexed repair v0.1, the bounded Level 202 patch, seed 1477, on the [weighed source account](SOURCE.md). The final law remains open. The labels are supplied at a settled cut. The ordinary law handles every later transfer. The comparison establishes delivery of a clock report. Its conversion to a duration uses the [two-return calibration](TWO_CLOCKS.md).

## 2a · Why the report matters

In the [single-purchase experiment](TWO_CLOCKS.md), change the earlier buyer from 307 to 21, then buy six at 10. The entire signed books at 27 and 44 agree. At both intakes of interest the latest peer marks known at 44 also agree. They are 156 and 161 on the first, 159 and 164 on the second. Yet the records at 5 distinguish the two paths. Its first receipt comes from 12. It pays 14, then hears either 0 or 14 on credit 163. The earlier purchase changes that order. The two paths give six and seven returns under the same calibration.

**New comparison.** On separate copies of the common account, place one grant each at 21 and z, or one each at 61 and z. When the addresses agree buy two there. Settle, then buy six at 10 and settle. Use each of the 272 earlier addresses for z. The [peer plan](PEER_PLAN.md) specifies how we set aside the combinations which touch the 20 stations of the original path's past before the later purchase. There were 375 retained settings. Interchanging 21 and 61 gives the same purchase twice, leaving **374 distinct funding vectors**. Of the 191 shorter cases, 190 have 21 as the first named address and one has 21 as the second. All 184 longer ones have 61 as the first address. These comparisons do not constitute independent samples or establish transfer to other source classes.

| At 5 on credit 163 | Latest mark of 0 at 5 | Calibrated duration | Settings |
| --- | ---: | ---: | ---: |
| 0 replied before 14 | 159 | 6R | 191 |
| 14 replied before 0 | 156 | 7R | 184 |

The mark of 0 carried to 44 on its second intake also separates these particular cases, 159 against 160. That rule fails on the single-purchase controls above. A different pilot placed one bit at 19 and another at 34. Each bit on the second payment to 44 correctly signalled all 191 shorter paths, but both gave a false short call on the earlier purchase at **61 and 36**. A mark of origin alone left a tie.

## 1 · Why two bits lose the writer

Start at the common settled cut with empty pair pages and no labels. Place a different single bit at each of two stations. Use the law's [receipt operation](../../../../service.c). Each payer sends its labels and pages. The receiver takes the union. On reaching exactly two labels for the first time, it seals its own page for the pair before copying any still missing pages.

No station can copy the pair while it has fewer than two bits. A sender with the page also transmits both bits. The receiver thus reaches the pair and writes its own original before copying. A station that already has the pair keeps its original. Induction over the matched payments shows that with only two bits **no receiver can retain another writer's page for that pair**. This assumes empty initial pages, single-bit sources, permanent unions and the ordinary order of operations. Other messages remain possible.

Three bits suffice here. A recipient can jump straight to three and copy an existing pair page intact. This proves the minimum number of distinct bits for remote retention in that class. It makes no claim about the fewest bits needed to distinguish the two preparations by other means.

## 2b · From credit 163 at 5 to credit 76 at 44

On a fresh copy supply bit 1 at 5 and bit 2 at 0. In the comparison also supply bit 4 at 14. Do this before the two earlier grants. Keep the labels and pages through both purchases. No controller writes the clock answer into a packet.

* **0 replies first.** At 5 the two bits from 5 and 0 meet on credit 163. Station 5 seals that page. The reply from 14 supplies the third bit. The payment to 12 carries all three and the page. The page survives 12 → 27 → 44 with its original author and credit.
* **14 replies first.** Now 5 seals the page for 5 and 14 on credit 163. It receives the third bit from 0. The page that reaches 44 names the other pair.

The [first page test](PAGE_PLAN.md) checked the original for 5 and 0. In the shorter class the copy at 5, 12, 27 and 44 reads 5 at 163. In the longer class that page is empty. The second payment from 27 to 44 carries the same three bits in both. With only 5 and 0 marked, 44 seals its own original on credit 76 in both classes. Native settlement with both service orders and a separate reconstruction following individual issues and receipts agree on the page. The [complementary test](POSITIVE_PLAN.md) reads the second pair too. In the longer class it carries 5 at 163. In the shorter it carries 14 at 158.

### What 44 can read without the preparation label

Take the second receipt from 27 after the common cut. Count back from the end of that intake to that receipt. Compare the two pages at the end of the intake. The three-return case has one later receipt in the same intake, so the book gives credit 79 and the completed intake gives 80. The other cases end on the receipt of interest.

| Receipt credit | Only pair stamped by 5 at 163 | Inferred span | One earlier purchase | Two earlier purchases |
| ---: | --- | ---: | ---: | ---: |
| 76 | 5 with 0 | 6R | 1 | 191 |
| 76 | 5 with 14 | 7R | 195 | 184 |
| 79 | Neither | 3R | 204 | 0 |

All 775 primary settings agreed. The two panels reuse known paths. The new comparison concerns what the reader receives when the marks are supplied. Applying the duration model to the marked accounts assumes the same delays for unchanged local passage arguments. The ordinary and marked replays agree on signed contact order and native peer marks. An independent physical duration is still open.

### Limits of the detector

Outside the primary domains, the 0 and 5 page alone missed eleven of the thirteen shorter paths in the two-purchase panel. The full detector on both panels together made 21 calls with a comparable path, all correct, and abstained on twelve more calibrated paths. On 30 settings neither specified path applied and it abstained. On another 250, a preliminary purchase already used the contact from 27 to 44. There were 42 calls of three returns in that group. Their endpoints straddled separate purchases. The calibration does not date the laboratory wait. These calls have no established duration.

A check found after scoring removes those 42 calls. Require the first payment from 27 to arrive at credit 76 for the three-return class, and 74 for the other two. This preserves the 775 primary calls and the 21 additional comparable calls. The guard has not been tested on new preparations.

## Replay

Run the checks with `python -IBS` and the listed reader. Use `python -IB` and the acquisition in the native environment to repeat both service orders. The page experiment pauses only to read a completed intake. It never uses the number of service passes as elapsed time.

| Books | Native acquisition | Reader | SHA-256 |
| --- | --- | --- | --- |
| [Peer](peer.json.gz) | [peer.py](peer.py) | [page_read.py](page_read.py) | `15ac7cdcd3be696cd5423ec882d6e04e094e423c7a7328daa042729f58d58950` |
| [Two and three labels](clock_pages.json.gz) | [clock_pages.py](clock_pages.py) | [page_read.py](page_read.py) | `1dda5d193be1d3b36f8a581866ac2d61bd27f68703659bc3d7a5dad8964d9794` |
| [Both page readings](positive.json.gz) | [positive.py](positive.py) | [positive_read.py](positive_read.py) | `41e9600672d70680f982769073b50734c85db45e465fbc170525169f61a41ac6` |
