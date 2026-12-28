# Observer 45 reads both clocks on one returned ticket

On this bounded Level 202 preparation, observer 45 can open one reply and tell how many receipts observer 66 counted before replying. Observer 45 always counts **one** new receipt at home. Observer 66 counts **two, one or zero** depending on how many extra units its apparatus releases on hearing the request. The two observers can keep different clock origins and rates.

| Extra units released at 66 | 45 sends request | 66 receives request | 66 issues reply | 45 receives reply | Dwell on 66’s clock |
|---:|---:|---:|---:|---:|---:|
| 0 | 1911 | 1946 | 1948 | 1912 | 2 |
| 1 | 1911 | 1946 | 1947 | 1912 | 1 |
| 2 | 1911 | 1946 | 1946 | 1912 | 0 |

Every row holds with the truthful, inverted and disabled reporter at both source settings 2 and 11. Those are eighteen exposures on the seed-1500, stock-four, reverse-priority slice. The starting conditions are those of the [direct echo](../shared_echo/README.md). The granted units, reader enrollment and passive query tags are laboratory preparations. Distances, seconds and a shared time axis would require further calibration.

## What 45 actually reads

**2b · Observer agreement.** The existing service reserves two places for clock readers. A swap of two whole triangle addresses enrolls original homes 66 and 45 in those places. Their physical addresses, paid doors and priority orders are preserved. At 66 the direct clock mark in request (45,0,639) says 45 issued at 1911. On reply (66,2,651), 45 reads its own receipt credit 1912, its previously issued mark 1911 returned by 66, and 66’s issue credit in its local front and direct frame. This works with the original passive labels, whatever the response power. Those outgoing marks alone leave 66’s receipt date unknown to 45. [Native service](../../../service.c) · [Clock journal and witness export](../../../engine.py)

A separate tagged exposure puts 66’s receipt date in that same reply. It clears the three opening passive tags so the experimenters can reuse them, and retains the original reporter protocol. Before the probe, 45 mounts a fresh request tag (bit 1). At 66 the instrument keeps the single reporter bit if one is already present, or mounts bit 2 if its local mask is empty. When 66 hears the request, the service seals the first joining of these two tags as a page carrying the writer’s identity and its current credit, **66 at 1946**. Immediately after 45 actually sends ticket 639 its local apparatus sets bit 4. That extra bit prevents 45 from writing a rival page when the reply arrives. Its queried page slot is empty immediately before 651 and holds **66 at 1946** immediately afterwards. The two peer dates are thus both readable in 45’s book on 651. The independent decoder accepts only the page authored by 66. The four dates are fields of the observer apparatus, including its retained page and clock frame. The compact byte for one paid receipt records the door and labels. [Registered protocol](PLAN.md) · [Observer-only decoder](read.py)

The four instruments replay the same complete ordered door histories at all 6,426 working registers up to opening clearance. On each source exposure the same 1,185 registers participate, with every paid door code matched against the earlier source books and the reporter payloads checked on the archived perimeter. Removing the three reused passive bits preserves the reporter bits. For each echo, the ordered issued and received door codes including the initial local credits and debits of every participating home match across four instruments. The tests cover the continuing histories through clearance. They establish the same mechanical histories on these runs. The opening-label change means the guarded page results belong to those separately identified tagged exposures. [Measurements](stamps.json) · [Native acquisition and checks](stamps.py)

## Why the controls matter

* With the readers moved and the original labels retained, 45 gets the genuine remote issue mark on 651. The queried page does not supply 66’s new receipt date.
* With a fresh bit at each end and no guard, active reporting in setting 11 puts a third tag at the meeting. The service never writes the proposed pair. In the other settings it does write **66 at 1946**, but on most returns 45 writes **45 at 1912** into its own page slot before the copy can enter. Only two of these eighteen controls deliver the requested page to 45.
* In all eighteen guarded exposures the queried page is born at 66 on 639 and received at 45 on 651. Setting 11 with a live reporter uses that reporter’s existing bit at 66, so clearing the reporter for the rerun is unnecessary.

### What the next acknowledgment establishes

On the next direct ticket (45,0,640), 66 records an acknowledgment at credit 1949 in all eighteen guarded exposures. The two observers’ retained pages both read **66 at 1946**. On ten unguarded exposures 66 registers exactly the same acknowledgment at 1949 even though 45 actually retained **45 at 1912**. In those ten cases 66 sent the correct page, but a local page at 45 took precedence. All six unguarded exposures in which no page was born have no acknowledgment.

The native return rule tests whether the previously offered page still agrees with 66’s own page on receiving a direct payment back. Filled pages keep their first entry. Consequently every nonempty offer agrees with the sender’s own later entry while that rule is in force. The next direct return therefore stamps the offer independently of which page 45 retained. To establish what 45 learned, check its retained author and credit, or prove a receiver-side acceptance condition. The guarded instrument supplies that condition on its tested preparations. This limits what one can conclude from the acknowledgment field of the existing witness export alone. [Service comparison](../../../service.c) · [Independent implementation](../../../reference.py)

An independent replay also found unequal pages on two original standard preparations, without the laboratory tags. On whole Level 4, nine of ten acknowledged pairs have equal retained pages. For pair (1,4), Ada’s page says Ada at 55 and Bea’s says Bea at 56. On the bounded Level 202 slice, four of six acknowledged pairs have equal pages. Pairs (0,1) and (0,4) differ despite the corresponding acknowledgments at Ada’s credits 68 and 65. The replay checks each original release fingerprint and matches the return ticket and compares both retained pages at clearance. Receiving the nonempty offer fills any empty slot at Bea, and a filled slot keeps its original. The comparison therefore also holds at acknowledgment. [Standard preparation receipts](standard.json) · [Acquisition](standard.py)

These are elapsed counts on two specified local clocks. For example 66 can count two during a round trip for which 45 counts one. The observed overlap and order constrain how a proposed clock calibration can assign times to the two journals. Subtracting those dwell counts to infer light-travel time would require such a calibration. The full half-credit bound still uses comparisons across both notebooks. A mirror test in which 45 seals its receipt on 651 and 66 learns that page on 640 would let 66 test the bound locally. That experiment is open. The observations measure neither a proper length nor a source-induced change of area. [Half-credit resolution test on the same echoes](../shared_echo/README.md#a-half-credit-lower-bound)

## Replay

From this directory run the local decoder and then the native reacquisition. The latter requires NumPy and the reference service compiler.

~~~sh
python3 -I -S -B read.py
python3 -I -B stamps.py
python3 -I -B standard.py
~~~
