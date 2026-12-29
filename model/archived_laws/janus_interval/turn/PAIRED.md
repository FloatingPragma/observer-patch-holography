# Can a clock keep its rate during an active return?

**Yes, on the four tested launches.** The angular readings survive sending and receiving. A sender can also distinguish a short route with a wait from a longer prompt route if it sends early enough. The first changed reply alone cannot do it.

This is a new apparatus for the [turn variant of Janus Interval](README.md). Janus remains the reference and the final law is open. The apparatus changes the orientations of questions. It retains their axes. Every duration below counts local operations. The supplied contact chart and instrument still explain the readings without assigning a physical length or a gravitational source.

[Instrument](orientation.py) · [First test](PAIR_PLAN.md) · [Return test](RETURN_PLAN.md) · [Later reports](LATE_PLAN.md)

## 1 · What is available without disturbing the clock?

The [first apparatus](ECHO.md) changes the very actions that count the interval. Require the new one to preserve every first sign, question axis and signed direction in a matched run. Require every pair of question orientations to remain independent and fair, given the past, axes and message under the ideal draws. Keep one new bit reliably readable from the triple.

Reversing a Janus request $q$ keeps the pole weights and the first sign. It reverses the second sign and verdict, so the signed direction and every later angular prediction are unchanged. Compare each question with the previous one in the same slot. A negative dot product gives one bit and a positive dot product gives zero. No two ports are orthogonal. Call the parity of the three bits $b$, with zero at opening. Both direct readers have the two words needed for this comparison.

**One bit is the exact capacity under these restrictions.** For any message each pair must take all four assignments, so at least four of the eight triples are needed. Perfect decoding requires disjoint supports. For two messages each pair fixes the remaining bit. Flipping a single orientation must switch messages. On the connected cube this forces parity up to exchange of the names. The preparer keeps two questions and chooses the orientation of the first to give that parity, before using any new verdict. Thus the four allowed triples are equiprobable. The joint question law differs from the original law. This bound concerns the orientations alone.

Let $z$ be the bit of the product of first signs. Run the same [contact rule](../tail/README.md) on $z$ and $v=z+b$ modulo two. Start with both equal. A pulse toggles only the new $v$. Each participant reconstructs the earlier $v$ from the delivered questions and signs. The two comparisons are in the same book. The clock uses only the reversals of $z$. Its actions and angular evidence are exactly those of the passive arm by induction. With no signal $b$ stays zero. Comparing with matched passive books checks the implementation. No reader receives a second run to make this comparison.

## 2a · What the two observers measured

On the [four preparations](TRANSFER_PLAN.md) send at reply four from 43 to 45 and in reverse. The relay first sees a changed orientation parity on a direct report at six. It answers immediately, waits one or two local replies or stays silent. The sender compares its own parity with its earlier silent calibration through ten. Its first difference comes at eight, nine or ten. Silence gives none.

Count actions after transmission through the first different local parity, including the response to the incoming reports. The entries are exact on the three tested draws per setting. They are also fixed by the products under the specified preparations.

| Sender | Immediate | Wait one | Wait two |
| --- | ---: | ---: | ---: |
| 43 on the first opening | 4 | 5 | 6 |
| 43 on the second | 8 | 10 | 12 |
| 43 on the third | 12 | 15 | 18 |
| 43 on the third changed at 32 | 12 | 13 | 14 |
| 45 on all four | 4 | 5 | 6 |

The [shared marks from 42](TRANSFER.md) retain their passive readings. On the changed preparation 72 paired replays at 43 again exclude continuing at three turns seven times at nine and three times at ten. The same seeds give the same angular replies. They add no independent statistical evidence. The [first test](paired.py) checks 182 settlements and compares against 84 passive runs.

**Two failures in the [original readings](paired.json).** At 43 after an immediate reply the last three bits were 000, 110, 000 and 001. We had predicted 001 for the first and third as well as the fourth. Also, transferring the whole incoming signal calibration from the first preparation to the second gives a false arrival at seven in both directions, even with no return. The product at the sender conceals differences between individual contacts.

### Predicting the local background

The [revised detector](returns.py) uses the sender's opening copies delivered strictly before the tested receipt, its own emission and the supplied chart. At each position it predicts the three incoming comparison bits for a silent relay. It compares each with the actual bit. No relay identity or wait is passed to the detector.

Why do the available copies suffice? Write $D$ for differences across edges. Subtract the [two binary recurrences](ECHO.md#1--what-is-independent-of-the-opening). At reply $s$ the new $b$ uses earlier $b$ at the home and its neighbours, the pulse and the difference of the two alternation corrections. The corrections use $Dz$ and $Dv$ through $s-2$. Each such product depends only on openings within its own position in contacts. Including the neighbour costs at most one more contact. By induction $b_s$ depends on openings within $s-1$ contacts for $s\ge1$. At receipt $t$ a direct report carries $b_{t-1}$, so copies through distance $t-1$ suffice. The opening report covers that distance by the preceding entry. Completing unseen bits with all zeros or all ones gives the same prediction.

The revised detector resolves all 32 earlier settings. To stop counting on direct reception, omit the last action. In the changed arm at 43 this gives 9, 12 and 13. In each steady arm subtract one local rate from the corresponding table entry.

## 2b · What travels, and when is the distinction possible?

A first change crosses at most one contact per reply. On its earliest possible arrival only the neighbour term contributes. The local memory and alternating correction use older inputs. Each distinct shortest path therefore contributes one bit modulo two. At two or three contacts the paths have distinct first and last contacts on this chart, since a shared one would give a cycle of length at most four. The relay tests the individual incoming bits. It can respond even when their sum vanishes. The sender can likewise count the distinct changed contacts in the first returning reports.

In [96 fresh settlements](returns.json) the eight senders used two unrestricted openings each. Six arms per opening tested silence, the three waits across two contacts and two immediate returns across three contacts with one or two shortest paths. Every first difference matched the local position $4+2d+w$ for $d$ contacts and a wait of $w$ replies. All 16 silent arms stayed silent. Both ends counted the predicted multiplicity. For the two paths a parity detector would miss the first change.

**A return at ten still leaves a choice.** Two contacts with two replies of waiting and three contacts with an immediate return give the same position. The local angular count up to that receipt is also identical within each matched set. Use the subsequent direct reports, including the last receipt with no new action.

### The latest emission that always distinguishes these two cases

Restrict to the [4,156 stationary openings with positive counts](TRANSFER.md). There are sixteen distinct $k=Lx$ profiles. Once the opening is known, the [relative product equation](ECHO.md#1--what-is-independent-of-the-opening) needs only $k$. The sender has the full opening collection by settlement. For each profile take all 3,960 triples of sender, short relay and long relay. Compare two contacts with wait two to three contacts with wait zero. The [finite calculation](test_late.py) evaluates each bit of the recurrence in parallel across these 63,360 comparisons. They are possibilities, not independent samples.

| Sending position | Ties at first changed receipt | Ties after the last receipt |
| ---: | ---: | ---: |
| 1 | 15,360 | 0 |
| 2 | 15,360 | 0 |
| 3 | 15,360 | 240 |
| 4 | 15,360 | 3,840 |
| 5 | 15,360 | 6,720 |
| 6 | 15,360 | 15,360 |

The sixth row adds the limiting case where only the final receipt remains. Later signals cannot return inside the book. At position two, even the penultimate receipt leaves 360 ties. The last resolves them all. [The reader](late.py) lists the compatible relay choices without seeing their identities. This distinguishes the two distance classes in the stated domain. Multiple relays of the same class can still agree.

When all incoming comparison bits agree, the entire sender book agrees for matched draws. The opening copies are unchanged. Each neighbour's previous requests, fresh draw and comparison bit determine its new orientations. Its first signs and signed answers agree by the passive invariance. Induction therefore gives the same direct reports and sender replies. Changing the unobserved relay cannot be inferred in this case even by retaining the whole book.

In [60 full settlements](late.json) home 0 compared relay 12 with wait two against 15 with no wait. On the first opening the complete records agree at starts four and five. On the second they agree at three and five. At start two the reader correctly distinguished the classes in every run. The two readings pin down neither a travel speed nor a distance in the observer's reconstructed space.

For the [replay](README.md#replay) the Python trials verify direct reports and all opening copies. The independent Collider implementation checks the authored streams. The results keep both the failed calibrations and the successful tests.
