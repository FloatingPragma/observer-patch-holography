# Does an added source turn exterior probes inward?

Adding an ordinary grant at home 4 makes **one** exterior launcher's first payment turn inward on opening 1500. On opening 1501 the same source makes **two** launchers turn outward. All other launchers on the ring pay a neighbour at the same depth as before. Any positive weighting of the launchers and any strictly increasing conversion of shell depth to physical radius preserves these opposite signs. Thus the first outgoing payment on this ring cannot serve as a repeatable inward response to an added grant on these preparations.

The ring contains all 40 working homes nine contacts from observer 0. Both possible endpoints of both source moves lie within seven contacts. Each trial releases one spendable unit from one launcher after source clearance. The rest of its flight proceeds without further funding or steering. The two arms use the same opening and launcher. The source grants can be verified from the eight source-home books. The [central telemetry apparatus](../source_telemetry/README.md) identifies these same four placements in companion runs; its 32-unit query was omitted from the motion runs. [Enrollment](PLAN.md) · [Full ring enumeration](ring.json)

### The first paid neighbour

The table gives the total change in depth of the first payee across 40 releases. Divide by 40 for the equal-weight mean. Negative denotes inward. Every first payee is a working observer, one link away. The four relocation columns retain all four grants. The two amount controls add a grant to an otherwise fixed three-grant preparation.

| Opening | Move 4→13, other grant at 6 | Move 4→13, other at 1 | Move 6→1, other at 4 | Move 6→1, other at 13 | Add at 4 | Add at 6 |
|---|---:|---:|---:|---:|---:|---:|
| 1499 | −2 | +4 | −4 | +2 | 0 | −2 |
| 1500 | 0 | 0 | 0 | 0 | −2 | +4 |
| 1501 | 0 | 0 | 0 | 0 | +4 | 0 |

On 1500, 187's first payment goes to 148 at depth 10 without the grant at 4, and to 144 at depth 8 with it. The two issues are at 187's credits 1898 and 1900. On 1501, the payees of 103 and 105 both change from depth 8 to depth 10. On 1499 there are four inward and four outward turns. For a separate custody check after the enumeration we ran both arms natively for **all eleven** depth-changing launchers for this amount control. The other columns use the native sample specified before the enumeration. [Bilateral tickets](receipts.json) · [Native flight books](flights.json.gz)

### Can the probes notice a move before reaching the source?

On 1499, moving the source changes an exterior paid door on 16 of the 160 launcher–relocation comparisons. On 1500 it changes 10 of 160. These counts include the cases where the differing payees have the same depth. For example, on 1499, observer 47 releases through door 2 on credit 1828, ordinal 611 in **both** arms. Observer 26 receives that same ticket at credit 1885 for placement 0 and 1884 for placement 8. It next pays 47 or 45 respectively. Both payees record the delivery. This distinguishes a source placement with the launch date and incoming door held fixed.

On 1501 all 160 relocation comparisons agree on the exterior outgoing doors, ticket ordinals, and payer and exterior-recipient credits up to reaching the depth-seven region or an absorber. The amount controls can still distinguish source funding on this opening. Adding at 4 changes an exterior door on 18 of 40 releases. Adding at 6 does so on 9 of 40. The endpoint at which a flight enters the inner region is identified, with its interior clock excluded from the exterior comparison.

### What happens when both clocks match?

Across all 720 paired launches, 670 share their initial payer, door and working recipient. If we also match the launch credit, incoming ordinal and recipient's absolute receipt credit, 634 pairs remain. **Every matched pair takes the same next door.** Some of the less restricted pairs take different ones, including observer 26 above.

There is an exact reason. Immediately before paying, the carrier of a single free excess holds two units. Its opening stock and local funding agree between arms at every exterior home, including the one probe grant at the launcher. Local conservation equates the difference in its two issue counts to the difference in its receipt counts. Its next door advances once per issue. Therefore the next door agrees **if and only if the local receipt counts agree modulo three**. Matching that clock phase forces the null even with an earlier source response. [Checked finite implication](MatchedTurns.lean)

**Scope for gravity.** These are comparisons of successive paid contacts dated at their endpoints. Equal contact depth need not give equal physical radius, and a common incoming door need not give equal physical velocity. A physical outer acceleration comparison still needs a free-body and elapsed-time calibration, registered shell radii or an independently measured sphere average, and an independently weighed source. The opposite signs exclude the equal-shell first-payment reading on this ring. They do not determine the relative active masses of the relocated grants. [Outer acceleration and the optical test](../source_telemetry/OPTICS.md)

Run `python3 -I -S -B ring.py` to reproduce all 720 comparisons, and `python3 -I -S -B native.py` to trace the 75 selected native flights on the complete paired journals. The native re-acquisition command is `python3 -I -B native.py --native`. Check `MatchedTurns.lean` with the repository's Lean 4.29.1.
