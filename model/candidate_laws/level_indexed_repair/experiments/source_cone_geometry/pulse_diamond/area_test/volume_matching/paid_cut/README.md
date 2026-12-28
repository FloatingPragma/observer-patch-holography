# Two observers exchange a common cut and a source reading

Home 66 receives three marks for the same three enrolled tickets on source placements 10 and 11. In the same payment it hears which action home 434 recorded. Home 66 passes the marks to 45. Home 45 returns them to 66 on the ninth pulse. Each observer can thus identify the same boundary events and distinguish these two source preparations before the pulse comparison closes. The previous [cross-section proof](../README.md) establishes that each maximal chain meets exactly one of those three tickets in the reconstructed interval.

## The readings

**2a · Local records.** Use bounded Level 202 opening 1501 and eleven probe grants at home 26 plus ten at 144. Moving one earlier source grant from home 0 to 3 changes home 434's first action after its second receipt from 381. At personal entry 4133, 434 receives from 371 on placement 10 and pays 381 on placement 11. The detector attaches a distinct positive mark after each possible reading. Checking the very next action in the two original books establishes which [two-ticket order](../../local_order/README.md) each mark identifies on these preparations.

| Paid event | Placement 10 | Placement 11 |
|---|---|---|
| 66 hears from 43, entry 3930, credit 1964 | Three cut marks and “434 received from 371” | Three cut marks and “434 paid 381” |
| 45 hears from 66, entry 3870, credit 1934 | Same four reports | Same four reports |
| 66 receives pulse 9 back from 45, entry 3934, credit 1966 | Confirms the four reports | Confirms the four reports |

**2b · Comparison across observers.** Cut receivers 312, 444 and 724 each recognize their enrolled payment using the sender, local entry and local credit. The cut roster and bit dictionary are supplied. The joint reports reach **679** of the same observers on both preparations after excluding source, funding and reporting homes. Home 5, the lowest eligible address, receives all four at entry 3812, credit 1905 in both books. Paid carriers, native local dates and the fourth mark provide a source contrast on that shared cut. The chain coverage still uses the archived order. [One-entry readings](records-first.json)

**Delivery spread.** On each of those 679 books, take the last of the three cut marks' first arrival credits and subtract the earliest. The three first receipt tickets, entries and credits match individually at all 679 homes. At 660 homes the marks arrive together, at 18 they arrive on two dates, and home 564 resolves all three. It hears 724 first on ticket (491,2,652) at credit 1987, then 444 on (643,0,662) at 1988 and 312 on (493,2,675) at 1989. The two-tick span repeats while 434's source mark changes. Any fixed area estimator whose only inputs are these three first-receipt tickets and dates at the 679 matched homes must return the same area on both placements. Including the value of the source mark would add a new input. Identifying the physical transverse area or fixed proper spatial volume needs an independently calibrated reading on this region.

## An entropy change the arrival clocks cannot explain

Choose placement 11 with supplied probability $x$ and placement 10 otherwise. The two observers agree on one positive four-report code per trial. The ninth pulse carries 23 on placement 11 and 15 on placement 10. Switching off 434 gives 7 on both. The Shannon entropy of the shared code in nats is therefore $H(x)=-x\ln x-(1-x)\ln(1-x)$. Its derivative is $\ln((1-x)/x)$, which is zero at $x=1/2$ and $-\ln 3$ at $x=3/4$. Treating 45 and 66 as separate independent samples would double count the same code.

Suppose this variation preserves proper spatial volume, the shared-code entropy supplies the physical entropy term, and the other terms are held fixed. Write the proposed stationarity equation as $dH+\eta\,d\langle A\rangle=0$ with fixed area normalization $\eta$. If each placement has a fixed area $A_{10}$ or $A_{11}$, then $d\langle A\rangle/dx=A_{11}-A_{10}$. At $x=3/4$ the equation requires **$\eta(A_{11}-A_{10})=\ln 3$**. Every estimator built solely from the 679 matched homes’ three first-arrival tickets and dates has zero slope and fails this test. The measurement establishes the entropy of the instrumented two-setting menu. Its identification with regional matter entropy and the fixed-proper-volume premise remain open. [Checked codes, reporter omissions and derivative arguments](records-first.json)

## Controls and replay

Omitting any single reporter removes its mark from every recipient and preserves the other marks' first arrivals. A second detector waits for 434 to finish both actions. On placement 10 its first opportunity to attach the mark comes after its final outgoing payment. No recipient hears that mark. On placement 11 the report reaches 833 homes. Both original actions are present on both preparations. This control distinguishes a recorded order from the opportunity to announce it. [Two-entry readings](records.json) · [Plan and follow-up](PLAN.md)

The two protocols each have ten native trials. Removing the instrument bits reproduces every original per-home action in every trial. The reader pairs each received ticket to its issue and reconstructs every transmitted bit from the issuer's local arming event and prior receipts. Personal credit increments on receipts. Equal credit numbers across homes play no role. [Native detector](acquire_cut.py) · [Receipt reader](verify.py)

Run these commands in this directory. Native replay uses the reference simulator's Python/NumPy and C toolchain. The independent readback of the saved books uses the Python standard library.

```sh
python3 -I -B acquire_cut.py
python3 -I -B acquire_cut.py --first-entry
python3 -I -S -B verify.py
python3 -I -S -B verify.py --first-entry
```

In a [matched-emission test](matched_emission/README.md), the same 434→503 payment reaches 724’s fixed receipt on just one placement. Both arms deliver that mark to 66. The conditional contrast follows from a local reversal of receipt and payment at 434.

An [addressed echo survey](echo_survey/triangle/README.md) records positive round trips for all three pairs of cut receivers on a common funded continuation. The six local intervals recur on both placements. On the original illumination, a [one-unit probe at 564](local_probe/README.md) leaves the same extra payment on each placement and changes which source report 643 receives before clearance.

[One anonymous mark](source_resolution/README.md) tests which groups recover all three choices. [Two positive answers](matched_emission/bundle/return_report/README.md) reach the pulse observers together.
