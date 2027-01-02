# Four pulses identify the pair without a timing window

**2a · OW-03/30.** On opening 1744 try every one-grant start and every ordered two-grant start, including repeats. Clear after each grant. Use [setting two and the original detectors](../PLAN.md), with 240 units at each source. Of these **1,482** starts only 34 then 37 and 37 then 34 give both doubled rates. All eight flagged payments agree at sender and receiver. Both starts save two grants on the [later job](../../../TWO.md). **The converse fails** in 66 other starts saving two.

[Exact check](read.py) · [Native subset](../records.json.gz) · [Original comparison](../README.md)

## A test at 18 alone

Start with empty comparison memory. At each completed intake containing a payment from 11, read the latest credit of 11. A pulse means the advance since the preceding sample was five, or the last two advances were four then three. Date each pulse by the number of issues at 18. Keep consecutive pulses separated by exactly six issues. No reference phase, expected launch date or selection of a steady stretch enters this test.

* **Four pulses in a row suffice.** In either order of the pair, 18 pulses at 25, 37 and 44, then every six issues from 49 through 445, a run of 67. Thus the first four at 49, 55, 61 and 67 suffice by issue 67 on this opening. Every other start has at most three consecutive pulses with that spacing through clearance.
* **Three can mislead.** Four starts give a run of three and miss the job. For example 25 then 16 gives pulses at 17, 24, 30, 36 and 48. The middle three would pass.
* In the original steady window, a single interval of six issues between successive pulses already singles out the pair. The four-pulse threshold was found retrospectively by including the transients.

## The receiver supplies the distinction

Eight starts produce a pulse every fifteen postings at 11 and the receiver flags those same direct payments. Here are their first two dates at 18 within the window, measured in issues. The pattern repeats twelve issues later.

| Two grants in either order | First two dates at 18 | Alternating gaps | Grants saved |
|---|---|---|---:|
| 17 and 22 | 125, 129 | 4, 8 | 0 |
| 22 and 26 | 124, 129 | 5, 7 | 1 |
| 20 and 37 | 121, 128 | 7, 5 | 2 |
| 34 and 37 | 121, 127 | 6, 6 | 2 |

Compare the first two rows, then the last two. Within each comparison the signed entries 295–420 at 11 and the credit reports carried by payments 51–70 agree exactly. The local issue counts at 18 distinguish them. Counting pulses alone would accept all four rows.

## Why the calculation covers the discharge

The checker projects the original services onto the two books and follows the direct reports to clearance. A direct payment carries 11's current credit. No other payer in that intake can know a later one. Receipt priority therefore affects neither that sample nor the tested signs and sides. In 1,369 starts the triggering intake at 0 ends at credit two after launch, and in 113 it ends at three. All eight starts in the table hit two. The calculation agrees with both priorities of the 114 nonblank equal-budget preparations in the native panel, including all direct dates and marks.

Once 0 is loaded, retain the lane, doors and all surpluses outside 0 and 1. Both sources pay three per opportunity through the fixed tests. Every start enters a repeated configuration by service visit 105, with at most 202 postings at 11 and 78 issues at 18. A turn takes fourteen visits, consumes six net units per source, adds thirty postings and fifteen credits at 11, and adds twelve issues and five direct reports at 18. These visits locate a repeat and assign no elapsed time.

The checker skips complete turns while reserving at least 21 units per source, sufficient for seven full payouts even without returns. It translates the direct reports by the checked increments, resumes ordinary service through depletion and verifies that every next door returns. Adding six more units each inserts one more turn. Outside the pair the repeating turns have no six-issue interval, so insertion creates no longer run. In the pair it extends the run by two. Thus the four-pulse implication persists at equal budgets $240+6k$ within register capacity.

This identifies a prepared pair and predicts the later probe. It does not show that a general work saving determines a frequency or that the doubled signal is one rest-energy mode.

Run `python3 -IBS read.py` here.
