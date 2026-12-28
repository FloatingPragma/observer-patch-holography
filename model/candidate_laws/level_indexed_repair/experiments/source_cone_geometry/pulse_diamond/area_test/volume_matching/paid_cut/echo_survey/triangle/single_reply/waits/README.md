# Two turnaround intervals in one journal

Observer 724 receives a tagged request from 444 and later a separately tagged request from 312 in the same trial. Each caller labels one actual outgoing payment. Only the first issue following each positively received question acquires its reply tag. The four-bit dictionary and the three-home funding are supplied instruments. Native service delivers the questions and replies.

| Caller | Incoming request at 724 | Next issue by 724 | Change in local entries / receipt credits |
|---|---|---|---|
| 444 | (813,1,643), entry 3878, credit 1938, incoming slot 0 | (724,1,647), entry 3879, credit 1938 | 1 / 0 |
| 312 | (641,1,634), entry 3883, credit 1940, incoming slot 2 | (724,1,648), entry 3884, credit 1940 | 1 / 0 |

**2a · One observer's reading.** The two intervals are disjoint and appear in the displayed order on both source placements. Home 444 receives its reply on (515,1,693) at 4109/2053; 312 receives its reply on (371,0,690) at 4087/2042. [Paid tickets and local dates](records.json)

**2b · The installed modular hand.** Proposition 5.3 of the executable construction supplies a reference state, a probe and a modular increment $\Delta u=2\pi/(3\ln 3)$ per receipt. A debit advances the gateway hand and leaves the modular clock fixed. On 724’s joint book the 444 request and reply both give sector 0, credit 1938. The 312 request and reply both give sector 2, credit 1940. The lap counter agrees at each pair, so both elapsed modular readings are exactly zero. In the very same trial observer 444 records a receipt at entry 4103, credit 2050, then a debit, then a receipt at entry 4105, credit 2051. The installed hand advances by one strictly positive $\Delta u$. [Executable clock proposition](../../../../../../../../../../../../../paper/executable_observer_construction.tex#L822-L843)

These three local readings decide a conditional geometric claim. To fit the six echoes with fixed nonnegative costs charged to the preceding operation and deduct the measured turnaround, [reciprocity requires](../OPERATIONS.md) that 724’s wait for 312 exceed its wait for 444 whenever that 444 inter-receipt duration is positive. The installed dial gives equal waits and a positive 444 interval. Thus no fit in that class can also agree with the installed dial on these intervals. Equality at 724 and strict positivity at 444 survive any positive local change of units; the two observers never need to synchronize. With calibrated comparable units, the difference in the two 724 waits must even be at least the duration of 444’s 4103→4105 interval.

**Independent physical calibration.** The installed hand's sampling rule is a supplied part of the architecture. An independently rate-calibrated phase hand, reset on each request and read on its matching reply within an unwrapped arc, could test whether physical time obeys the model’s required ordering. The current journal identifies all four events but has no independent phase samples there. [Verified dial sectors, laps and increments](records.json)

The two single-caller controls mute each question in turn, and the blank mutes both. At each placement the acquisition compares every home's complete paid words to the two separate native assays, including the union of exactly the enabled labels. The compact export retains just the three participants' journals. A separate reader decodes the tickets, waits and returned labels from those journals and checks the endpoints against the [single-departure assays](../README.md). [Plan](PLAN.md) · [Joint instrument](measure.py) · [Sparse readback](verify.py)

Run `python3 -I -B measure.py` for the native replay and `python3 -I -S -B verify.py` for the saved-book check.
