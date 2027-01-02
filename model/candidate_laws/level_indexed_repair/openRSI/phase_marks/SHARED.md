# One detector for two priority orders at 10

**2a and 2b · bounded Level 202, opening 1486.** In the [104 comparison](ENCLOSED.md) fund 10 and keep both intake priorities. Ask 10 at each contact for the **balance after posting and the signed peer**. The 144 histories give two words of length 185, 72 of each. One passive detector for the two words needs at least **199 dimensions**. If 10 charges a fixed duration for each signed peer, the minimum rises to **370**.

Use the [passive instrument test](MANY.md#what-the-experiment-must-mean). Require certainty on undisturbed copies at strictly increasing dates, one autonomous Hamiltonian and one fixed measurement. The preparation and dates may differ between priorities, with the same time unit. Count the entire instrument including any power, timing, memory and control used to generate its answers. Neither the index nor the priority is supplied to the measurement. The dates specify when to sample. These are minima for the local readout problem with compatible causal orders. An autonomous realization of the whole payment network remains open.

## What the two clocks would decide

Write $g_j=t_j-t_{j-1}$ on each run. The two [tail tests](LAST.md) compare gaps ending on receipts from 23 and gaps ending on issues to 42. Impose the indicated tests on each run. An aligned calendar gives the same elapsed intervals between corresponding indices in the two words. Its origin is immaterial.

| Required gap tests | Separate calendars | Aligned calendars |
|---|---:|---:|
| None | 199 | 366 |
| $g_{180}=g_{184}$ | 200 | 368 |
| Also $g_{179}=g_{185}$ | 201 | 370 |

These are exact minima over the allowed dates. The separate-calendar minima are attainable even if all corresponding dates at 10 must agree outside the 16 changed contacts. The aligned minima allow irregular spacing. **370** also holds for the class of clocks charging one common positive duration per signed peer, even though such clocks can disagree at the first contact of a swapped pair.

## Where the dimensions come from

With ordinary priority, 10 receives from 3 then 23 in the adjacent pairs beginning at
$$
22,\ 33,\ 49,\ 60,\ 91,\ 99,\ 118,\ 137.
$$
Reversed priority swaps those receipts. The post-balances at corresponding indices coincide. Through contact 183 each word gives 183 distinct answers. The 167 shared answers occur at matching indices. The other 16 in each word are private to that word. Both words end by repeating answer 180 then answer 179.

Different certain outputs of one measurement have orthogonal supports, since the effect for one acts as identity on its support and zero on the other. This costs at least $167+2(16)=199$ dimensions. For either tail test the predecessors of the two repeated occurrences have different answers. Advancing both predecessors by the same interval preserves orthogonality under the common unitary. Each required test thus costs another dimension for its repeated label.

For aligned dates, compare the two preparations at any shared answer. Evolve both by the same signed interval to **contact 23**, where the answers differ. The two supports at the shared answer were therefore orthogonal too. This doubles the cost of all 167 shared answers. Under a tail test all four supports of that label are mutually orthogonal. Corresponding occurrences separate by the contact 23 argument. Between an earlier and a later occurrence in any two words, go back by their common gap to the different predecessors. This proves the aligned column.

It suffices for all the shared contacts to have the same dates **relative to contact 23** on the two runs. For a fixed duration by signed peer, the sum over each exchanged pair is priority independent. The second contact of each pair, including contact 23, and every unchanged contact therefore line up. Both tail tests also hold. Unit spacing realizes 370.

## A single measurement attaining each bound

For a period d in ticks of length $\tau$, use equal amplitudes on energies $2\pi\hbar k/(d\tau)$ for $0\le k<d$. Integer ticks visit the d orthogonal Fourier rays cyclically. Measure the Fourier basis with all slots for a given answer grouped into one effect.

For separate calendars, list the first 183 contacts in order. At each changed index append the ordinary answer then the reversed one. At every other index append just one answer for both. Number the resulting 199 positions from zero. Use a single preparation on the same orbit, each word sampling its own positions. For aligned calendars use positions 0 through 182 on two orthogonal preparation sectors with identical generators. Their direct sum gives one Hamiltonian and the slot assignments on both sectors give one measurement.

In either construction let n be the number of positions so far in one sector, 199 or 183. Contacts 179 and 180 occupy $n-5$ and $n-4$. Complete the assignment as follows.

| Period per sector | Tick at contact 184 | Tick at contact 185 |
|---:|---:|---:|
| $n$ | $2n-4$ | $3n-5$ |
| $n+1$ | $n$ | $2n-4$ |
| $n+2$ | $n$ | $n+1$ |

A return to a used slot yields its old answer. Assign a new slot the indicated repeated answer. No date or selection bit enters the detector. In the two-sector case both sectors count toward the dimension.

## A delay that the other books cannot time

The [replay](shared.py) matches internal flights by directed ordinal. It requires strict local order and positive time from issue to receipt, allowing arbitrary positive delays. It even assigns all seven other observers the same dates at corresponding indices across priorities. For this stronger check, combine the two lists of constraints, keeping separate vertices only at the changed indices of 10 in the interleaved construction. Order the source vertices by their assigned ticks. Both graphs are acyclic. With 1,000 subdivisions per tick the replay assigns each remaining event its earliest permitted date, checking every inequality.

Within either column start with the last row of the period table. To reach the middle row, delay only 10's contact 185. This is its final issue to collector 42, outside the eight books. To reach the first row from the last, delay 10's contact 184 **and** its paying issue, 23's last contact 130, by the same amount. Delay 10's contact 185 to its new date. Every internal flight interval and every other date stays fixed. In particular, the books at 19 and 40 keep all their dates. Even complete timings there and all those flight intervals cannot distinguish these rival fits under the stated delay freedom.

The signed answers and their orders are records. Separate passive accessibility, clock regularity and physical durations remain additional premises. The witnesses allow the issue-to-receipt interval to vary on a given link. They supply neither a common policy deriving dates from local histories nor dates of collector delivery. A measured response bound at 23 or an independent clock at 10 could exclude a delayed fit.

Run `python3 -IBS shared.py` here to verify the two archived inputs, all words, slot assignments and dates.
