# How much work reaches the center from two opposed sources?

**Receiver 551 on the bounded Level 202 guide bought the same set of three jobs after each two-source release.** With the guide fixed and its side returners at ±4, it saved 59, 26 and 4 external grants over 512 releases as the sources moved from ±3 to ±4 to ±6. Each grant actually intercepted from either direction bought one job. Catching both before the center's next payment bought two. The complete Level 3 guide gave the same aggregate readings at receiver 431.

### The purchase (2a) and the shared contacts (2b)

Use the [31-station guide and its measured source-work modes](../../../../outer_binding/guide_modes/README.md). Start with one resident at each guide station, one at each side returner and empty exterior receivers. Admit one extra grant at each of the two mirror sources. On each arm the ready resident pays through its actual next door, and its recipient confirms the contact. Hold the center and all exterior receivers when a grant reaches them. A center arrival advances that observer's own receipt clock. The last payer identifies its incoming side. Positions ±3, ±4 and ±6 count surveyed neighbouring contacts.

The center now offers each of its next three jobs in turn. Whenever the offer fails the laboratory supplies exactly one grant and retries. All three payees hold and record the actual payments, the center's door recovers its opening and the next unfunded offer fails. This is a destructive in-flight measurement. In the calibration two arrivals can wait at the same buyer before it issues either job. Both sources are funded together and the instrument admits the left route first. The reverse appointment was also run on the paired controls. Successive exposures renew resident stocks and vacant catchers and carry forward the guide's paid door positions. The opening, releases, holds and funding of refused bids are supplied.

| Side returners | Grants saved for sources ±3 | Sources ±4 | Sources ±6 |
| --- | ---: | ---: | ---: |
| ±3 | 68 | 26 | 4 |
| ±4 | 59 | 26 | 4 |
| ±6 | 58 | 22 | 4 |

The two levels agree in every cell. Each cell has 1,024 incident source grants and the same 1,536 witnessed central jobs. At ±4 returners and ±3 sources the left and right arms contributed 29 and 30 on Level 202, and 30 and 29 on Level 3.

The [unheld single-unit comparison](free_exit/README.md) follows both enrolled source routes through unrestricted ordinary service. The released unit immediately returned on its arrival bond in all four settings that sent it into the far half, and the terminal job alone could conceal the reversal.

### A forecast from the guide's three paid doors

Let $h$ equal one at the center and zero at the held exterior contacts. At every other working observer assign the mean of its three recipients' values. A side returner attached at position $s$ has value $h_s/3$. Thus each half-strip satisfies
$$
3h_j=h_{j-1}+h_{j+1}+\mathbf{1}_{j=s} h_s/3,\qquad h_0=1,\quad h_{16}=0 .
$$
For a grant sent from $r$, summing $h_v-h_u$ over its actual transfers telescopes to its center-capture indicator minus $h_r$. At a working site three consecutive payments sum to zero in this accounting. A final remainder of one or two payments contributes at most $\max_{v\sim u}|h_v-h_u|$ in magnitude, since two increments sum to the negative of the missing third. Adding those bounds over one half, including its returner, bounds the departure of its savings from $512h_r$ for **every** initial door setting. No random launch probabilities or time scale enter this prediction.

With the returners fixed at ±4 this gives **29–30, 12–13 and 1–2 jobs bought per arm** for the three source spacings. The bounds are disjoint. The earlier [standing-work measurement](../../../../outer_binding/guide_modes/README.md) priced different spatial patterns at these spacings. The current measurement concerns the work intercepted by a fixed buyer on the way through that guide.

The [timed guide](../../../../outer_binding/guide_modes/timed/README.md) has the same ±4 strip. There the clock motor pays exterior observer 626, and receiver 551 is free to pay onward during a single release. Here 551 holds both arrivals. The earlier receipts at 626 cannot assign a frequency or collision energy to the pair held at 551.

### Does one intercepted pair buy more than two singles?

On each half use the first opening in the 512 trials which paid the center. Enroll the two halves at those recorded doors, keeping the central opening fixed. They share their first working station at the center. Withhold either source, turn on both, or reverse their service order. The held paths are predicted by the two earlier paid paths. Both meet at the central observer before it starts paying. On Level 202 at ±4 sources and returners, the two paths took four and eight contacts. These counts are local transfers along the paths. Their ratio has no calibration as a frequency or speed.

| Center preparation | Extra grants required to buy the three jobs |
| --- | ---: |
| Both sources withheld | 3 |
| Left alone or right alone | 2 |
| Both arrivals, either order | 1 |
| Two extra grants supplied locally | 1 |
| Three extra grants supplied locally | 0 |

Every spacing combination gives this table on both levels. The third local grant shows that a further whole unit of work would have been resolved. The subtraction of the two single savings from the paired saving gives exactly zero. The price identifies how much work arrives and the two incoming receipts identify where it came from. A local two-grant substitute matches only the price.

For [charged-pair production spectroscopy](../angular_scan/README.md), the energy of each accepted source event must be calibrated independently of the later yield. The large change in total savings here is predicted entirely by the number of grants reaching the buyer. Its price resolves one grant per arrival at every spacing. These records supply neither a varying invariant collision energy nor a frequency for the intercepted signal. A two-sided receipt also leaves the post-release identity and mass of any products open.

Run `python3 -IBS read.py` to verify the forecasts, paid books and controls on [Level 3](level3.json.gz) and [Level 202](level202.json.gz). In the law's NumPy environment `python3 -IB acquire.py` regenerates both archives.
