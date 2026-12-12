# Can the two Level 202 camera charges feed the open detector?

Both camera records supply the charged single, the vacancies, the other material and the initial signed seam readings for this operation. **The camera puts the lower at position 1. Its survival probability on the prepared detector is at most $10^{-36}$.** One alignment exchange to position 0 raises that probability to $1/5$ within $10^{-36}$. These are finite predictions on replicas with commissioned fields and shutters. The original cameras recorded the entrance and local contacts only.

[Replay](frame_camera.py) · [Independent checks](test_frame_camera.py) · [Source readings](../electric_localization/README.md) · [Open detector](FRAME_ESCAPE.md) · [Sharp entrance](FRAME_SHARP.md)

## Which records are used?

Use LDC release `20261203-electric-seams-v1`, `level202-r3000`, run manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The bounded acquisitions use the LDC camera index with SHA-256 `7c894e222c2ec37a622f4a294868f983c25a73519d8206b102490abdb2dc2757` and the two [camera digests](../measurement_audit/gateway_support.py). The program checks the index, both files and both copies of every enrolled contact incident to the chosen owners. Addresses are camera offsets. `SITES` lists the nine positions, exit and reference in order.

| Camera | Strict rank | Position 0 | Position 1 | Exit | Reference |
| --- | ---: | ---: | ---: | ---: | ---: |
| row9 | 5 | 1569296124 | 1569296118 | 1569296119 | 1569296127 |
| face | 10 | 1597173463 | 1597173462 | 1597173468 | 1597173461 |

The strict pair reads double and vacancy, then two singles. Positions 0 and 1 record outward currents $+3,-3$ in thirds. The charged single is at the former vacancy. On row9 the rank-14 comparison at the proposed exit reads an empty peer and zero transfer. A separate booked exchange and return reads $+3,0$ on the charged side and $-3,0$ on the peer. On face the proposed exit holds a colour before preparation. These ranks order dependencies. They supply no elapsed times.

## How does the apparatus use those stocks?

Start from the settled charge and load at every participating address and retain every signed seam value, including any nonzero value on a parked contact. A sharp load and charge can leave three colours tied. Each transfer acts by the full material permutation, and all three colours carry $+1$. The controller uses only their common charge. The program represents them by one label. Exchanging any hidden colour assignments gives the same readings.

Use a supplied electric apparatus with all incident face couplings shuttered throughout preparation, release and readout ($C=0$). This restriction is required even on contacts where material is parked. The incident electric registers are retained. The other ends of boundary contacts keep their material and opposite electric readings. The release tree has nine active material edges, the eight path contacts and the exit from position 1. The table counts every other enrolled contact on this footprint.

| Camera | Owners | Parked internal | Boundary | Preparatory bookings | Initial and final $\sum E^2$ | $\sum_t\sum E_t^2$ |
| --- | ---: | ---: | ---: | ---: | --- | ---: |
| row9 | 59 | 59 | 28 | 579 | 9 to 369 | 219224 |
| face | 60 | 62 | 24 | 499 | 27 to 544 | 155905 |

At each preparatory comparison the controller enables one full material exchange with its electric current. All other material gates hold. The c4 step with $h=1/3,\ \kappa=18$ pays the phase $-\sum E^2/108$ after each write. No active face couples to these readings. The final column includes every intermediate value, counting each seam once. These sharp preparations contribute a common phase to the subsequent survival test. The changes in electric energy are $360/36$ and $517/36$ respectively. This accounting covers the electric registers. The controller, switches and comparison records are supplied. A full enrolled face chart can redistribute the written circulation and requires a separate calculation.

1. Park the lower by an endpoint transposition with a recorded vacancy outside the winding paths. The parking routes contain no competing negative stock during any transfer. Bring recorded vacancies to the mobile positions and reference. Return the lower to position 1 to read the cuts, then isolate it again. The replay chooses shortest available routes in gateway order, with at most 24 owners per route.
2. With the lower isolated, bring a colour to a vacant end of an edge. Swap across it and transpose the ends back along an alternate path. Undo the colour delivery. This restores all labels. A net unit of current has gone around the cycle. Reversing the bookings changes its sign. Alternate paths omit all eight path edges and the reference edge, so those nine settings are independent. The parking address is excluded from all these moves.
3. Return the lower to position 1. Directed along the path the supplied target readings are $(-2,-1,-2,-1,-2,-1,-2,2)$, with zero towards the reference from position 0. Divergence at position 1 then gives $-4$ towards the exit. The program checks divergence changes at every participating owner. The targets calibrate the detector. Agreement with them provides no independent evidence for a mass.

## What distinguishes a localized response?

On matched preparations compare the position-1 launch with one additional exchange to position 0. A hold can match the comparison count. Alignment changes the first cut from $-2$ to $-5$, adding $21/36$ in electric energy. At either camera, parking from position 0 takes the outgoing reference reading from 0 to $+3$, costs $9/36$, and leaves the lower at the named reference. Returning reverses both readings. Relative to that same stored charge, the ten sharp electric costs in units of $1/36$ are
$$
(-9,-30,-27,-30,-27,-30,-27,-30,-9,-45).
$$
The code checks each by signed exchange and by the complete change in squared readings. Equality of these ten costs and the identical open tree transfer the [integer bound](frame_escape.py) on the release, without a Level 4 assumption about the incoming stock.

Use position 0's continuing record program. Supply equal counts on the participating readers, with the same simultaneous exchange exposure $1/3$ per comparison as the open detector. The disjoint neutral hands are 1569296022 to 1569296028 on row9 and 1597173341 to 1597173338 on face. Each rank-19 pair reads upper and vacancy with zero incident field. The independent replica clock opens just that pair at unit gain. The exchange has zero electric cost and exchange eigenvalues 0 and 1. Its position difference and oriented current give $\exp(-in/3)$ after $n$ matched comparisons, as in the [sharp clock](frame_sharp.py). Its rate is an apparatus calibration. The archive supplies the contacts and neutral stocks.

At unit gain the exit reader checks after every six comparisons. Over 8,192 checks the bright amplitude is at most $10^{-18}$. The normalized dark word is $(1,0,-1,0,1,0,-1,0,1,0)/\sqrt5$. Its contribution is orthogonal to the bright return, giving the survival bounds above. At twice the exchange gain on the charged arm either launch survives with probability at most $10^{-24}$.

Omit the colour circulations and keep the same final material at every address. Preparation then costs $88/36$ on row9 and $87/36$ on face. The respective ten costs become
$$
(-9,0,9,18,27,36,45,72,93,9),\qquad
(-9,0,9,18,21,18,27,30,27,9).
$$
Neither has a stationary line invisible at the exit at unit gain. A dark word must vanish at position 1. Its entrance can be set to one, since a zero entrance forces all amplitudes to vanish. The position-0 equation fixes $36W=18+\Delta_0$. Position 1 forces amplitude $-1$ at 2. Interior recurrence fails the last boundary equation for both controls. Exact exit-observability ranks independently give 10 for each control and 9 with the commissioned fields.

The energy $1/4$ is a difference relative to a parked copy of the same charge. This construction supplies neither a free rest reference nor a common physical clock for the two cameras. The thirty-arm frame, coherent delay measurements and any electron identification require their own premises.

## Reproduce

Run from the OPH root with the pinned camera files from [Large Defect Collider](https://github.com/muellerberndt/large-defect-collider/tree/9d8143583b5748c2acca5dfbf967dfc91ce5c706/docs/LSS/data/player-electric). The first command checks the actual records. Digests refer to the LF blobs. The reader reverses a uniform Git conversion to CRLF before checking them. The tests include a separate trivalent fixture and the two control spectra.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.frame_camera ../large-defect-collider/docs/LSS/data/player-electric
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_frame_camera.py
~~~
