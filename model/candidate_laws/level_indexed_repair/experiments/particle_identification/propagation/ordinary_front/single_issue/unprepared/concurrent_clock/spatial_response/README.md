# What eighteen observers register during a free passage

One unassisted grant crossed the eighteen-contact passage from 1582 to 3432. Each of the eighteen sending stations could later distinguish its own passage by **which neighbour it could pay next**. The changed answers grew one station at a time from zero to eighteen. Every earlier station kept its changed answer while the grant continued, and each station ahead kept its original one. This is a spatial record of where the work has passed. It does not give its wavelength. [Paid observer records](books.json.gz) · [Reader](read.py) · [Replay](replay.json)

## 2a · A local reading with independent controls

Use the original seed-1480 flight from [1582’s receipt 803 to 3432’s receipt 1380](../segment/README.md). A separate calibration copy gives each station three successive jobs. The three neighbours that actually receive its payments identify that station’s three possible answers. The science inquiry buys one job per station on a disposable copy, with the same funding at all eighteen stations. The working observer names its payee and the payee confirms the corresponding receipt. Neither the local clock number nor an assigned angle determines the answer.

The untouched original yielded nineteen panels, starting on 1582’s receipt and taking a new copy after each of the eighteen actual payments. An independent series of trials dispenses with freezing a moving flight. Before release, leave a vacancy at one of the eighteen possible downstream stops. Let ordinary repair run to settlement, then query all eighteen stations. The terminal observer records the original arrival at its original ordinal. Every panel matches the unmodified flight’s answers at that receipt. Each of eighteen otherwise identical controls withholding the mobile grant gave the baseline answers. The paid probes use separate continuations. They do not monitor one unperturbed wave simultaneously. [Acquisition](acquire.py)

| Enrollment | Stations paying their second calibrated neighbour | Stations still paying their first |
| --- | ---: | ---: |
| 1582 receives the natural flight | 0 | 18 |
| After the ninth payment | 9 | 9 |
| 3432 receives the natural flight | 18 | 0 |

After the ninth-stop preparation, funded pilots advance 1582’s and 3249’s own clocks by two receipts apiece while neither observer issues. When the eighteen observers buy their jobs again on that comparison copy, all retain the ninth-stop pattern. Every source mask in the original passage and in the paid spatial readings is 31. The five origin marks provide no varying phase in this sample. Dark launches, the different stop locations and the two paid clock advances distinguish a register’s lasting change from an oscillation driven by its clock. The local door advances once when the station pays and holds that answer until its next issue.

## Which proposed wavelength reader does this test?

Suppose one fixed spatial mode drives the eighteen station responses. Allow any complex mode amplitude on each of the nineteen enrollments, any fixed complex coupling at each station, and arbitrary static detector offsets. Linear phase-sensitive readings then have at most two independent spatial changes, one per real quadrature. Even for an intensity detector with a fixed local reference, a reading of the form $|r_i+a_i z_j|^2$ adds only one further spatial pattern, multiplying $|z_j|^2$. This allows arbitrary fixed ranges, phases and gains. The test imposes no common elapsed time.

For station $i$, score one if the second calibrated neighbour is paid and zero if the first is paid. Subtract each measured eighteen-station panel from the next. The eighteen differences are the eighteen distinct unit vectors, so their matrix is the identity. If a model fits all measured answers to uniform error $e$, its difference matrix is within $2e$ of the identity in every entry. A rank-$d$ matrix misses the identity by at least $\sqrt{18-d}$ in Frobenius norm, since it vanishes on at least $18-d$ orthonormal directions. Consequently at least one answer must miss by **1/9** or more for linear quadrature readout, and by **$\sqrt{15}/36$** or more for the fixed-reference intensity model. These are bounds on fits to this deterministic table of preparations and purchases.

For OW-30 this excludes interpreting this job table as either specified readout of a single common spatial mode. A localized wave packet, a signal coupled to persistent detector memory, a different phase-sensitive receiver and a multimode field remain compatible. The eighteen contacts give a graph separation. The experiment supplies neither a calibrated physical wavelength nor the intrinsic frequency needed to test massive dispersion. [Free-mode phase premises](../../../../../../../../openwave/PHASE.md)

Run `python3 -IBS read.py` to match the signed books and check the exact comparison. Run `python -IB acquire.py` with the native dependencies to reproduce it. Run `python3 -IBS cards.py` to verify the replay.
