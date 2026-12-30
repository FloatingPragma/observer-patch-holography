# Does a single grant carry a measured circulation into a second ring?

**One extra lap at the source changed the source-ring reading by six units. The same receiver then recorded the same word and paid the same price for its next job.** The second ring could resolve a circulation. Turning one of its doors changed its own face reading from +3 to −3 while the source took exactly the same path. Both changes were measured by purchases on the physical faces. [Native Level 202 books](books.json.gz) · [Measurement plan](PLAN.md)

### The same excitation on two faces (2a, 2b)

Release one grant at **32676864**, station 5 of the six-station [static-response ring](../mass_support/README.md). The 320 equally weighted recurrent openings of the [single-grant survey](../mass_support/one_grant/README.md) establish the original static source column. Here we use five specified openings and extend one of its old outlets, **32670726**, with a working path to a second, disjoint hexagon. Its entry is **32670733**. Both arms have residents and point towards the opposite station **33358352**. Turning just the entry door selects the other arm. Either way the antipode pays the same vacant receiver **33358449**. All science stations are freely serviced after admission. No scientist intervenes on the route. The extended mounting has its own response. We do not import the original static table as a measurement on it.

On separate opening and closing copies buy each of the twelve boundary stations' ready jobs. The paid side and its counterpart give the [oriented face reading](../../field_release/README.md). For either loop its change equals minus the signed ticket circulation around that loop. The scorer independently checks both instruments. The receiver opens its own local book on the science receipt. On a closing copy it retries its first job, buying a single grant for each actual refusal. There is no independently timed flight duration on this mounting.

| Launch from 32676864 | Change on source face | Change on second face, two entry settings | Receiver's carried bit if only source-ring station 2 is marked | Grants for receiver's first job |
| --- | ---: | ---: | ---: | ---: |
| Opening 232, direct exit | +5 | +3 / −3 | 1 | 1 |
| Opening 240, other route from the earlier matched pair | −1 | +3 / −3 | 0 | 1 |
| Opening 144, extra lap after the same first five contacts as 232 | −1 | +3 / −3 | 1 | 1 |
| Opening 157, a third trajectory touching all six | −1 | +3 / −3 | 1 | 1 |
| Opening 146, alternative route at the same circulation as 240 | −1 | +3 / −3 | 0 | 1 |
| Local grant at outlet 32670726 | 0 | +3 / −3 | 0 | 1 |
| Source and outlet both unfunded | 0 | 0 / 0 | No receipt | 2 |

The original science books start each opening with the old path from station 5 to the shared outlet. For 232 and 144 only the ready door at station 0 differs. Both first pay **5→4→3→2→1→0**. On 232 the next payee is the outlet. On 144 the grant travels **0→1→2→3→4→5→0** once before making exactly that payment. The corresponding face changes +5 and −1 refer to each opening's own paid baseline. From the outlet to the receiver every science contact occurs at the same two physical endpoints for a fixed second-ring setting.

### A positive route control and its limit

The originally enrolled [unit-circulation pair 232 and 240](../mass_support/ward/README.md) can be distinguished at the terminal receiver by one stationary mark at station 2. One path visits it and the other misses it. That calibration misreads the extra-lap opening 144. With five nonzero marks distributed around the source ring, terminal mask values on 232, 240, 144, 157 and 146 are respectively **31, 25, 31, 31 and 19**. Thus two preparations with *equal* source circulation can transmit different masks, too.

There is an exact limit for any initial assignment of the five native passive mark bits. On each contact the payer sends its current mask and the payee retains the bitwise union with its own. With just one moving surplus, induction along the route gives the outgoing mask as the union of the initial masks of stations visited so far. Revisiting a station cannot add a bit which was absent on its first visit and came from no other visited station. Openings 232 and 144 have visited **identical sets** when they leave the ring. Their complete paid words from the common outlet's first incoming receipt onward therefore agree at every downstream station, for *any* shared stationary marking and fixed second-ring setting. The terminal price and its two-ended paid job agree as well. This statement concerns the bilateral payment words. The source notebooks and an independently timed arrival could carry other information.

### Which field was transported?

For either entry setting the measured output face has one value at source-face changes +5, −1 and 0. A linear response of this specific remote face to the source circulation, with a fixed offset for that setting, has **zero gain** on these three inputs. Turning the entry at the second ring changes its measured face by six units at fixed source circulation and work. Its local routing and the passage of one work unit account for that downstream curl. With the sources withheld the receiver needed two grants for its job, compared with one after a deposit.

These observer comparisons test two local circulation meters on the same freely travelling output. They place the earlier static zero-added-term inference, the source-ring winding and the optical marks on distinct measurable footings. An electromagnetic photon identification still needs a field component that couples to the travelling excitation, with a polarization response tied to the same field. Other field components and phase-sensitive instruments remain open. The [four-release signed-current experiment](../mass_support/one_grant/solenoidal/README.md) uses a different source contrast.

Run `python3 -IBS read.py` to score the 180 exposures, including both native priorities, three mark patterns, two analyzer settings and both funding controls. Run `python3 -IB acquire.py` in the law's NumPy environment to independently reproduce the records on physical collar widths nine and eleven. [Acquisition](acquire.py) · [Receipt scorer](read.py)
