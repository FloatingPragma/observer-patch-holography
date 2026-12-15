# Which crossing records carry the entropy change?

**Holding the mean traffic and mean occupancy fixed still allows either end's entropy to change alone.** Retaining the ordered signed changes gives enough information at either end to recover both slopes. This distinction concerns records that can be used in a geometric survey. It does not identify a crossing of a physical surface.

[Exact preparations and ranks](traffic_forms.json) · [Calculation](traffic_forms.py) · [Independent complex replay](test_traffic_forms.py) · [Both ends on one copy](joint_counters.md) · [Why the middle measurement matters](full_counter.md)

## 2a · What G and B count

Use the [nine-holder preparation](nested_screen.md), Level 202, radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated repeats. Supply the steady singlet preparations of [the charged survey](joined_probes.md), a common colour axis and a detector reporting the **total** N of the designated colour in GHI or BFA, preserving alternatives with the same answer. There are three such holders among nine. The complement can count 3−N instead.

Use fresh copies per end and per schedule. Start before DG at 0 and record at any nonempty subset of 5, 10 and 15. The five continuing writes are DG, GH, GI with BC, CD with BF, DE with AB, including each holder's waits. Only DG can change the GHI count and only BC the BFA count. Other turns commute with the respective total. An increase by one between consecutive sweeps records an inward transfer and a decrease records an outward transfer of the designated colour. Zero can hide other exchanges. Across skipped marks one observes only a net change. Retain all bins.

At the first crossing, the incoming probability is half the probability of the designated colour outside at that contact and another colour inside. Projection on the initial total separates the exchanging alternative from staying. Each site has probability 1/3 for the colour, so the outgoing probability is equal. Both are fixed by the unprobed pair. Later counts on that copy can depend on earlier measurements.

## 2b · A necessary test for the area survey

Consider [counting crossings and sampling the interior](rim_balance.md) with fixed per-slot weights and fixed gains. Allow **any** fixed reconstruction of both volumes and both areas from the following means.

* Mean final N on every schedule, including each measured prefix.
* Mean numbers entering and leaving separately on each adjacent measured step, with any permitted preceding counts.

The undisturbed pair records may also be used for the cosine test. This class excludes independently changing clock weights, angles, other colours, conditional averages and joint readings on the same copy at both ends. Physical light paths and their coverage still need identification.

Use the [20 centred cosines](singlet_modes.md) of the sweep, which leave all 36 unprobed pairs fixed at every mark. The listed means have exact rank 18. Adding G's and B's switch probabilities w gives rank 20. The integer directions in the receipt divide by the sum of absolute entries. Prepare either sign with magnitude at most 1/16. Probabilities are affine along each line. The two arms agree **exactly** on all the specified means.

| Direction | dw at G per dial unit | dw at B per dial unit |
|---|---:|---:|
| Equal | +0.000007875 | +0.000007875 |
| Opposite | +0.000006240 | −0.000006240 |
| G alone | +0.000060087 | 0 |

The [class comparison](class_screen.md) gives \(dZ=(3\ln3/10)\,dw=-dS\) here at the reference. Each reconstruction in this class leaves both volumes and areas fixed. Hence \(\eta\,dA=dZ\) fails for any finite gain on at least one fixed-volume line by [the blind direction implication](RemoteVolume.lean). This excludes the indicated mean survey on these preparations. It says nothing against the premise for a different physical instrument.

Even adding the two mean magnitudes of positive and negative net changes over skipped marks does not suffice on the **full 41 directions**. The mean rank is 26 and rises to 30 with the two switch and two pair-sum rows. Thus there are lines keeping even those means and both pair sums fixed while the two switches vary independently. These lines may change individual pairs. The displayed cosine examples concern adjacent transfers only.

## Keep the order of arrivals

Subtract successive counts, retaining signs but discarding the starting count. On the full 41 directions, the separate schedules give the following ranks over the rationals.

| Records available | GHI | BFA | Both on separate copies |
|---|---:|---:|---:|
| Signed changes through 10 | 9 | 9 | 18 |
| Absolute changes through 15 | 19 | 19 | 38 |
| Signed changes, schedules ending at 15 | 41 | 41 | 41 |

For instance, along the G-only line GHI's probability of zero net change with the count at 5 omitted changes by −0.000015852 per dial unit. Between ±1/16 the difference is about −1.98 parts per million. The [full initial count experiment](full_counter.md) distinguishes phase interference from a change of transfer probabilities. The ranks certify exact information in ensemble frequencies. They give no guarantee of useful precision on a finite sample.

For the calculation, project the 42 determinant columns on the reported count after every requested stop and propagate with eight integer factors \(I+iS_e\) per sweep. A path's final Gram matrix divided by \(256^n\) gives its effect after n sweeps. Contract it with each prepared density before combining outcomes. The integer rank tests clear row denominators. A nonzero minor modulo 101 gives a lower bound, and exact kernels certify the missing directions. The tests repeat individual histories with complex amplitudes including sine drives.

The next comparison must calibrate geometry independently of this inversion. In particular, assigning area by recovering Z from these frequencies and dividing by η would reproduce the equality for any chosen η.
