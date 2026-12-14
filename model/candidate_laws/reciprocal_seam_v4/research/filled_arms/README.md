# Can motion predict what a store pays for a pair?

**Yes on two prepared arms.** Two moving signals predict a pair cost of
0.02777774 to 0.02777782 radians per matched count. Observers recover
the same gap from a stationary comparison, the recoil of either sign and
a transfer from a separate electric store. The work comparison can run
at fixed charge on each arm. Changing a single price at the join can
reverse a simpler clock reading without changing any of these results.

**The gap belongs to the preparation.** Changing the electric backgrounds
throughout the arms triples it. A different exchange symmetry gives the
same initial load probabilities with lower mean energy. The negative
signal is an added lower in an occupied guide. The positive signal is
a missing lower. Their spatial spin and identity as free particles are
undetermined. No electron mass or OpenWave grade follows.

[Construction and derivation](MODEL.md) · [Detector](compare.py) ·
[Reader](meter.py) · [Store](reservoir.py) · [Scalar identities](Reading.lean)

### What survives the ordinary v4 schedule?

The [source and separation test](PREPARATION.md) produce both field
orientations from zero link readings and prepare the signed order with
about one success in 120 attempts. Independent tracks reproduce the
simultaneous release on that order. On the [disjoint release](CLOCK.md)
two arrival tests agree on a phase gap of .0250086. The work difference
is .0196410. The comparison rules out treating this phase gap as the
energy paid by the holders.

With the same path and every contact [held active](PASSIVE.md), two
moving splittings predict a mean work difference of 1/36 to within
.000008. The first stationary promotion costs .4857242. An exact
width bound separates the mean from a sharp rest reading.

## What do the holders compare?

A comprises holders 0 through 4 and B comprises 5 through 9. They count
continuing records from a matched release, including waits. The initial
sharp reading has one lower at each odd holder. The two arms have their
own contacts. The link 4–5 pays its electric price throughout, with
transfer disabled during free release. The operators describe a finite
comparison on declared paths. They use no archived launch or cosmic clock.

At a selected count the holders rotate a specified combination of
addresses onto one port by booked adjacent operations and read its load.
Each binary probability includes both success and failure. On separate
copies the holders compare the two outward readings of each shared
link and the signs of its exchange. Sum the prices of the measured
electric squares, twice the contact gain times each odd probability,
and the end costs. One phase unit costs six units in the
[v4 work convention](../../CELL.md).

| Comparison on the same guide | Reading |
|---|---|
| First moving port at counts 1 and 2 | .49996645 and .99968732 |
| Second moving port at counts 1 and 2 | .95629138 and .16681140 |
| Pair cost inferred from the two ports | .02777774 to .02777782 |
| Cost inferred from end 0 after opposite turns of the extra lower | .02777777 to .02777779 |
| Cost inferred from end 9 after opposite turns of the hole | .02777777 to .02777779 |
| Sum of field, contact and end price differences after subtracting the matched transfer | .02777778 |

The end tests use line preparation angles calibrated on the moving
ports. They check different probabilities. Both the line calculation
and the work meter use the candidate's phase convention.

### Which part of the reading comes from the join?

Change only the field bias at 4–5 from −2 to −1. At count 57 the raw
stationary comparison changes its imaginary part from +.9999214 to
−.9999214. Run a second comparison of equivalent moving ports in the same
release. Dividing out its phase gives +.9999214 in both settings.
The [full test](test_arms.py) checks four biases, either moving reference
and three counts. It also checks the sign separately. Reversing the
background throughout the arms preserves the two moving probabilities
and reverses the corrected clock.

For a finite sampling control at central bias −1 the reader uses
100,000 independent simulated binary trials at each of 12 settings per
count, at 1, 4, 16, 64 and 256 counts. Seed 311 gives a simultaneous
99% interval of .02754 to .02800. For 60 settings and N trials each,
take a two-sided Hoeffding allowance ε = √(log(12000)/(2N)) plus
10⁻¹⁰ for calculation. Each complex difference has error at most
2√2 ε and the sum of two at most 4√2 ε. Under unit visibility the
phase error is bounded by the sum of the two arcsines. Starting in
[−π,π], retain a delay only when exactly one phase lift intersects the
preceding interval. Count 256 alone fails this test. The finer table
intervals propagate 10⁻¹⁰ per calculated probability with the supplied
apparatus settings fixed. They do not include sampling error.

## What does the store pay?

Two further holders compare a lower on the left with one on the right
of a separate seam. Four interference settings after one wait measure
the signed drop from left to right. At bias −2 the drop is 1/36.
A first device moves this lower to the right while a lower crosses the
join to the left. On the matched setting both reports agree with the
target on .99988582 of trials at 384 counts. Moving the join bias to
−1 shifts the strong transfer to the store setting of opposite sign.
That device measures the raw transfer price.

### Keep the charge of each arm fixed

For the second device a transfer of the store lower to the right
couples to two rightward moves, 3→4 and 5→6, and the reverse process
is also enabled. The central electric records cannot change. The
instrument couples these three moves coherently with strength g/64.
That joint operation, the isolation and its duration are supplied.

Choose one mobile line. Promote a lower from its lower to its higher
frequency on A or B under a fair coherent control. Read the control
in the sum or difference basis. Each sign occurs with probability
one half. In the target, A has a hole on the selected lower line and
an extra lower at rest. B has an extra lower on the higher line and
a hole at rest. Undo that preparation and check the full initial word
together with the store. A missed store or any wrong word fails.

| Store bias | Signed drop | Joint success after sum sign, first line | Second line |
|---:|---:|---:|---:|
| −3 | 1/12 | .00235039 | .00235701 |
| −2 | 1/36 | .99712158 | .99879057 |
| −1 | −1/36 | .00229477 | .00235503 |
| 0 | −1/12 | .00026249 | .00024903 |

The difference sign gives zero target amplitude by reflection followed
by occupation complement. The two prepared alternatives exchange and
the target is even under this operation. Including both signs gives
**.49856079 and .49939528** at the matched drop. The table uses 1,086
counts. The [store tests](test_reservoir.py) check the reverse matrix
element, insensitivity to the central bias and all eight entries against
a separate 200-dimensional calculation.

In the first sum trial the mean guide gain is .02771904. The store
supplies .02776180. Switching off the interaction contributes
−.00004276. These means include missed trials and differ from the
energy of a successful transition. The controller reads the even and
odd joint projections before switching on separate copies. The initial
interaction mean vanishes. The signed difference at the end prices
the switch. The calculation bounds neither the cost of making the
source nor that of the detector outside this exposure.

## Replay

From the repository root with the [model dependencies](../../../../requirements.txt)
installed, print the input probabilities, sample counts, inferred readings
and controls. The tests include the explicit tracks and the independent
calculation of the store transition.

    m=model.candidate_laws.reciprocal_seam_v4.research.filled_arms
    python -B -W error -m "$m"
    python -B -W error -m "$m.screen"
    python -B -W error -m "$m.passive"
    python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
    lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/filled_arms/Reading.lean
