# Can two negative signals pass one another?

[Preparation](PLAN.md) · [Junction](READOUT.md) · [Six stations](FORK.md) · [Derivation](PROOF.md) · [Law](../../../SPEC.md#release-and-detection)

**2b · A test on a prepared route.** Observer 0 and the far end of
the guide each start with a negative single. They ask whether both
ends read negative again at count eleven. A side reading at six and
one other detector let them distinguish a complete interchange from
a return to the same ends. They can also measure the interference
between these alternatives.

The five stations along the guide span three directions in each of
the four World displays. Each negative goes through all five in
every contributing interchange history. This statement concerns
paths in the release calculation. A detector at every turn would
change the result. The observations are joint frequencies on copies.

## How to read the experiment

Add 1597150000 to these names. The observers use their own continuing
records since release, including waits. Compare equal counts by the
[matched rule](../../../SPEC.md#release-and-detection). The count
specifies where they ask each question. It carries no proper duration.

```text
station        0       1       2        3        4
              790 --- 796 --- 785 --- 1106 --- 1118   observer 0
                               |
                              787
                               5
```

Ask only whether a negative is present. Start at stations 0 and 4.
Each of the other four homes contains one further single. The observers
agree on the opening rule. They need no internal colour report.

* Record station 0 at three on every copy of the corrected test. Keep
  either answer. This protects the sign against coherent surroundings.
* Ask for a negative at station 5 at six and at both ends at eleven.
  Count this joint event against **all** starts.
* Repeat with one extra record at six, at station 3. Count the same
  joint event, summing over both answers at 3. The part with a negative
  at 3 isolates complete interchange.
* Subtract the second joint rate from the first. The ordinary law gives
  **more than 0.000852**. Changing the sign on passage around the other
  negative gives **less than −0.000852**. Recording a route classically
  throughout leaves zero difference when one more copy of the answer
  is kept.

The [operator bound](coherence.py) holds on the span of all 256
specified inputs, including arbitrary quantum references. Omitting
the count-three record gives a simpler test for sharp openings. It can
give the wrong sign on a coherent input. The [counterexample](PROOF.md)
and the correction use the same release.

## Which records are measured?

The [Level 202 registration](PLAN.md) fixes the enrollment, priority,
opening loads and seven first histories. Shot zero fails both opening
tests. The following are **fresh Collider preparations**. The unchanged
first histories locate the apparatus. Neither the primary archive nor
a detector appointment in it records the exchanges below.

[Source enumeration](source.py) gives opening weight 3/32768 for
six singles with doubles at every exit. The two negatives at the ends
and nowhere else cost a further factor 256/15625 for independent
initial singles. The [replay](fork.json) gives 192 openings in
2,097,152 attempts and five with the required negatives. Holding the
placement draws of the first opening fixed and redrawing the singles
gives 118 in 8192. This second sample tests the initial letters on
one placement.

| Fresh shot | Count-eight contrast | Interchange with side and partner recorded | Contrast at eleven | With count-three correction |
|---:|---:|---:|---:|---:|
| 2519278 | −0.009385 | 0.001170 | 0.001950 | 0.002832 |
| 3455878 | −0.009249 | 0.001144 | 0.002106 | 0.002891 |
| 3680240 | −0.010073 | 0.001118 | 0.002307 | 0.002587 |
| 3932131 | −0.009385 | 0.001170 | 0.001950 | 0.002832 |
| 4297274 | −0.007994 | 0.001103 | 0.001672 | 0.002897 |

Only the last column uses the extra record at three. The first
contrast is the difference with and without the count-four mark,
unmarked less marked, with the count-two mark present. Its sign
differs from that of the completed route.

**Blind phase test.** On separate copies the [reader](phase.py)
gets five stations' negative rates through seven and eight joint
rates at eight. It infers a continuous unit phase for the crossing.
It has no input for the true phase, the interior letters or any later
count. Withhold each of the six stations in turn. At eight the question
asks for negatives at 2 and 5. Their complement seeing no negatives
gives the identical event, so either pair member's terminal report
can be omitted. This uses the two-negative inventory. The apparatus
performs the specified unread marks.

All five fresh cases give a phase consistent with +1, with distance
bounds below 0.00404 on the unit circle. Across the 123 preparations
and 204 supplied checks the bound stays below 0.00965. The checks
cross 51 sharp preparations with phases 1, −1, i and 0.6−0.8i.
Every fit covers the omitted early detector, the six later individual
rates and the joint end rate at both eleven and fourteen, and the five
separate interchange tests. Every transposition of two later detectors
fails at least one check. The seven first-history omissions in the
[survey](test_route.py) are a different test.

**Precision.** The Collider supplies the probabilities. The simulation
draws one aggregate binomial count of size 2⁴⁰ per question. This is
an ideal copy budget. Five independent primary openings qualify. The
[error calculation](PROOF.md) gives simultaneous sampling allowance
0.000002916 per rate and twice that per contrast at failure probability
0.001. It covers the simulated draws, leaving uncertainties in the
law, apparatus and observer calibration outside the interval.

## What does the sign tell the observers?

The control is a change to the hopping phase with the same electric
prices and contact order. On this tree every one-negative comparison
is unchanged. The observations distinguish the two-negative phase
conditional on those dynamics. They leave tied any statistics and
interaction phases that give the same total crossing amplitude. In
particular, assigning a spin or identifying an electron would require
spatial rotations, independent exchange comparisons and a common
particle identification beyond this prepared guide.

**Clock and work.** A constant per negative added to the generator
contributes the same phase to every alternative at each matched stop.
All these questions, including the corrected test, cancel it. The
electric price and the exchange rate enter as declared inputs. A
work comparison for a fixed set of contacts does not calibrate a
change of that set. To read a rest energy here the observers would
need a phase reference that compares different inventories or an
independently calibrated equivalent, with the clock and the work of
the preparation included.

## Reproduce

Use the repository Python requirements and Node 22.14.0. From the
OPH root point `OPH_LDC_ROOT` at a checkout of the
[pinned Collider](https://github.com/muellerberndt/large-defect-collider/tree/bdc6d678ede93b2f9f143dc8f764bf515510fa3f).
Only its two browser sources are needed. The [adapter](collider.mjs)
checks both hashes and exposes the release operations in memory.

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.exchange_loop
python -m "$m.replay" "$OPH_LDC_ROOT"
python -m "$m.fork_replay" "$OPH_LDC_ROOT"
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/exchange_loop
```

The two replay commands repeat all primary attempts. The tests
independently check every addressed guard and recreate all counts
from the rate calculation. With the environment variable set they
also compare the Collider gates before rounding. The [junction
receipt](observations.json) stores all simulated count rows. The
[six-station receipt](fork.json) stores the opening addresses, the
five fresh count rows and hashes over every row. The [generator](fork_replay.py)
fixes their order and separate seeds. The count order is 42 early,
eight marked, fourteen later, then the separate five crossing counts.
