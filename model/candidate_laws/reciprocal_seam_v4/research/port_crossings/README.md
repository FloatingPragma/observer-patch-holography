# Can two delivered charges exchange by using the ports that set their price?

**Yes, on this prepared junction.** For aligned copies the
difference detector fires in every simulated trial on both arms.
On fresh copies of the difference output the receiving clocks
give .15766687 to .15766745 phase units above parking per matched
count. The [work readings](../port_motion/METERS.md) enclose the
same line. These measurements identify a response of the charged
contact. The comparison supplies no absolute electron mass.

## Which records distinguish the mechanisms?

* **1 · Substrate.** Use two independent copies of the
  [occupied source and finite selection](../port_motion/HANDOVER.md).
  The experiment changes the two-stock crossing. Each move goes
  into a vacancy. A [junction](JUNCTION.md) orders spatial turns
  by its incident readings. A turn is a sequence of 34 charged
  swaps on neighbouring ports. No signed two-stock gate, spin
  register or table of lifted rotation matrices acts at the
  junction.
* **2a · Observer measurements.** L runs the experiment on two
  left outputs, R on two right outputs in separate runs. Each
  receives one accepted stock at A and another at B. Their
  partners stay outside the instrument. H compares exchange
  and return. A measures the price, the two bearing orders and
  the far charge on separate copies of the aligned difference
  output. The matched counts start at the corresponding local
  releases. They have no laboratory time calibration.
* **2b · Shared records.** Match the two source flags, side,
  drop, receiver settings and refusal records to the pair of
  arrivals and the terminal result. Each side compares bearings
  in one common port convention. Agreement covers these six
  preparations on the stated banks. It requires phase coherence
  between the two histories.

| Second bearing relative to first | Difference rate forecast | Same axis on both active spokes |
| --- | ---: | ---: |
| Aligned | 1 | 0 |
| Adjacent | .861803 | .138197 |
| Two edges away | .638197 | .361803 |
| Opposite | .5 | .5 |

The [two-source replay](experiment.py) agrees with all 72
[predictions](TEST.md) and 72 repeated-axis controls. Maximum
absolute differences are .0000151 and .0000204. Keeping a distinct
record of the history gives .5, with a largest observed departure
below .000008 on aligned inputs. This test distinguishes the
repeated axis and the recorded history from the two coherent
axes. A supplied minus sign reproduces the exchange rates too.
The implementation distinguishes those explanations.

## Does the receiving bank recover the same line?

| Drop | Both selected given two emissions | Left work | Right work |
| ---: | ---: | ---: | ---: |
| 0 | .000870 | .157602 to .157732 | .157604 to .157734 |
| 18 | .000854 | .157607 to .157737 | .157603 to .157732 |
| 162 | .000222 | .157613 to .157743 | .157602 to .157732 |

The joint yields are rounded model probabilities. Both the sum
and difference outcomes enter the [work account](METER.md).
The charge estimates at count 140 contain −3 colour units per
excess at L and +3 at R. All far excess intervals overlap the
single-stock prediction .99783 to .99817. The perpendicular
bearing comparison gives zero observed sum counts and at least
1.67 million difference counts per bank.

Keeping a copy of the total tip count preserves the exchange
rates but gives mean work .824471. Omitting the meter echo also
preserves the sign and gives 1.480507. A successful exchange test
alone can therefore miss a change of the transmitted quantity.

## Can the same order rule support the occupied source?

The [binary tree construction](TREE.md) gives the occupation
signs on both the source and the 72-seat guide. Its joint
generator agrees on all 625 columns of the paired source.
Repeating an axis throughout that source preserves the
one-stock guide but gives an invalid near output on 11.5%
to 26.1% of emissions. The single-stock test misses this
change.

The phase law, ordered junction, paid transfers, matching of
clocks and coherent switches are construction choices. The
guide uses simultaneous terms built from the whole routes.
The [meter account](METER.md) covers the separate pulsed
junction. It gives no implementation of that simultaneous
generator by scheduled pulses. The experiment establishes
neither general spin and statistics nor invariance of the line
under a change of apparatus. An additive energy proportional
to conserved charge is invisible. This separate construction
makes no change to the registered law, scorecard or OpenWave
pin. Transfer of the other physical predictions is unproved.

## Replay

From the repository root with the model environment, run

```sh
python -m model.candidate_laws.reciprocal_seam_v4.research.port_crossings
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.research.port_crossings
lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v4/research/port_crossings/Reading.lean
```

The [JSON output](__main__.py) includes the seeds, flags, counts,
prices and controls. [Tests of the paths](test_transport.py),
[complete junction actions](test_junction.py) and [receiver
predictions](test_experiment.py) cover different parts of the
argument. The [occupied checks](test_occupied.py) compare the
two generators. [Lean](Reading.lean) checks reordering, the
meter count identity and the path parities.
