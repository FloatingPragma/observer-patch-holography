# Folio

[Rule and memory](SPEC.md) · [Executable law](candidate.py) · [Scorecard](SCORECARD.md) · [Geometry](GEOMETRY.md)

**Can one observer tell which of two groups of clocks gained more ticks, even when the observers lack a shared time?**

In Folio a home keeps twelve accounts called tabs. A tab with a positive balance asks four questions. Four yeses together send one unit to a randomly chosen contact. Each payment makes the next yes a little less likely at that tab. Every answer leaves a record, including answers on attempts that fail.

Observer 0 uses the fourth answer at its own tab 6 as a clock. It compares two groups of 79 clocks reported by other homes between its 12th and 24th ticks after a specified opening. Its reports tell it which events had to precede others. Some events remain unordered. Folio lets the observer calculate the **smallest and largest possible clock difference** across every alignment that respects those records.

In three preparations with an imposed imbalance, the clocks on tab 9 gain more ticks on average than those on tab 5. The sign survives every allowed alignment. A control with no initial imbalance between the two sides permits either sign. Two measures of distance calculated from the same reports also grow in the three preparations.

This is why Folio is a candidate. One interaction supplies the clock readings, the ordering constraints and the counts used to test a spatial description. A fixed network with changing waiting times also explains these measurements. The [round-trip test](GEOMETRY.md#four-directions) identifies a missing comparison for a physical spacetime interpretation. **The final OPH law remains open.**

The [return experiment](return_clock/README.md) shows when a sender can gain a tick simply by going first. It compares the answers at both ends of a direct reply.

## Try one observer

From the repository root, with the [model dependencies](../../../requirements.txt) installed, run

~~~sh
python -m model run folio --level 1 --seed 20270714 --observer 0
~~~

The twelve entries in `records` give that home's readings. In `comparison`, look for `tick_difference_total` equal to `[243, 388]`. Dividing by 79 gives **3.08 to 4.91 extra ticks** on average. The entries in `distance_thousandths` bound a distance along the tabs in the two successive windows. They use a supplied length unit.

For a smaller run, `python -m model run folio` prints the local readings on 20 homes. The four comparisons use 80 homes. Each run executes the repair to settlement and delivers the reports. The [replay](replay.py) repeats all four preparations and checks the complete reports against [their recorded digests and measurements](measurements.json).

~~~sh
python -m model.candidate_laws.folio.replay
python -m pytest -q model/candidate_laws/folio
~~~

These are native Python replays. The largest example retains over three million attempts. To repeat just the smaller gradient, append `--seed 20270714` to the replay command.
