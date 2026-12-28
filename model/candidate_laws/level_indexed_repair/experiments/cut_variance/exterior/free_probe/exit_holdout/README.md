# When does the last payer remember a prior source?

Across **26,980 enrolled source–launcher comparisons**, the terminal
door changed on every one of the 4,173 trials where the isolated source
and isolated probe used the same exit. It stayed fixed on all 22,807
where the isolated exits differed. The second prediction follows from
the finite count law. The first was an empirical forecast from two
earlier bounded openings with source 0. It transferred to both fresh
bounded openings, to source 45, and to the complete Level 2 opening.
[Frozen plan](PLAN.md) · [All cohort counts and native controls](results.json)

**2a · Observer reading.** At clearance each working home retains one
unit. In matched repetitions release a single probe at home p, either
alone or after a grant at source s has run to clearance. Each subsequent
probe transfer is paid by the current holder. The last payer records its
absorbing door as (home, outgoing side). Compare those codes across the
two preparations; each issue is dated by its payer's own entry and
credit. No time comparison between final payers is needed.

| Opening | Source | All working starts | Equal isolated exits, probe changes | Different isolated exits, probe protected |
|---|---:|---:|---:|---:|
| Bounded 202, seed 1502 | 0 | 6,426 | 217 | 6,209 |
| Bounded 202, seed 1502 | 45 | 6,426 | 441 | 5,985 |
| Bounded 202, seed 1503 | 0 | 6,426 | 606 | 5,820 |
| Bounded 202, seed 1503 | 45 | 6,426 | 1,671 | 4,755 |
| Complete 2, seed 1502 | 0 | 638 | 619 | 19 |
| Complete 2, seed 1502 | 45 | 638 | 619 | 19 |

For two grants in opposite orders, write S and P for the isolated
source and probe exits. Write P′ for the probe exit after the source,
and S′ for the source exit after the probe. Equal total counts on
every absorbing door give the same multiset {S,P′} = {P,S′}. If S≠P,
the copy of P on the right forces P′=P. If S=P, cancellation gives
P′=S′ but leaves open whether P′ differs from P. The table supplies
that last comparison on the registered preparations. Its rows enumerate
fixed openings and launchers; they give no independent-trial estimate
for untested openings. [Finite exit implication](../ExitReading.lean)

**2b · Matching the terminal records.** Replaying the isolated flight
and advancing each visited payer's ordinary cyclic door forecasts every
launcher. For each cohort the native engine then settled the selected
changed and protected probes in both grant orders. The decoder read
29,640 outgoing payments in the resulting 48 flights, checking the
working recipient's corresponding payload and incoming door and all 48
absorbing issues. Each pair of release orders had identical total
counts on every paying door. There were no forecast disagreements to
select. [Archived native opening and paid words](native.json.gz)

For example, on bounded 202/1502 the isolated source 0 and isolated
probe 5 both exit through payer 706, side 0. With the prior source,
probe 5 exits through payer 1420, side 0. The probe's terminal credits
are 539 at 706 and 423 at 1420. Probe 1 stays at (1420,0) with or
without the source. Thus a matched launch can read the presence of a
previously cleared source from one terminal door. A protected terminal
allows changes earlier in the flight. On complete 2/1502 the two
sources have the same isolated exit (275,1) and the same 619 changed
launchers, so the changed/unchanged flag alone cannot distinguish those
source locations. On bounded 202/1502 the two isolated source exits
differ, so their changed-launcher sets are disjoint. This is a memory of
source preparation in the probe record. Interpreting it as a gravitational
deflection would require an independent direction, distance and ordinary
source calibration. No gravitational coupling or row grade follows.

Run `python3 -I -S -B holdout.py` with Python 3.10 or later to reproduce
the full launch survey from the saved openings and check the native
records. With NumPy and a C compiler, `python3 -I -B measure.py`
recreates the openings and all selected native continuations.
[Readback](holdout.py) · [Native acquisition](measure.py)
