# Must the same reading involve motion and less than one turn?

This follow-up concerns the [joint Spindle operation](PLAN.md).
The final law remains open. The Level 1 results for common
angles and fast turns motivated it. Use only Level 2 for
this test. Define it before scoring the Level 2 panel.
Use both Level 2 selections, the same receivers, addresses,
draw law, signs, error allowance and fixed forecast. Keep
the Spindle and Loom controls on the identical settings.

## 2a · A union for every sign

Allow each sign to have its own pair of angles.
Can each triplet independently be almost stopped
($|x|\le1/16$ radian) or hide at least one full turn
($|x|\ge2\pi$)? Use the [same bound](LOCAL_PLAN.md) on
fast signs. For slow signs first keep $y=\rho x$ with
the Spindle ratio, then allow an arbitrary doublet phase.
Use 32 equal subdivisions of the slow interval. Take
the outer probability interval over both alternatives
at every sign. No common choice between them is required.
Use the larger interval even when it fills a gap.

Use the likelihood ratio against the nearest allowed
probability. At risk 0.0005 per test, omit enough of the
largest positive log contributions to reach the cutoff.
If the sum starts below or at the cutoff, report zero.
Otherwise the number omitted is a lower bound on how
many signs require intermediate motion. Also group the
positive contributions by starting address, and separately
by settlement, before omitting them. Use the same cutoff
for all three summaries of the same product. Report all
twelve tests, with total risk at most 0.006.

## 2b · Scope

A positive bound would force some hands to move within
one revolution on this operation. Counting different
starting addresses does not locate the particular hands.
Repeated addresses across settlements count only once.
All results condition on the apparatus. No sign alone
measures a proper duration or identifies a particle.
