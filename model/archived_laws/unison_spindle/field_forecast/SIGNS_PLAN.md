# Which distant meters carry a choice that no load can carry?

**2a · Observer measurements.** A successful [prefix forecast](PLAN.md)
can exploit common history. Test the response to signs of
independent opening comparisons on the same [reserved Level 2
settlements](PANEL.md) of Unison Spindle and Loom. This design
follows inspection of the earlier 384 preparations. Several
layouts, detectors and time weights were tried there.
Generation of the new panel is in progress. This plan
precedes reading its outcomes. The final law has not been found.

## 1 · What is changed?

For a contact take its two opening readings at report zero.
Define z as lower minus higher divided by √12. Use the sign
only if the incoming load total is even on that appointment.
Flipping it there preserves both resulting loads. Check this
for both legal orders with all eligible signs reversed.
Require no ties and the unpulsed experiment. Later winners
depend only on fresh differences of the two openings. The
electric mean cancels. No actual later report enters the
input. Use matched field records only once.

## Pick the circuits before the signs

Use corner distance in contact steps d = 1, 2 and 3. Let
D be the distance from each corner to each contact, taking
the nearer end of the contact in the corner graph. In the
notation of the prefix forecast set A = −C Cᵀ with the
diagonal zeroed. Use H = Aᵈ C restricted to D = d and
zero elsewhere.

Choose a set R of receiving corners such that a large
sum of squares of H survives. A contact is eligible for
sending only if its minimum distance from R is at least d.
For each of 96 permutations of all corners from NumPy
default_rng(1285+d) start with all columns and no rows.
Try adding each row and removing the newly excluded columns.
Accept a strict increase in the retained sum of squares.
Take the highest scoring final set, breaking ties in favour
of the first permutation. Keep as sending contacts S those
at minimum distance exactly d. The receiving electric
contacts J have both ends in R. Report the addresses.
Do not require an optimum.

## Two predictions

For each contact e in S a single end can compute
sin(z_e) times the indicator of an even total. Apply the
fixed column H[R,e] to that scalar and sum over S for the
loop prediction. Multiply that prediction on the left by
the electric impulse matrix −2 C[R,J]ᵀ diag(1/m_R)
for the electric prediction. Use no other first settings
in either prediction.

The loop outcome on R is g from the prefix plan. For
each contact in J use the mean of the closing and the
following opening average, in the lower home's convention.
Use the closing alone for index 11. Never subtract measured
transfers. Restrict to preparations with at least twelve
active reports and retain the excluded count.

Weight the outcomes at indices zero through eleven and
sum. The following rows are in that order. The weights on
the longer paths shift the window by two reports per step
as a control for a possible later response.

| d | Loop | Electric |
| --- | --- | --- |
| 1 | 0 1 2 2 0 −1 −2 −2 −1 0 1 1 | 0 0 1 2 2 1 0 −1 −2 −1 0 1 |
| 2 | 0 0 0 1 1 2 1 0 −2 −2 −2 −1 | 0 0 0 0 1 2 2 2 0 −1 −2 −2 |
| 3 | 0 0 0 0 0 1 1 2 1 0 −2 −2 | 0 0 0 0 0 0 1 2 2 2 0 −1 |

## Decisions

Take the sum of prediction times outcome. Before summing
over contacts this is a sum of signed contributions, one
per start and sending contact. Divide by the square root
of the sum of their squares to give Z. Each contribution
includes all receivers and times for that sign. Test the
null of sign-independent readings with the one-sided upper
bound exp(−Z²/2) for positive Z. A zero denominator leaves
the comparison unresolved.

Repeat using only the readings at index d−1 for each
earlier control. Use twice the exponential bound on |Z|
for these two-sided controls. A rejection here suspends the
corresponding claim. Require both instruments for a joint
result. Each of the twelve tests has cutoff 0.0005, for
a total allowance of 0.006. Keep the two meters separate.

**2b · Scope.** This is a joint test of dependence on the
chosen signs in the integrated responses. It measures no
velocity, individual first arrival, flight time or depth.
A positive result does not specify which one of several
signs was carried or which receiver carried it.
