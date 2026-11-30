# Can an independent rod range the held X impulse?

The keyed relay and three separate X phase readers agree on the sides of
the held 8–9–1 triangle. Even if the equal relay ranges are granted as a
physical equilateral rod, the side phases admit two different planar
impulses with the same X, field and work records. Their squared magnitudes
differ by a factor of seven.

## Compare the same held face

The source is the 10M Mamenas–Visser X at row 6,396,870, port 8. The
replay verifies 1,488 posted sign bits and 240 terminal bits and retains
the three actual side postings at sweeps 1, 2 and 1000. It checks the
prior [same-arrival probe receipt](../x_probe_work/receipt.json), including
the exact original aggregate X phase after the held turn. The new
analyzers separately mask the dressed exchange to the two copies of
each directed side in its seven-word chart. They continue to use the
same held turn, charge mark, clear stocks and signed links.

On fresh cohorts the two-rail key instrument sends a private challenge
to the other port of each side in both directions. A reply includes the
receiver's independent key. It takes two relay appointments to return
through the direct side and four to return by the other two sides.
Across six simulated station banks the direct comparisons have 36,855
authenticated returns and nine erasures. The detours have 36,825
authenticated returns and 39 erasures. All 36,864 cut trials erase.
There are zero wrong keys. These are equal ranges in the supplied
relay's appointment clock on the actual cell incidence.
[Keyed range instrument](../../../../row_20/independent_rod/)

The prior probe's positive bin fixes the X preparation. The new
side-resolved phase reads range from 2.09076 to 2.10590 radians, with
simultaneous 99% counting half-widths below 0.04044 radians. Every
side interval covers one third of a turn. With the probe parked every
side interval covers zero. Both quadratures record phase signs and
refusals in separate cohorts.

## Two impulses give the same records

Assume a physical planar equilateral triangle of side length $L$ and
write the first two directed impulse projections in units of $2\pi\hbar$
as $u,v$. Closure gives the projections $(u,v,-u-v)$. The side phases
are periodic by one turn. Both triples $(1/3,1/3,-2/3)$ and
$(4/3,1/3,-5/3)$ give the same three phases. The inverse Gram matrix
for two directed sides separated by 120 degrees gives
$|p|^2/(2\pi\hbar/L)^2=4(u^2+uv+v^2)/3$. The two triples give $4/9$ and
$28/9$, respectively, for every positive choice of the common length.

Their phases also agree as complex amplitudes at every marked word.
The word at home is shared. The next two words have cumulative
projections of $(1/3,2/3)$ turns or $(4/3,5/3)$ turns.
The integer differences leave the archived held-X comparison law,
the signed link and field law, and the preceding pulse's probe and
store law unchanged. The measured probe debit gives the same work
record for both lifts, and the local booked turn supplies the same
zero rung change. Lean proves the full-side phase equality, the
different squared lengths, and the resulting obstruction to a decoder
from the shared records.
[Exact projection and observer-record implication](RadarImpulse.lean)

A phase reader at a supplied half-side point of the first seam gives
sine values of $+\sqrt{3}/2$ and $-\sqrt{3}/2$ for these two lifts.
That control specifies a differentiating measurement for this pair.
The held simulator records reach the booked ports. A native sub-seam
reader or independently certified momentum range is still needed
to select a physical impulse, along with a motion-dependent energy
increment on a free X arrival for the mass-shell theorem.
[Physical mass-shell increment](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean)

## Replay

From the RER root, check the [receipt](receipt.json) without rewriting it.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.x_radar_impulse
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search/x_radar_impulse/RadarImpulse.lean)
```
