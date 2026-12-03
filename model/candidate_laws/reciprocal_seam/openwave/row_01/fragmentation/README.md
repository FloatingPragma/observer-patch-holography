# Row 1 · Can one unit leave three separate thirds?

The exterior visibility result below concerns the primary material and journal interface. The separately replayed electric comparisons now distinguish the parked and moved charge on the matched rank-10 geometry. [Current closed-cut comparison](../closed_cut/NATIVE_READOUT.md)

**Native completed primary repair forbids a change of one third in any
fixed region on the calibrated code.** This is a dynamical restriction on
transfer. The same stock alphabet, totals and detector can register an
otherwise allowed three-way fractional *excess* under a comparison
interaction. **OW-01 remains open.** Neither arm measures a spatial
topological index of a released excitation.

## Named experiment

A rank-13 strict repair belongs to Level 202 observers **1430275750** and
**1430275929**. Their independently archived bytes are 18 and 24, at reciprocal
slots 0 and 2. Its weak singlet is freshly replayed, not taken as a charge
measurement from the archive. The original partner reads its weak label.
Three separate receivers at **1430275751**, **1430275756** and
**1430275745** keep their registered initial single loads. On these replicas
we prepare their three internal codes together in the antisymmetric colour
singlet. Each one has a sharp charge of $+e/3$, although no fixed local colour
was assigned. The four-site charge vector in units of $e/3$ is compared
with the independent reference $[0,1,1,1]$. All five cells and later serviced
neighbours used in this comparison are in the certified Level 202 core.
No new large simulation is needed.

The local charge comparison uses the existing port calibration
$Q=\sum_p c_p H_p$. For the calculation of the instrument, a five-setting
phase read for possible local outcomes $k$ in thirds uses the effect

```math
F_k = A_k^\dagger A_k, \qquad
A_k = \frac15\sum_{j=0}^4 \exp\left[2\pi i j(3Q-k)/5\right].
```

This is a commissioned phase reader, evaluated at the calibrated generator,
not a terminal channel present in the archive. Its Born probabilities agree
with an independent direct spectral reduction. The three values $-3,0,1$
are distinct modulo five. In each simulated start the source and the three
regional observers read their own charge and compare those records with the
partner's record. The phase reader is identical in both arms.

| Arm | Original partner | Regional excess (thirds) | Starts |
| --- | --- | --- | ---: |
| Native, through completed subsequent primary service | Upper | $[-3,0,0,0]$ | 16,463 |
| Native | Lower | $[0,0,0,0]$ | 16,305 |
| Changed four-site interaction | Upper | $[0,-1,-1,-1]$ | 16,514 |
| Changed four-site interaction | Lower | $[0,0,0,0]$ | 16,254 |

The original partner is never used as a control signal. Both partner
outcomes have exact probability one half. The changed operation is the
identity except for exchanging the two orthogonal four-site rays
$|\mathrm{lower}\rangle\otimes|\det_3\rangle$ and
$|\mathrm{upper}\rangle^{\otimes4}$. Both are four-single, colour-singlet
states of the **same absolute total electric charge**. The exchange
preserves those three properties, while allowing the local colour-centre
residues to change. It need not preserve the independent weak action.
The outputs are three local deficits on that specified coloured reference,
not three independently propagating free particles. [Predeclared design](DESIGN.md) · [All paired records and archive digests](results.json)

## Finite implication from the observed interface

The full electromagnetic $2\pi$ turn measures the colour-centre phase.
For each endpoint of every registered primary operation, the executable
checks the entire 49-column support. On the 47 quiet columns, the guarded
write followed by its inverse is identity. The other two columns support
strict singlet formation, and every nonzero write term preserves
$3Q\bmod 3$ on **each** endpoint. In particular the phase result is not
derived by treating the expectation of charge as an individual detector
outcome. Every selected map intertwines the sharp residue projections,
so this also preserves their sectors for coherent inputs. Ordered sequences
compose and finite regional sums preserve the conclusion. Local stock
turns within the stated colour, weak, vacancy and double blocks preserve
the same residue. Explicit transfers that move a colour stock to a
different fixed region need a separate proof.

With matched initial regional residues, no output in that domain gives a
sharp third-unit excess, including inside an occupied coloured
background. Charge-half settings outside the seven-level spectrum are not
counted as a dynamical test. A prepared pair of lower singles also gives a
stable two-unit total through a quiet contact. The law has not been shown
to relax every initial multi-unit configuration to one localized unit.
[Native support and two independent detector calculations](measure.py) ·
[Finite composition and the fractional discriminator](Fragmentation.lean)

The theorem is about specified charge readings and repairs, not a
Gauss-law surface charge. The remaining decisive premise is an exterior
comparison attached to the **released** configuration that returns the
same measured charge on deformed closed boundaries, without consulting
the initial label or delivering the enclosed stock to the detector. A
blank, the matched inside/outside placements and a genuinely fractional
control would distinguish that claim from a route label or a relayed
source report. No official grade, repin or submission follows.

### Why the native records do not yet close the row

At the separate rank-10 Level 202 formation **1597173462–1597173463**, the
first observer's terminal request lost the shared reservation and the second
was assigned no independent source turn. Both have empty incoming and held
terminal records. The archive checks each neighbour independently. The
registered terminal guard also prevents an unrelated source from displacing an
original formed partner. All later primary contacts at either end are quiet.
In the rank-13 positive control the detector does have a booked original
stock. These are different native instruments.

In two conditioned copies of the rank-10 formation, a direct local aperture
at 1597173462 reads 0 or −1. That aperture is a diagnostic, not an added input
to the native journal. The birth coin and collar have identical distributions
in the two conditional copies. They have the same sharp-load records, later
operations, and any terminal record outside the original pair contracts
against the same exterior density operator. The journal's successive home
record unions therefore generate identical readout laws. For any exterior
effect $E$, the probability difference is

```math
\operatorname{Tr}[(I\otimes E)(\rho_{0}-\rho_{-1})\otimes\sigma]
= \operatorname{Tr}(\rho_0-\rho_{-1})\operatorname{Tr}(E\sigma) = 0.
```

Thus on this fixture **no postprocessing of the current native seam,
terminal and census records** can infer the released charge at that station.
The failure is exact on that interface, not a shortage of trials. A booked
material read elsewhere shows that this is not a prohibition on measuring
electric charge. A spatial field channel must create a different exterior
record on this matched comparison before it can close OW-01. [Raw reciprocal
and terminal records](boundary-visibility.json) · [Source-backed no-go and
diagnostic](boundary_visibility.py)

## Reproduce

From the RER checkout, run with NumPy and SymPy. Add
`--material /path/to/level202-r3000/material` to verify every input hash
and re-extract both endpoint records from the raw material release.
Without that argument the already authenticated compact receipt suffices
to regenerate the new compared outcome counts.

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.fragmentation.measure --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_01.fragmentation.boundary_visibility
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_01/fragmentation/Fragmentation.lean)
```

[Official criterion](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#simplest-test-per-criterion)
