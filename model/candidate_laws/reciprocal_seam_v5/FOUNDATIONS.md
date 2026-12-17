# Foundations of Reciprocal Seam v5

[Scorecard](SCORECARD.md) · [Checks](foundations.py) · [Results](foundations.json) · [Consensus proof](Consensus.lean) · [Registered law](SPEC.md)

Each section states what observers record, what follows from it and what is open. The archived runs belong to release `20261216-recorded-seam-v5`.

## Support

**A1.** Each home has three gateways. The homes around one corner form a ring. Neighbouring rings share two homes, and three rings meet in one home. On the complete spheres of Levels 1 to 4 the rings close into one oriented sphere, twelve with five homes and all others with six. Each ring of the spheres from Level 2 up sits at a ring of the next coarser sphere or between two of them. Sending it there covers the coarser sphere exactly once, with the same orientation. Every home has the same booked service with its [twelve currents](#currents). Open: one rule that carries this service from a sphere to the next finer one.

## Agreement

**A2.** Both ends of an accepted contact hold the same pair of loads, and connected homes hold the same [journal entries](#consensus). On Level 202 seven observers [agree](research/holography/receivers/SURFACE.md) on the reports of 152,773,440 homes. Accepted contacts also carry the pointed chart of a cell from home to home. On each of the four spheres, closed routes from observer 0 return it turned by every one of the sixty rotations of the cell. The registered pulse words turn a stock along with the chart, by 120 operations that the twelve currents generate. The routes compare charts. No archived stock has travelled around one. Open: agreement between spheres of different level.

## Randomness

**A3.** Two ends that compare loads know the total. The balanced outcomes with that total are one pair of loads for an even total and two for an odd one. Relative entropy to the uniform reference has one minimum on them, the even spread, for every positive weighting of the two ends. The law gives exactly these chances for all 49 inputs at 13 fields. On Level 202, 71,534,086 ties kept their placement and 71,538,184 exchanged it. Open: one such choice for the history of a whole sphere, and its behaviour between levels.

## Records

**FT-RECORD.** Each end writes both incoming loads into its own register. The nine possible pairs are orthogonal projectors that add to the identity on the 49 stocks. The home reading has a register of its own, which the pass leaves unchanged. The [sphere reader](spheres.py) compares both ends of every accepted contact on four complete spheres and [rejects](test_spheres.py) a changed report.

## Consensus

**FT-CONFLUENCE.** An owner publishes a new journal version when an enrolled neighbour holds the reading of a home that it lacks. [Consensus.lean](Consensus.lean) proves for every finite set of homes, and so for Level 202:

- The journals are final exactly when all enrolled neighbours agree.
- Two owners that are ready to publish reach the same journals in either order.
- Each version lowers the number of missing readings.
- Equal home readings give equal final journals in every order of service.
- Every order of a pass that respects the sealed priority leaves the same stocks and receipts.

The [engine](../reciprocal_seam/engine.py) reproduces the proved journal entry by entry on Levels 1 and 2 and gives one digest in four orders of service. Eight random orders of the pass leave the archived stocks on Levels 1 to 3. The priority itself belongs to the preparation, and one pass can leave strict pairs.

## Locality

**FT-LOCAL.** The write of one contact is complete on its 49 stocks at each of 13 incoming fields. By the [locality theorem](../../../Lean/ObserverPatchHolography/Locality/NoSignalling.lean) an observer with separate registers keeps the same statistics when the outcomes are summed.

**FT-FLOW.** For every pair of vacancies and singles at seven fields, one matched contact has a real symmetric generator. Its exponential is a continuous group, and the step of unit length is the [registered release](dynamics.py). The [converse theorem](../../../Lean/Dynamics/StoneConverse.lean) makes the generator unique up to a constant. The parameter counts matched contacts.

## Probabilities

**FT-BORN.** The law supplies a quantum state and a complete family of writes. The [event grammar](../../../Lean/EventAlgebra/NativePublicEventGrammar.lean) then gives each public reading one positive effect. Equal effects have equal probabilities, and disjoint events add. The check compiles 1,188 histories of a contact with up to two free steps, the paired report and a second report called by unequal loads. Each paired report has the same effect when either end computes it, with and without the second report. The registered pass makes one report per contact, so a report after a free step is a separate preparation. After one free step the report of a neutral upper beside a vacancy is the phase-sensitive projector (I − Y)/2. Open: the trace rule from the frequencies of observers alone.

## Currents

**FT-CURRENT.** The [exact certificate](../reciprocal_seam_v4/CHARTS.md) of the booked port service has twelve independent generators on a single stock, a positive trace form, closed commutators and all sixty proper rotations. V5 registers the same service. A stock delivered after a recorded tie keeps all [twelve directions](SPEC.md#cell).

The archived trials show them. Level 202 holds 33,600,427 stock trials and 2,570,658 strict-pair trials over 157 pulse programs. Reversing one port pulse changes their clicks in twelve independent directions. The weakest stands 14.6 standard errors from zero. The twelve detectors between the triplet and the doublet stay at one half in every program, also for the 132 ordered pairs of ports. The clicks are seeded draws, so they test the archive and its reader against the registered service.

The [finite theorem](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L184) turns these properties into the algebra su(3) + su(2) + u(1).

**FT-GLOBAL.** On a stock the currents generate the [traceless block algebra](../reciprocal_seam_v4/CHARTS.md) of a triplet and a doublet. Its group is (SU(3) × SU(2) × U(1))/Z₆. [Lean](../../../Lean/Screen/Z6Descent.lean) computes the six-element kernel. Some closed routes of accepted contacts bring the cell back unturned and reverse the sign of the doublet, so the sixty rotations act through their double cover. Open: measurements of loops, flux and charged lines that select this quotient.

**FT-MATTER.** A single holds a triplet of charge 1/3 and a doublet of charges 0 and −1. A strict repair forms the doublet pair, and the registered delivery moves a single with its internal state. Open: spin, chirality and families, which need the reconstructed field.

## Replay

From the repository root:

```sh
python -m model.candidate_laws.reciprocal_seam_v5.foundations
python -m pytest model/candidate_laws/reciprocal_seam_v5/test_foundations.py
```

`--tally FOLDER` reads the booked trials again from the archived observations into [clicks.json](clicks.json).
