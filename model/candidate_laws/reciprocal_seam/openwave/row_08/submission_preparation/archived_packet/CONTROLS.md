# Row 8 controls and falsifiers

**Gate G3.** Local grade Partial. Filing verdict HOLD. Every control below was executed by the research record before
this package was assembled; all of them are retrospective. R8 stands for
[`model/candidate_laws/reciprocal_seam/openwave/row_08/`](../../model/candidate_laws/reciprocal_seam/openwave/row_08/README.md).

## Claims, falsifying records and executed controls

| Claim | Record that would falsify it | Executed control and outcome |
| --- | --- | --- |
| Both conjugate readings clear with probability 1/2 at one ordinary strict contact | A pair-arm restoration probability other than 1/2, or a positive restoration on a single-switch arm | Pair: 1/2 (two collar histories of probability 1/4 each). Service withheld on the same pair: 0. Negative-only and positive-only switches: 0, both quiet with blank collars. Reference arm: 1. [native-channel.json](data/native-channel.json) |
| The pair is a conjugate pair on its reference | J with endpoint reversal fails to fix the pair or to exchange the single switches | J fixes (double, vacancy) and (upper, lower) and exchanges the switches; the signed intertwining identity holds on 16 primary and 16 full-booking columns with strict collar phase −1. Omitting that phase makes the conjugated coherent output orthogonal to the native one (squared overlap 0). [R8 NATIVE_CHANNEL.md](../../model/candidate_laws/reciprocal_seam/openwave/row_08/NATIVE_CHANNEL.md) |
| The pair disappears into the vacuum | A positive whole-vacancy probability for the absolute positive four-stock and negative single-stock pair on vacuum | Whole-vacancy probability 0 after all 55 forward primary terms and 49 full exchanges. The claim is therefore stated relative to the two-single reference only. [native-channel.json](data/native-channel.json) |
| The clearing branch launches an outgoing field pulse | Zero far energy on the clearing branch of the curl-free preparation, or nonzero far energy on its nonclearing branch | Clearing: 35/408. Nonclearing: 0. Held strict input with service withheld: 0. Ordinary restored reference: 0. [radiative-readout.json](data/radiative-readout.json) |
| The two disappearing charges set the radiated energy | Equal outgoing energies at equal input field energy with opposite incoming circulation | k = −1 gives 0 and k = +1 gives 35/102, both at input field energy 77/72, on identical matter records. This control changes the property and the claim is not made. |
| A remote observer weighs the pulse | A far reconstruction that differs from the complete-aperture energy | Equal on every branch. Five differences leave a nonzero packet invisible against an unknown static offset, so six are required; the six-difference determinant is −68/3486784401. [R8 RADIATIVE_READOUT.md](../../model/candidate_laws/reciprocal_seam/openwave/row_08/RADIATIVE_READOUT.md) |
| Separated conjugate excesses meet and clear | Positive joint probability without motion or without a contact | Outer launch at 74 beat periods: 0.499985433. Service withheld at the same exposure: 0, although the double reaches the mouth with probability 0.999970865. Mouth bond shuttered: 0. Zero flight exposure: 0. A lead pointer copied halfway: 0.249992716. [incoming-collision.json](data/incoming-collision.json) |
| The archived contacts show the event across the camera | No camera clearing branch signals away from its source | 17 of the 20 archived clearings signal remotely on matched replays; the 17 archived nonclearing branches make no pulse; eight sources have zero measured curl on every face. [contact-survey.json](data/contact-survey.json) |
| Loss of the original local readings is annihilation | Loss of both original pair readings without a return to the reference | Balanced guide: both original pair readers read even with computed probability 0.884674 at exposure 4, and the complete joint return to the stationary reference has probability 0 at every exposure. Loss of a local signal is therefore no evidence of annihilation by itself. [balanced-collision.json](data/balanced-collision.json) · [R8 BALANCED_COLLISION.md](../../model/candidate_laws/reciprocal_seam/openwave/row_08/BALANCED_COLLISION.md) |

## (a) Changed-law control on the row's own object

**Not run.** No experiment of the record keeps the alphabet, the routing and the symmetry of the candidate and changes
the rule on the rank-49 contact. Two neighbouring tests exist, and neither is a changed law on this object:

- A booked exchange of two opposite single stocks produces the same final endpoint stocks, signed current and every
  later remote field reading as the clearing strict branch. It is a different operation of the same law, and it
  returns the same field record. The claim is narrowed accordingly: the remote field record alone does not
  distinguish annihilation from a booked exchange. The incoming loads and the strict collar do.
  [R8 CONTACT_SURVEY.md](../../model/candidate_laws/reciprocal_seam/openwave/row_08/CONTACT_SURVEY.md) · [test_contact_survey.py](../../model/candidate_laws/reciprocal_seam/openwave/row_08/test_contact_survey.py)
- The premise test of the seam field on matter changes the coherent weight of the face step (an electric word phase).
  It runs on one cell and on the Level 1 route, not on this contact.
  [Seam field on matter](../../model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/README.md)

A changed law on this object would be, for example, the strict write with a flux gain other than one on the same
contact and reference. The Gauss law of the seams fixes gain one as the only gain that keeps every owner's Gauss
reading ([paper fragment, `prop:rs-gauss`](../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L334)),
so such a control would test the field pulse against a law that breaks Gauss's law.

## (b) Planted effects the instrument detects

- The far calorimeter recovers the energy of every one of the six free-field directions and of all their pairwise
  sums, each with a static offset added at the seam. [test_radiative_readout.py](../../model/candidate_laws/reciprocal_seam/openwave/row_08/test_radiative_readout.py)
- The contact survey reproduces the first arrivals on all 188 faces for each of the 37 sources and all 1,755 binned
  readings at the 27 nominated receivers by direct native field updates. The record keeps its independent field and
  mutation controls in [test_contact_survey.py](../../model/candidate_laws/reciprocal_seam/openwave/row_08/test_contact_survey.py);
  this package did not rerun them.
- The 24-bit receiver resolves 23 of the 27 signals that can reach a remote face on the camera. The four it misses
  stay below its threshold within 64 ticks. [contact-survey.json](data/contact-survey.json)

These detect a planted effect and earn no emergence credit.

## (c) Gates that are identities and can only pass

- **Probability 1/2.** The specification registers the strict write with two terms of probability 1/2 each. The
  gate tests the implementation against the declared law.
- **Far energy equals the complete-aperture energy.** Once the six-difference map is invertible, the decoder
  reconstructs the full free-field state, so equality is an identity of linear algebra. The determinant gate is the
  part that can fail.
- **(1 − R)/2.** The unit contact current splits orthogonally into its gradient and face parts, so the two squared
  norms sum to one. The value R = 169/204 depends on the chart and can fail; the split cannot.
- **Gauss law and charge totals.** Preserved by every strict and quiet repair, booked exchange and source-free face
  step ([`prop:rs-gauss`](../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L334)).
- **Census branches.** Every archived strict contact ends in one of the two native outputs, so a census gate that only
  checks this cannot fail on the law. The restored and persisting counts are archive draws.
- **Integrity mutations of [headline.py](headline.py).** A raised far reading, a dark series offered as the clearing
  record, a reversed far face, a rewritten Level 202 contact and a swapped reference are all rejected. They test the
  replay against the deposited receipts and carry no physical weight.

## (d) Intervals, selection and power of statistical statements

| Statement | Kind | Interval, selection and power |
| --- | --- | --- |
| Restoration probability 1/2 | Exact column computation | No interval; exact rational arithmetic. |
| 161 of 302 sphere contacts, 20 of 37 camera contacts | One archived native draw per contact from the probability 1/2 law | The records state no interval. Selection: every reciprocal strict service in the declared domains, chosen by the material guard alone, with the reference fixed before the outcomes are read. The exact probability 1/2 carries the claim; the counts are draws. |
| 17 and 14 of the 20 camera clearings | Deterministic matched field replays on the archived draws | No sampling. The receiver is nominated by greatest dual-graph distance from the incident faces with ties broken by stored face addresses, a rule stated to be fixed without consulting the wave amplitude. |
| 35/408 and its certified interval [0.0856404, 0.0859244] | Exact rational energy; finite-resolution interval | The interval propagates all seven half-bin uncertainties of the 2⁻²⁴ e receiver through the exact decoder and quadratic meter. The resolution is a commissioned property of the simulated receiver. |
| 0.499985433 per launch | Computed probability from the three-position lead generator | No sampling; a rational enclosure of √297 bounds the mouth probability above 0.999970. |
| 72,031 of 81,531 and 7,731 of 82,234 on the balanced guide | Seeded draws (seed 2026120408) from a computed outcome law | The computed probabilities 0.884674 and 0.093204 carry the claim; a gate on the draws tests the sampler. The record gives simultaneous 99% Hoeffding intervals of radius below 0.0061 for the open-gateway coincidence fractions; the independent-flight predictions 0.0120804 and 0.1048420 lie outside them. Selection: four herald stages from 268,435,456 issued launches per bank, every rejection retained. |
