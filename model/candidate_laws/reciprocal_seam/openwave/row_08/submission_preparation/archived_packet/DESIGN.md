# Row 8 design: two conjugate charge readings clear and a remote observer weighs the outgoing field

**Gate G0.** Local grade Partial. Filing verdict HOLD. Every result in this package was computed before this design was
written down. The design states what the records hold; it is no prospective registration (caution 7.10).

## The row and the candidate

Official criterion OW-08, "Antimatter + annihilation": "Observe a particle and its conjugate convert into radiation.
Resolve the two- and three-photon positronium channels as follow-up measurements." Simplest test: "pair annihilation
to radiation; follow-on: positronium 2γ/3γ". Regime: both. [Local copy of the criterion](../../model/evaluation/openwave_criteria.json) ·
[Upstream table at a592cc6](https://github.com/openwave-labs/openwave/blob/a592cc61258c1f786aa7d8ceec5b17746bc5de3f/MODELS.md#simplest-test-per-criterion)

Candidate: Reciprocal Seam, [specification](../../model/candidate_laws/reciprocal_seam/SPEC.md), electric release
`20261203-electric-seams-v1`. Domain: the rank-49 strict contact of the radius-7,904 Level 202 shard (manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`), its three-face field aperture of 16 seams, the
three-station lead of the incoming comparison, the 37 strict contacts of the radius-24 camera and the strict contacts
of the complete Level 1 to 4 spheres of the same release. This is a different candidate from the official M10 pin
(Interval Echo). [PIN.md](PIN.md)

## Clauses of the simplest test

| Clause | Observers and their records | Observable computed from the records | Interpretation | Control |
| --- | --- | --- | --- | --- |
| A particle and its conjugate | Owner 1557806151 reads a double, owner 1557806150 a vacancy, each against a declared two-single reference (upper weak single at the former double, lower weak single at the former vacancy) | Relative charge in thirds of e: −3 at the double, +3 at the vacancy; loads 2 and 0 | Conjugate weak charge excesses: the involution J that complements both weak occupation bits and reverses endpoint order fixes the pair and its reference and exchanges the two single switches | Each single switch alone (−e only, +e only) and the reference itself; the absolute test against the complete matter vacuum |
| Convert | The same two owners after one ordinary strict service, with the collar receipt | Probability that both relative charges and both loads read the reference | Both conjugate readings clear together | Service withheld (probability 0); single switches (probability 0); booked exchange of two opposite singles |
| Into radiation | Owner 1557806886, which shares neither endpoint, reads its seam to 1557806887 seven times on the field step h = 1/3 and subtracts the held control | Free-wave energy reconstructed from six successive differences of its own seven readings | Energy carried away by an outgoing field pulse, in squared-field units | Nonclearing branch (dark); held strict input (dark); incoming circulations k = −1 and +1 at equal input field energy |
| Radiation reaches distant receivers in general | Receiver owners on the 188 faces of the radius-24 camera, one nominated per source by a fixed geometric rule | First tick at which the binned face reading departs from the reference, within 64 ticks at 2⁻²⁴ e | The clearing branch signals away from both source owners | The 17 archived nonclearing branches (no pulse); eight sources with zero measured curl |
| Follow-on: positronium 2γ and 3γ | None in the records | None | Needs quantized field modes with two helicities, a number-resolving receiver and a bound pair with spin | No test |

## Supplied inputs and the kind of each piece

| Piece | Kind | Source |
| --- | --- | --- |
| Contact wiring, the rank-49 strict booking, its outward current −3 thirds and the two endpoint stocks | Native record of the release | [collective-wiring.json](data/collective-wiring.json) |
| Settled charges, loads and current of all 302 sphere contacts and 37 camera contacts | Native record (one archived draw per contact) | [contact-readings.json.gz](data/contact-readings.json.gz) |
| Two-single reference (upper weak, lower weak) at the two sites | Supplied preparation | [NATIVE_CHANNEL.md](../../model/candidate_laws/reciprocal_seam/openwave/row_08/NATIVE_CHANNEL.md) |
| Three balancing colour thirds outside the contact, curl-free initial field from Gauss's law | Supplied preparation | [RADIATIVE_READOUT.md](../../model/candidate_laws/reciprocal_seam/openwave/row_08/RADIATIVE_READOUT.md) |
| Incoming circulations k = −1 and +1 | Supplied preparation (controls) | [radiative-readout.json](data/radiative-readout.json) |
| Face chart (three hexagons) and field step h = 1/3 | Declared construction | [SPEC.md, electric seams](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams) |
| Seven-read far calorimeter with its six-difference decoder and 2⁻²⁴ e resolution | Commissioned apparatus | [radiative_readout.py](../../model/candidate_laws/reciprocal_seam/openwave/row_08/radiative_readout.py) |
| Material meter H = 8(n_L − n_R)² + ½(I − S) with coupling 8 | Commissioned apparatus | [NATIVE_CHANNEL.md](../../model/candidate_laws/reciprocal_seam/openwave/row_08/NATIVE_CHANNEL.md) |
| Three-station lead, shuttered surroundings, stop at 74 beat periods and one service | Commissioned apparatus | [INCOMING_COLLISION.md](../../model/candidate_laws/reciprocal_seam/openwave/row_08/INCOMING_COLLISION.md) |
| Charge calibration (0, 1, 1, 1, 0, −3, −3) thirds of e on the seven stocks | Supplied calibration of the law | [SPEC.md, electric seams](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams) |
| Strict write with terms of amplitude ±1/2 and flux shift +e or 0 | Law of the candidate | [SPEC.md, electric seams](../../model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams) |
| Balanced eight-stock guide with heralds and a seeded counter | Supplied preparation and commissioned apparatus (control experiment) | [BALANCED_COLLISION.md](../../model/candidate_laws/reciprocal_seam/openwave/row_08/BALANCED_COLLISION.md) |

The choice ledger with what fixed each piece is in [PREMISES.md](PREMISES.md).

## What the theory predicts, with file and line

- The strict write: "For an initial `(double, vacancy)`, the two weak terms give changes `+e` and `0` on the oriented
  seam with probability `1/2` each under a sharp flux reading." [SPEC.md line 31](../../model/candidate_laws/reciprocal_seam/SPEC.md#L31)
- The Gauss law of the seams: "Strict and quiet repairs, booked full exchanges and source-free face steps preserve
  $DE-\rho$." [Paper fragment, `prop:rs-gauss`, line 334](../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L334)
- The wave energy on the aperture: the effective resistance across the unit-weight contact is R = 169/204, the squared
  norm of the gradient part of the unit contact current, and the outgoing wave carries (1 − R)/2 = 35/408.
  [RADIATIVE_READOUT.md line 13](../../model/candidate_laws/reciprocal_seam/openwave/row_08/RADIATIVE_READOUT.md#L13)

## Falsifying outcomes

| Claim | Outcome that would falsify it | Representable in the domain |
| --- | --- | --- |
| Both conjugate readings clear with probability 1/2 | A restoration probability other than 1/2 on the pair arm, or a positive restoration on a single-switch arm | Yes: the receipt holds every history with its amplitude |
| The clearing branch launches a field pulse | Zero far energy on the clearing branch of the curl-free preparation, or nonzero far energy on its nonclearing branch | Yes: the seven far readings are recorded for every branch |
| One remote seam weighs the pulse | Far reconstruction differing from the complete-aperture energy, or a singular six-difference map | Yes: the receipt holds both, and the decoder exists only if the determinant is nonzero |
| The disappearing charges fix a conversion energy | Equal far energies on the clearing branch for k = −1 and +1, whose input field energies are both 77/72 | Yes. The records give 0 and 35/102 (35/408 for k = 0), so this claim is not made |
| The archived contacts show the event | A census in which no strict contact restores both relative charges | Yes: each contact has its settled charges |

## Known before the runs

All results are retrospective. The row 8 receipts, their scripts and their prose entered the repository together in
commit `a53421ee4` of 4 December 2026. The wiring, the rank-49 source, the three-face chart, the far seam, the
curl-free preparation and h = 1/3 come from the row 30 collective-response experiment, commit `ca2b0d085` of
3 December 2026. The strict write with its electric current entered the specification in commit `161baf823` of
3 December 2026. The row's criterion was public before all three. No result here is a blind prediction, and a later
run is a reproduction.
