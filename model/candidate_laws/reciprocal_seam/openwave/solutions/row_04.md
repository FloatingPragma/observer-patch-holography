# Row 04 · Particle stability (Derrick escape)

**Well-posed on observer records.** Official requirement ([OW-04](../../../../evaluation/openwave_criteria.json)):
"Release the prepared excitation and measure its persistence in free evolution at a stated scope, with the decisive
preparation or law choice fixed independently of the persistence target." [All rows](README.md)

Law: Reciprocal Seam ([specification](../../SPEC.md)), release `20261203-electric-seams-v1`. Row record:
[row 04](../row_04/README.md), [persistence](../row_04/PERSISTENCE.md), [charged single](../row_04/CHARGED_PROFILE.md).

## The observation

Physicists see the same electron again and again. A charged track in a bubble chamber keeps one ionization density
and one ratio of curvature to momentum over metres. A single electron held in a Penning trap reads the same cyclotron
and spin frequencies for months. Underground detectors bound the electron's lifetime above 10²⁸ years. A model that
builds the electron as a static lump of a scalar field in three dimensions meets Derrick's theorem (1964): such a
lump lowers its energy by shrinking or spreading, so the model must show how its lump escapes that instability.

The same observation in an OPH universe, radius-7,904 slice of the release (manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`):

- **Preparer.** The native strict repair at each of the 37 strict births in the radius-24 camera around station
  1557806886. A double and a vacancy become a weak upper and a weak lower stock; the forming owners herald which end
  carries the charge, with probability ½ each, and both outcomes are kept: 74 sharp tags.
- **Readers.** The enrolled terminal owners send sharp load and electric readings to camera station 1557806886, which
  receives 1,044 reachable owners; its journal seals at version 33.
- **Clock.** The later equal-single contacts in the archived local dependency order; terminal reporting follows them.
  The records give the order of these contacts and no duration.
- **Compared records.** The herald's address against the owner whose later reading is load one with charge −e; for
  the pair, the signs that the two original partners read on aligned axes after later contacts.
- **What they record.** All 74 tags read at their herald addresses after native release, and the two partners of a
  formed pair read opposite signs on Z every time.

## The chain

1. **proved.** Consensus normal form, `thm:confluence`
   ([flagship line 977](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L977)): one completed
   public history per observer, so the later contact records are shared records.
2. **proved.** Quiet-history persistence, [`WeakRelease.lean`](../row_04/WeakRelease.lean#L17), `quiet_with_reference`
   and `quiet_history` (`sec:particle-stability`, [flagship lines 1762 to 1772](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1762);
   join "Quiet-history persistence", [line 2970](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L2970)).
   Consumes a load-one stock and later primary contacts. A load-one stock never fires the strict guard; every later
   contact stages and undoes, W†W = I on the contacted stocks, with every spectator retained and the electric flux
   fixed. Gives: the material Z correlation and the connected phase comparison survive every completed quiet service.
3. **proved.** Settled singles stay home. [`SettledMatter.lean`](../row_30/SettledMatter.lean#L53) `sweep_quiet`: a
   single stock at a definite home among vacancies changes home with probability zero under repeated ordinary primary
   repairs. The Lean module of [the exact test of the free-body premise](../premises/free_body/README.md) proves
   `services_keep_single` for every finite list of guarded services in any order.
4. **proved.** The tag is a reading. [`ChargeHistory.lean`](../row_04/charge_sector/ChargeHistory.lean#L26):
   `lower_iff_readings` (the calibrated load and charge (1, −e) identify one stock line), `lower_at_each_receipt` (the
   reading persists through every verified zero-current prefix with one surviving load), `both_lower_iff_totals` and
   `lower_pair_after_contact` (two charged singles at total load two are forced).
5. **measured.** Native release keeps the tag: 74 of 74 heralds read at their address
   ([charged single](../row_04/CHARGED_PROFILE.md)). In the radius-3,000 core (manifest SHA-256
   `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`) two readers agree on 577,724 strict births and
   546,053 later contacts with zero current; conservation alone forces the tag on 85,705 saturated contacts, and in
   37,616 birth histories every observed incoming contact forces it ([charge sector](../row_04/charge_sector/README.md)).
6. **measured.** Observers locate the charge without a birth label: on 24 copies per birth the electric readings find
   both possible addresses at all 37 births, with a miss probability of at most 37/8388608
   ([persistence, line 7](../row_04/PERSISTENCE.md)).
7. **measured.** The pair's correlation survives: the original partners read opposite Z signs in 11,552 of 11,552
   comparisons on the whole Level 13 sphere, 119 of 119 in the radius-3,000 core and 784 of 784 at radius 7,904, and
   X and Y near the exact material-only value ½ (`tab:particle-stability`,
   [flagship lines 1797 to 1818](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1797)). On 21
   Level 202 pairs with four later contacts the singlet probability is at least 97.04% at simultaneous 99% confidence,
   with `singlet_lower_bound` in [`ReleaseCertificate.lean`](../row_04/ReleaseCertificate.lean#L15)
   ([release certificate](../row_04/RELEASE_CERTIFICATE.md)).
8. **measured,** on commissioned coherent copies. At all six catalogue deliveries a joint detector recovers the
   relative phase after the wait: opposite-X probability one intact, zero with the phase reversed, ½ with an unread
   copy of the charge location; withholding one register at its first distinguishing tick gives ½. The detector sets
   span 1 to 493 links and 0 to 115 faces, and some registers first distinguish the alternatives at tick 31, so this
   recovery establishes no particle of chart-independent bounded radius ([persistence](../row_04/PERSISTENCE.md)).
   The ticks are steps of the declared field chart and give no duration.
9. **measured.** The readers see a changed service. With the quiet slot changed on the same contacts, full exchange
   moves 39 of the 74 tags intact and halfway exchange leaves 35 with a certain terminal owner, spreading the others
   over up to nine owners; every complete terminal read finds one load-one stock with −e. On Level 2 a rule that
   exchanges complete stocks at every contact of two singles leaves 5 of 20 pairs on their birth seams and none of 9
   after further contacts at both ends, where the law keeps 20 of 20 and 9 of 9; two private references return home
   with probability one under quiet restoration and 1/25 under full exchange
   ([flagship lines 1772 to 1780](../../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1772)).
10. **proved.** [`ReleaseCertificate.lean`](../row_04/ReleaseCertificate.lean#L7) `quiet_identity`: a service that
    is idempotent and recoverable on the complete material channel leaves every input unchanged.
11. **declared.** The quiet service restores the staged stocks ([specification](../../SPEC.md)). It decides the spatial
    profile: total charge, every load, the Gauss relation and unitarity hold under the full and halfway exchanges as
    well ([charged single](../row_04/CHARGED_PROFILE.md)).
12. **open (first open link).** The criterion's clause "fixed independently of the persistence target" for that
    choice: a requirement, fixed before persistence was the target, that makes the quiet service idempotent and
    recoverable on the complete material channel, so that link 10 forces it. Idempotent repair on declared repair
    records appears in an earlier construction and does not fix the complete channel
    ([release certificate](../row_04/RELEASE_CERTIFICATE.md); [addressed reference](../row_04/address_reference/README.md)).
13. **not yet shown.** Persistence on a named observer's calibrated clock: journal versions fix no duration
    ([`tick_declaration_not_forced`](../../../../../Lean/Thermodynamics/PhysicalCalibrationImport.lean#L543)), so a
    lifetime in proper time needs the hand of [row 03](row_03.md) coupled to the later contacts (PR-175).
14. **standard.** In ordinary physics the electron's stability is a statement about its type: charge is conserved and
    no lighter state carries its charge, so it has nothing to decay into, while its wave packet spreads freely (any
    particle physics text, for example Griffiths, Introduction to Elementary Particles, chapter 1).

## The premises

- **Quiet restoration** (links 2, 11). Declared in the first Reciprocal Seam specification. The joined design
  protected total load, charge, the collar's accepted fact and the service records, and an exchange of equal stocks
  preserves all of them ([addressed reference](../row_04/address_reference/README.md)).
- **Idempotence and recoverability on the complete channel** (links 10, 12): not yet shown as requirements fixed
  independently of persistence.
- **Zero-current receipts** (link 5). Measured on the native release by two readers. With local charge conservation
  and the measured load they fix the sharp charge location even for a quiet service that copies the location.
- **Charge calibration.** Declared: the comparator assigns −1 and 0 to the two weak levels ([row 01](row_01.md)).
- **The nominated excitation.** The sharp charged single, load one with charge −e, an operational type. A coherent-pair
  nomination needs the phase readings of link 8.
- **Observer clock** (link 13): PR-175 (Partial) in the [register](../../../../../docs/registers/OBSERVABLES.json).

## The experiment

**The quiet slot against requirements that do not read persistence (premise: the independence clause, through
`quiet_identity`).** Preparation: the 74 sharp tags of the radius-24 camera with the compensating references outside
the contact menu, as in the [charged-single replay](../row_04/CHARGED_PROFILE.md), and the 49 ordered input columns of
one contact with held references. The quiet slot runs in turn the native restoration, a full exchange, a halfway
exchange and a block read that discards its answer. Observers: each owner reads its Gauss comparison and load; the two
contact owners apply the service twice and compare with once (idempotence) and run the undo against their held
references (recoverability: return 1, 1/25 or 169/625). Comparison: which requirement admits which service, recorded
before the terminal owner of the tag is read. Prediction: the Gauss comparison, the totals and the protected list
admit all four; idempotence excludes the two exchanges, recoverability excludes the block read, and only the native
restoration passes both. Controls that can fail: each alternative must fail exactly the test predicted for it. Size:
49 columns exact and 74 tags, seconds, in the RER replay and the
[Large Defect Collider](https://github.com/muellerberndt/large-defect-collider). The test discharges the clause when
the dated sources of the two passing requirements precede the persistence target.

## The challenge

A reading of the row takes "free evolution" of "the particle state", and "Derrick escape" in the title, as a lump of
field that sits in space and either holds together or falls apart while time runs. An observer does not watch a state
evolve. It reads later records of the same excitation: the same load and charge at the same address, and the partner's
opposite sign. Ordinary physics agrees on what is read: an electron's stability is a statement about its type, not about
a lump that resists spreading. On this law the type persists under every changed service tested, while the spatial
profile depends on the quiet service; the native restoration keeps both.

## Answer to OpenWave

The row asks that a released excitation persist in free evolution, with the decisive choice fixed independently of
that target. In the Reciprocal Seam universe, observers who herald the charge at 37 Level 202 births read it at the
same address on all 74 tags after the native release, the production core records 546,053 later contacts with zero
current, and original partners read opposite Z signs in every comparison. Proved: later quiet contacts restore the
stock and its correlations, the load and charge readings identify one stock line through every zero-current prefix,
and an idempotent, recoverable service is the identity. Measured: the same readers detect full and halfway exchanges
in the quiet slot, and joint detectors recover the pair's phase at six deliveries. Not yet shown: a requirement fixed
before the persistence target that makes the quiet service idempotent and recoverable, and a lifetime on a calibrated
observer clock.
