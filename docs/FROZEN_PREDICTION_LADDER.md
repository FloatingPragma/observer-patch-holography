# Predictions frozen on the Bitcoin blockchain

A prediction counts when it is fixed before the data that decide it. Each target here was written down
with its numbers, the data that will decide it and the rule for calling it a hit or a miss. The files
were then stamped: their fingerprint went into a Bitcoin block, so anybody can check that not one
character has changed since that block was mined.

A miss is published as prominently as a hit. No target has been scored yet.

## The targets

| Target | What it says | Stamped in Bitcoin block |
| --- | --- | --- |
| [FZ-01 Four cosmology targets](#fz-01) | Dark energy, the tilt of the early spectrum, and the acceleration scale of galaxies | [958383](https://blockstream.info/block-height/958383), 17 July 2026 |
| [FZ-02 Patterns with the symmetry of a cell](#fz-02) | A sky pattern inherited from a cell shows no direction below angular rank six | [959672](https://blockstream.info/block/0000000000000000000163333e0bda1c0fe7975845603498b757b4b65d1c88f1), 26 July 2026 |
| [FZ-10 A window for the tau mass](#fz-10) | The electron and the muon fix the tau, if one relation is exact | [959955](https://blockstream.info/block/00000000000000000001f6eca17b4ccd76731d6db542581ef38235ca82920290), 28 July 2026 |
| [FZ-11 Speed of signals, port pattern](#fz-11) | The speed of a signal depends on its energy in a fixed pattern: ports | [960448](https://blockstream.info/block/0000000000000000000089044778ac4faa5206eac82d5f2efce5e94fa92113fa), 31 July 2026 |
| [FZ-12 Speed of signals, seam pattern](#fz-12) | The same, with the pattern of the seams | [960730](https://blockstream.info/block/000000000000000000007c9a18775e5aed936c9f42fc16a97c25c96f0639cd27), 2 August 2026 |
| [FZ-13 Constant dark energy in DESI DR3](#fz-13) | Dark energy is constant in the first DESI DR3 release | [969821](https://blockstream.info/block/00000000000000000001214d0fc3570e17898318b8a03f2e74fa05ccdaf5145c), 4 October 2026 |
| [FZ-15 Tilt of the primordial spectrum](#fz-15) | The tilt is 0.966021 in the first Simons Observatory release | [969821](https://blockstream.info/block/00000000000000000001214d0fc3570e17898318b8a03f2e74fa05ccdaf5145c), 4 October 2026 |

FZ-11 and FZ-12 differ from relativity. The other rows fix a number that standard physics fits, or
agree with it. A row that starts with "if" tests that condition together with the number.

## Check a stamp yourself

```sh
python3 tools/check_custody.py            # every file keeps its bytes, every proof leads to its block
ots verify -f <stamped file> <proof>.ots  # the same against your own Bitcoin node
```

The files are in [`evidence/custody/`](../evidence/custody/README.md). The block headers were read
from two public explorers that agree on the chain.

## The frozen records

The text under "Frozen text" is the registered wording. It never changes, so it keeps the terms and
issue numbers of its day.

### FZ-01

**Four cosmology targets.** Frozen 2026-07-17T07:18:00Z. [Files](../evidence/custody/falsification/frozen_targets/fz01_2026-07-17/)

Four numbers, each with its own rule.

| Target | Value | Decided by |
| --- | --- | --- |
| Cosmological constant in Planck units, Λ ℓ_P² | Between 2.84618 and 2.84878 × 10⁻¹²² | Planck 2018 and later data, once the precision reaches one percent in the capacity |
| Tilt of the primordial spectrum | 0.96602, with 0.96484 as a second candidate | ACT with Planck, SPT with Planck, CMB-S4 |
| Acceleration scale of galaxies | 1.1847 or 1.1790 × 10⁻¹⁰ m/s² | A determination better than one percent that does not use the SPARC galaxies |
| Dark energy | Constant: (w₀, w_a) = (−1, 0) | DESI DR3 with the microwave sky and supernovae |

The size of 202 splits gives Λ ℓ_P² = 2.797 × 10⁻¹²², which lies outside the band of the first
target. The two are separate statements, and each is scored on its own. Support for CMB-S4 ended in
July 2025, so the last pass of the tilt rule waits for a data product that may never come.

**Standard physics.** The cosmological constant, the tilt and the acceleration scale are numbers that standard physics fits. Constant dark energy is also the standard assumption.

<details>
<summary>Frozen text</summary>

**Content.** Anchored historical twenty-row registry with four retained frozen targets (capacity band, scalar tilt n_s = 1 - P/48, acceleration scale, and dark-energy w-law on (-1, 0)); the alpha = 4 ringdown row is scientifically superseded and void

**Rule.** per-target decision policies for the four retained targets, with explicit no-verdict clauses at insufficient precision; no ringdown verdict is registered

**Comparison.** per-target reference observables and z/sigma thresholds frozen before comparison for the four retained targets; the ringdown row is excluded from scoring

**Content hash.** `manifest-bound: registration_manifest_2026-07-17.json maps each artifact to its sha256`

</details>

### FZ-02

**Patterns with the symmetry of a cell.** Frozen 2026-07-26T06:41:53Z. [Files](../evidence/custody/falsification/frozen_targets/fz02_2026-07-26/)

A static pattern on the sky that inherits the symmetry of an icosahedron has no preferred direction
below angular rank six, and its first uneven part at rank six has one fixed shape. One clause, about
the alignment of two such patterns, lacks a derivation and is withdrawn from scoring. How a pattern on
the screen reaches the sky is open.

**Standard physics.** Standard physics predicts no such pattern.

<details>
<summary>Frozen text</summary>

**Content.** Angular multiplet packet: exact A5 branching of rotation levels l = 0..6, scalar invariant covariance at l = 2, the first nonconstant invariant at l = 6, and the face-phase multiplicity vector (0, 1, 1, 1, 2). The registered level-six/level-three frame-lock clause is not established by the pinned theorem or receipt and is ineligible pending issue #643. Status correction 2026-07-30 (append-only): the frame-lock clause is retired from the scientific target; issue #643 closed NOT_EVALUABLE_NO_SCREEN_TO_SKY_MAP with the registered angular candidates as the retained source template, and the clause reopens only with a source-derived screen-to-sky template map. Supersession note 2026-07-31 (append-only): the operative issue-643 record is the angular-sprint template receipt at code/angular_sprint/runtime/angular_template_receipt.json, typed EXACT_SOURCE_TEMPLATE__TRANSFER_NONIDENTIFIABLE; the frame-lock retirement and the reopen condition are unchanged. Narrowing note 2026-07-31 (append-only): the transfer decision is narrowed to EXACT_SOURCE_TEMPLATE__STATIC_BASE_PORT_TRANSFER_NONIDENTIFIABLE__REFINEMENT_REPAIR_SKY_TRANSFER_OPEN: the level-6 disagreement certifies static base-port underdetermination between two distinct source objects, not full-source nonidentifiability; the refinement-transfer receipt at code/angular_sprint/runtime/refinement_transfer_receipt.json records a zero level-one evaluation kernel for the canonical degree-three band, so the refinement/repair sky transfer is typed open; the frame-lock retirement and the reopen condition are unchanged.

**Rule.** FZ02-R01: resolved l = 2 quintet splitting under A5-preserving conditions fails; FZ02-R02: nonscalar invariant l = 2 covariance at three or more registered sigma fails; FZ02-R03a: a nonconstant invariant below l = 6 at three or more registered sigma fails; FZ02-R03b (INELIGIBLE; #643): no frame-misalignment verdict is permitted unless issue #643 supplies a target-clean derivation; FZ02-R04 (THEOREM-TARGET): a quotient-visible family fiber that is not the minimal three-dimensional extension kills the face-phase N_g = 3 route; FZ02-R03b correction 2026-07-30 (append-only): the frame-misalignment clause is retired from the scientific target by the issue-643 typed exit and reopens only with a source-derived screen-to-sky template map

**Comparison.** Dataset declaration, estimator, and tolerance registered before data examination; verdicts COMPATIBLE, FAIL, INCONCLUSIVE; no verdict at insufficient resolution. The level-six/level-three frame-lock clause is ineligible for comparison pending issue #643, and no frame-lock verdict may be issued from the attested packet.

**Content hash.** `d95afcdef548e51f18825053ea74bc23d124672481194cff7282aee91b306b82`

</details>

### FZ-10

**A window for the tau mass.** Frozen 2026-07-28T08:58:33Z. [Files](../evidence/custody/falsification/frozen_targets/fz10_2026-07-28/)

If one exact relation between the masses of the electron, the muon and the tau holds, the first two
fix the third to between 1776.968991 and 1776.969063 MeV. The relation was first noticed in the
measured masses, so agreement says little and a miss says a lot.

**Standard physics.** The Standard Model does not relate the three masses.

<details>
<summary>Frozen text</summary>

**Content.** Koide conditional tau window: under the balanced positive-chamber circulant and mass-ordering premises the measured electron and muon masses fix the tau mass inside [1776.968991, 1776.969063] MeV (central 1776.969027), a window three orders of magnitude narrower than the 2026 world-average uncertainty; premise ancestry declared (the balance was first abstracted from the measured triple), so the kill direction carries the full weight

**Rule.** FZ10-R01: a charged-tau world average or dedicated measurement whose central value differs from 1776.969027 MeV by more than three standard uncertainties kills the balanced-circulant premise; COMPATIBLE requires agreement within two standard uncertainties at sigma <= 0.045 MeV; every other outcome is INCONCLUSIVE with no verdict at insufficient precision

**Comparison.** reference observable, verdict thresholds, and precision floor frozen in the custody target statement before examination of any post-registration measurement

**Content hash.** `09efbad8de813790d10671b425daef69429831c58daa212f4be131c61f653898`

</details>

### FZ-11

**Speed of signals, port pattern.** Frozen 2026-07-31T18:13:34Z. [Files](../evidence/custody/falsification/frozen_targets/fz11_2026-07-31/)

If a signal hops between the twelve ports of a cell, its speed depends very slightly on its energy and
on its direction. The twelve ports fix the ratios of all the corrections through sixth order. One
length is free. The comparison opens when the records of the law supply the link from hops between
ports to light in a laboratory.

**Standard physics.** Relativity gives light one speed at every energy.

<details>
<summary>Frozen text</summary>

**Content.** Primitive twelve-port propagation prediction: under the named real, reciprocal, finite-range cosine kinetic branch, the complete primitive port orbit is the sole hop support and no independent isotropic k^4 or k^6 term is present through the displayed order. Proper-carrier covariance forces equal weights and continuum normalization gives omega^2=(1/(2a^2)) sum_i[1-cos(a k u_i.n)]. Writing its expansion as k^2+C4 k^4+B0 k^6+B6 k^6 I6+O(k^8), the branch predicts C4=-a^2/20, B0=a^4/840, B6=2a^4/7875 and therefore B6/C4^2=32/315, B0/C4^2=10/21 and B6/B0=16/75. Intrinsic anisotropic ranks j=1 through 5 vanish, while j=6 has the unique rotated I6 shape. After C4 fixes the scale, the only angular nuisance is one shared global orientation class valued in the three-dimensional quotient SO(3)/A5. It is not one scalar parameter and does not permit a deformation of I6. Spin six denotes angular rank, not particle spin. The scalar or polarization-independent sector bridge, coherent frame transport and exclusivity are declared physical premises; issue #655 owns their derivation or rejection.

**Rule.** Scope premise: the real, reciprocal, finite-range cosine kinetic branch uses the complete primitive port orbit as its sole hop support and has no independent isotropic k^4 or k^6 term through the displayed order. FZ11-R01 (FAIL): an isolated intrinsic C4 is positive at five or more standard deviations. FZ11-R02 (FAIL): an isolated intrinsic anisotropic coefficient at angular rank one through five is nonzero at five or more standard deviations. FZ11-R03 (FAIL): for resolved negative C4 with adequate sixth-order sensitivity, the linked B0, B6, or rigid rotated I6 vector is excluded after fitting one shared global orientation class in the three-dimensional quotient SO(3)/A5 at five or more standard deviations. FZ11-R04 (FAIL): the calibrated joint likelihood excludes the complete C4<0, B0/C4^2=10/21, B6/C4^2=32/315, rotated-I6 branch manifold at five or more standard deviations. FZ11-R05 (SUPPORT): the zero-coefficient minimal locally Lorentz-invariant Standard Model plus General Relativity baseline is excluded at five or more standard deviations, the complete linked branch manifold agrees within two standard deviations, named systematic alternatives are rejected, and an independent eligible release replicates it. Every null, underpowered, incomplete-covariance, unresolved-frame, polarization-split, or non-isolated outcome is INCONCLUSIVE. FAIL rejects the primitive twelve-port physical propagation branch; it is OPH-wide only if issue #655 proves that branch forced and exclusive.

**Comparison.** The prospective primitive-port coefficient manifold and append-only corrected decision rule are frozen. Physical comparison is unarmed. An eligible comparison must test the full real, reciprocal, finite-range cosine branch with the complete primitive port orbit as sole hop support and no independent isotropic k^4 or k^6 term through the displayed order. Its dataset-specific contract must fix one post-freeze data release, the joint likelihood or full covariance, physical sector and carrier frame, one shared orientation class in the three-dimensional quotient SO(3)/A5, the boost law, source, medium, gravitational and instrumental nuisance models, trials accounting, sensitivity floor, calibrated joint coverage, and isolation of the carrier contribution before exposure. A photon test also requires equal action on both transverse polarizations. The 2026-07-17 WMAP/CMB template campaign and every data product it inspected are explicitly excluded.

**Content hash.** `8ac97d7c46199717ed031610efdda65c40f6a251e78715d6bc05888d598e66d8`

</details>

### FZ-12

**Speed of signals, seam pattern.** Frozen 2026-08-02T11:52:27Z. [Files](../evidence/custody/falsification/frozen_targets/fz12_2026-08-02/)

The same for a signal that hops along the thirty seams of a cell. The direction pattern has the
opposite sign, so the data can tell the two apart. The comparison opens on the same condition.

**Public data before the freeze.** With the size of a cell as the length, both patterns shift the
highest-energy photons 5.5 times more than a 2022 analysis of the Pierre Auger Observatory allows in a
source scenario with protons. Without protons in the source there is no limit. The analysis was public
before the registration, so it decides nothing under the frozen rule.

**Standard physics.** Relativity gives light one speed at every energy.

<details>
<summary>Frozen text</summary>

**Content.** Source-seam edge propagation prediction: the canonical thirty-seam incidence current has exact D6 image and its complete carrier-difference multiset is the edge orbit. The source moments are M2=10r^2, M4=6r^4, and M6=(30/7)r^6-(2/7)I6. Under the named homogeneous, direct-only, equal-weight scalar position-action premises, continuum normalization gives Lambda_a=(1/(5a^2)) sum_j[1-cos(a k w_j.n)]. The branch predicts C4=-a^2/20, B0=a^4/840, B6=-a^4/12600 and therefore B0/C4^2=10/21, B6/C4^2=-2/63 and B6/B0=-1/15. Intrinsic anisotropic ranks one through five vanish and rank six has one rotated I6 shape. The source theorem fixes the finite ray without proving the physical field action, sector, scale, frame, or readout. FZ-11 remains the distinct immutable vertex branch with the opposite rank-six sign.

**Rule.** Scope premise: the source-seam edge branch supplies the homogeneous physical position action, complete direct-only equal-weight edge support, continuous same-operator field sector, cofinal gluing, finite scale, frame and boost transport, nuisance isolation, and exclusivity named in the custody target. FZ12-R01 (FAIL): isolated intrinsic C4 is positive at five or more standard deviations. FZ12-R02 (FAIL): an isolated intrinsic anisotropic coefficient at angular rank one through five is nonzero at five or more standard deviations. FZ12-R03 (FAIL): for resolved negative C4 with adequate sixth-order sensitivity, the linked B0, negative B6, or rotated I6 vector is excluded at five or more standard deviations with calibrated joint coverage. FZ12-R04 (FAIL): the calibrated joint likelihood excludes the complete linked branch manifold at five or more standard deviations. FZ12-R05 (SUPPORT): the zero-coefficient minimal locally Lorentz-invariant Standard Model plus General Relativity baseline is excluded at five or more standard deviations, the linked branch agrees within two, named systematic alternatives are rejected, and an independent eligible release replicates it. The append-only clarification states that a null or non-detection is INCONCLUSIVE unless a pre-exposure same-action, same-sector source theorem fixes a_min > 0 in the comparison units and the preregistered sensitivity and remainder contract lets FZ12-R04 exclude the entire admissible linked manifold, including every a >= a_min in the declared validity domain, at five or more standard deviations. Without that lower bound and power calculation, a null has no verdict. Underpowered, incomplete-covariance, unresolved-frame, polarization-split, or non-isolated outcomes are INCONCLUSIVE. FAIL rejects the edge physical branch and is OPH-wide only after a forced and exclusive physical bridge theorem.

**Comparison.** The prospective source-seam edge coefficient manifold and full decision rule are frozen. Physical comparison is ineligible and unarmed. An eligible comparison requires a source-derived homogeneous position action with the complete edge orbit as its sole direct support, equal source weights, continuous field and same-operator sector attachment, cofinal gluing, finite scale, coherent frame and boost transport, frozen nuisance and coverage rules, and a post-custody dataset-specific contract. A null verdict additionally requires the source-derived positive lower bound owned by issue #664. The 2026-07-17 WMAP campaign, its CMB likelihood class, every FZ-11 comparison input, and all comparison data seen before this freeze are excluded.

**Content hash.** `0b8f0f7573f556ef0f47158fe07eca002c5b35790231d1ef2b75518057d12915`

</details>

### FZ-13

**Constant dark energy in DESI DR3.** Frozen 2026-10-04T08:23:35Z. [Files](../evidence/custody/falsification/frozen_targets/fz13_2026-10-04/)

If the size of the screen is fixed and the standard expansion law holds, dark energy is constant, with
(w₀, w_a) = (−1, 0). The first DESI DR3 release with Pantheon+ supernovae decides.

**Public data before the freeze.** DESI DR2 with three supernova samples puts this point 2.60, 3.38
and 3.93 standard units away.

**Standard physics.** None: this is also the standard model of cosmology. A miss would count against OPH, and a hit is no support for it.

<details>
<summary>Frozen text</summary>

**Content.** Conditional fixed-global-capacity OPH branch: with N(a)>0 constant for all a>0, rho_DE=kappa/N with constant positive kappa, fixed physical constants and a separately conserved dark sector obeying the standard FRW continuity equation, w(a)=-1 and (w0,wa)=(-1,0) exactly in CPL. Global fixed capacity and the physical density/continuity interpretation are declared hypotheses, not consequences of finite local screens. This registration scores only the fixed branch; monotone capacity is not an alternative that may rescue it. The prediction coincides with LambdaCDM and survival earns no distinctive OPH support.

**Rule.** FZ13-R01 FAIL when (-1,0) lies outside the empirical covariance-centered 0.9973002039367398 posterior credible ellipsoid; COMPATIBLE inside its 0.9544997361036416 ellipsoid; otherwise INCONCLUSIVE. Full covariance and empirical radial quantiles are required, not a Gaussian sigma conversion. At least four ordered chains, official convergence, rank/folded split Rhat<=1.01, actual-threshold quantile ESS>=20000 and identical pooled/per-chain/leave-one-out verdicts are required. Missing specified product is UNAVAILABLE; failed numerical gates are INCONCLUSIVE. Direction-neutral; no OPH-wide or distinctive confirmation claim.

**Comparison.** First eligible official DESI DR3 BAO cosmology release: flat w0waCDM, all DR3 BAO tracers, the uniquely designated collaboration baseline CMB likelihood combination and Pantheon+ supernovae. Use the first complete official ordered posterior chains and the anchored protocol in evidence/custody/falsification/frozen_targets/fz13_2026-10-04/frozen_prediction.json. No alternate SNe compilation, external dataset, independent OPH refit or later-release fallback. Eligibility starts after publication and verified Bitcoin anchoring; old DESI/CMB/SNe data remain exposed and their reuse is disclosed.

**Content hash.** `9eb9f4210b4a269672c3b80b1b7db4a9eb183a48d6595bf352a64cfc2b54b095`

</details>

### FZ-15

**Tilt of the primordial spectrum.** Frozen 2026-10-04T08:23:35Z. [Files](../evidence/custody/falsification/frozen_targets/fz15_2026-10-04/)

If each step of scale loses the supplied fraction of correlation, the tilt is n_s = 1 − P/48 = 0.966021,
with P the area of a cell. The first parameter release of the Simons Observatory decides.

**Public data before the freeze.** [Planck, ACT and SPT](EMPIRICAL_STATUS.md#the-early-sky) had
measured the tilt.

**Standard physics.** Standard cosmology fits the tilt.

<details>
<summary>Frozen text</summary>

**Content.** Conditional edge-center OPH primordial branch: the declared full-collar density P/24, orientation-half identity, reserve-generator/dilation law, scale-natural embedding into physical primordial-curvature modes, and standard CMB transfer give n_s=1-P/48. Fix the inherited CODATA-calibrated coordinate P=16309682094039593/10000000000000000 exactly, hence n_s=463690317905960407/480000000000000000 = 0.96602149563741751458... at k*=0.05 Mpc^-1. This is an exposed, calibration-conditional branch commitment, not a source-complete prediction. Its physical generator/embedding remains a hypothesis. The FZ-01 two-candidate menu remains intact; no substitution of its clock alternative or of P_fwd is allowed.

**Rule.** FZ15-R01 FAIL when the fixed n_s lies outside the weighted equal-tail 0.9973002039367398 posterior credible interval; COMPATIBLE inside the 0.9544997361036416 interval; otherwise INCONCLUSIVE. At least four ordered chains, official convergence, rank/folded split Rhat<=1.01, ESS>=20000 at the actual relevant tail probabilities and identical pooled/per-chain/leave-one-out verdicts are required. Missing specified product is UNAVAILABLE. These are posterior compatibility rules, not frequentist sigma claims; failure rejects the named branch and survival does not validate the missing source derivation.

**Comparison.** First eligible official Simons Observatory LAT primary-CMB parameter release: the uniquely designated baseline SO LAT plus Planck primary TT/TE/EE flat six-parameter power-law LambdaCDM posterior at k*=0.05 Mpc^-1. Use the first complete official ordered chains and the anchored protocol in evidence/custody/falsification/frozen_targets/fz15_2026-10-04/frozen_prediction.json. No BAO, SNe, reconstructed-lensing likelihood, alternate experiment or later-release fallback. Eligibility starts after publication and verified Bitcoin anchoring; Planck reuse and all existing ACT/SPT/Planck exposure remain disclosed.

**Content hash.** `733fa7168c476ad3e921d7b44832c76930a4222098afc43596dd8034f717a3e8`

</details>

## What is not a frozen prediction

- Values computed after their data were public are comparisons. They are in
  [Empirical status](EMPIRICAL_STATUS.md).
- FZ-06, a pattern in the ringing of merged black holes, is void: its source was attributed wrongly. Its
  files stay in custody.
- FZ-04 was a reserved name for a check of the electromagnetic coupling that used known data. It is a
  comparison.

The [register](../claims/frozen_prediction_register.json) holds the same records for programs, with rows that
wait for a frozen number.
