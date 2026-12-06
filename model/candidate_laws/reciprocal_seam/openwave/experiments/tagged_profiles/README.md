# Three tests on tagged preparations

## 14 · An inner charge signal from a neutral three-tag candidate

At home 48006002, observers prepared the same neutral colour singlet previously specified for the three-tag breakup test. It contains two down-type and one up-type charge tags. Its mean on the contact meter is 93.5 exchange units, below the independently established breakup floor of 128. The eight occupied ports and their tags were fixed in that experiment. The present test measures the signed radial charge of that preparation. The receiver at 48006004 repeats it after the existing 58 full bookings, including the original final tag sorting. These are instrumented preparations on registered cells. The transfer deliberately restores the preparation at the second owner. [Original source and breakup test](../../row_13/TAGGED_COMPOSITES.md) · [Transfer and tag controls](../../row_13/TRANSFER.md)

Observers can survey port range before loading the source. A neutral upper stock travelling through vacant ports under full exchanges takes one booking per crossed seam. Its shortest arrival counts on the twelve-port cell define ranges 0, 1, 2 and 3. This is a finite routing unit. Charge readers use the outward sum on each closed cut of a balanced opening. An added face circulation cancels on every cut. The replay sums native currents across all 58 bookings and tests the resulting cuts at the receiver.

For each possible centre, the load observer sums the squared ranges of the occupied ports. The contact observer instead weights each home port by half of every touching seam's mean contact energy, including the registered gateway. Each selects a minimum before reading the charge. The load reader picks uniformly among all minimizing ports when tied. The contact reader uses the signed native swap on all 48 colour words of the source. During ordinary service every occupied port is a single and every other port a vacancy. These charges persist to the next booking by the sharp material fixed-point theorem. [Native sharp persistence](../../row_04/QUIET_SELECTOR.md)

| Centre rule | Centres at both stations | Mean charge in successive shells, in thirds of e | Signed second moment, e × booking range squared |
|---|---|---|---:|
| Load | 0 and 5, equally weighted | 1, −1, 0, 0 | −1/3 |
| Contact energy | 6 | 0, 2, −3, 1 | −1/3 |

An observer samples a nested aperture that reaches range r with probability x raised to r, for any 0 < x < 1. Equivalently, the observer continues to the next enrolled shell with that probability x at each step. The expected inner charge in thirds is 1−x on the load rule and x(1−x)(2−x) on the contact rule. Both are strictly positive **at every sensitivity in that interval**. The complementary aperture reads its negative. Both operators therefore resolve a positive inner and negative outer contribution even though they assign different readings to individual shells. [Finite sign proof](Profile.lean) · [All cuts and centre choices](result.json)

The choice between tied centres matters on individual readings. At ports 0 and 5 separately the one-gateway enclosed cut gives +2/3 and −2/3 e. Their equal frequency is part of the observer protocol. On all 28 placements of the two negative stocks among the same eight occupied ports, the load-referenced second moment is negative in 14 and positive in 14. A neutral total or that occupied shape alone cannot fix its sign. This control scrambles charge and need not preserve the original pairing. The sign is a held prediction of the previously specified preparation. Its formation from a native release with independently identified light flavours remains open.

**Local grade: Partial.** This is the charge-profile part on the tagged nuclear candidate, in surveyed port ranges. Neither a rest-energy ordering of identified neutron and proton nor a radius in femtometres follows from these readings. The physical identification and a common rest-energy standard are still needed. [Official criterion](https://github.com/openwave-labs/openwave/blob/e1b8e71aad787f7918c3dfb083d44cc372adcc97/MODELS.md#simplest-test-per-criterion)

## 16 · Weigh one contact between two independently oriented candidates

Take two independent copies of the registered charged or neutral three-tag source. Rotate each uniformly over its twelve equivalent port positions relative to the joining gateway. Use fresh copies to measure each mouth against vacancy and then against the other occupied chamber. All the other seam terms cancel in this static difference. It compares only the intercell contact at fixed preparations. The two sources have six colour sites each, with one lower weak stock on the charged copy and two on the neutral one. The colour singlet gives each of the three colour labels equal one-port weight. The probabilities of a sharp mouth reading follow without a fit.

| Mouths | Saving relative to the two separate vacancy contacts, exchange units |
|---|---:|
| Charged and charged | 815/144 |
| Charged and neutral | 931/144 |
| Neutral and neutral | 133/18 |
| Charged and neutral with all colour tags red | 943/144 |

The comparison retained all rotations, including vacant mouths. For occupancy probabilities a and b and vectors u and v of occupied label probabilities, the saving is (33ab + u·v)/2. The odd-swap readout supplies the scalar product. Twice the mixed saving minus the two like savings equals −(33(a−b)² + ‖u−v‖²)/2. On these preparations it is exactly −17/144. No pair of independent preparations of this form can make the mixed contact bind more strongly than both like contacts. Other dynamics or a joint correlated orientation are outside this bound. A deuteron still requires an identified compound, its breakup threshold on the common energy scale and an aligned quadrupole. **Open.** [Contact mixing proof](Profile.lean) · [Pair readings](result.json)

## 23 · Does one colour coupling account for three collar sizes?

The proposed singlet, fundamental and octet comparison mixed incompatible colour inventories. Three fundamental colour stocks can give a singlet, two octets and a decuplet. The centre of SU(3) acts as the cube of its fundamental phase on these stocks, so a fundamental sector is absent on that whole subspace. The revised meter reads sectors 1, 8 and 10. At quadratic Casimirs 0, 3 and 6 a common heat parameter requires (p₈/d₈)² = p₁ p₁₀/10. We tested the edge-law weight d₈ = 8 and the pooled multiplicity weight d₈ = 16. [Proposed edge-sector experiment](../../solutions/row_23.md)

At each home on the complete settled Level 2 shot zero, take its nearest 7, 12 or 19 owners by enrolled distance, with ties broken by owner ID. Count a collar only if it contains exactly three colour readings. The registered sharp-label reconstruction reproduces the archived electric shot. For each resulting sharp colour word, the symmetric and antisymmetric projectors give exact decuplet and singlet probabilities. The complement gives the two octets together. These are predictions for a collective measurement on copies of the reconstructed word. The archive supplies the shot and its electric checks, rather than sampled outcomes of that collective instrument.

| Collar size in owners | Accepted out of 320 | Singlet, octet and decuplet probabilities | Equality for either weight |
|---:|---:|---|---|
| 7 | 82 | 13/246, 67/123, 33/82 | Fails |
| 12 | 55 | 1/30, 16/33, 53/110 | Fails |
| 19 | 12 | 1/18, 1/2, 4/9 | Fails |

Four centres keep the same triple from 7 to 12 owners and three from 12 to 19. None keeps it from 7 to 19. The colour readings of the retained triples are unchanged. A calibrated comparison with a planted sector weight ratio of 1/2 gives (2/23,16/23,5/23) and exactly passes the pooled-weight equality. Different ensemble frequencies here do not identify a scale-dependent coupling. Owner count does not independently calibrate physical area. **Open.** This excludes these sharp-word ensembles as a direct heat-kernel calibration on the three stated collars. It leaves coherent or differently prepared boundary sectors open. [Exact residuals and control](result.json)

## Reproduce

The release is `20261203-electric-seams-v1`. The radius-7904 manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The complete Level 2 manifest SHA-256 is `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. The browser input file can be regenerated by replacing `--verify` below with `--player-inputs`. From the research checkout:

```sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam.openwave.experiments.tagged_profiles.check "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations" --verify
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/Profile.lean
```
