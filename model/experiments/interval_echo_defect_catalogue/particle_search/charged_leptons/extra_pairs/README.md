# How many material excitations accompany the received spin?

On the eight-site contact ring, observers can receive the signed charge and a spin entangled with the source both when they count a single charge defect and when they count three or more. At wait 149, an extra hole and a doubly occupied site occur on **8.154%** of the selected arrivals. The spin-reference Bell overlaps in the two classes are **0.7274** and **0.8198**, respectively. One additional pair of ordinary site-charge defects is therefore optional for this signal. Neutral spin excitations, distributed spin and dressing by the host all fit some of these records. [Source and local spin instrument](../../../../../candidate_laws/interval_echo/openwave/electron_field/lepton_family/theorem_interfaces/interacting_chain/independent/README.md) · [Count banks and bounds](results.json)

## Count the charge defects on the same run

Keep the source at 0, the charge detector at 4 and the marked-spin receiver at 3. A site of load two carries one material unit above the uniform reference and an empty site one unit below it. If $D$ sites are double and $H$ empty, the signed source fixes $D-H=+1$ or $-1$. The extra pair count is $M=\min(D,H)$. Reading all eight occupations commutes with reading the spin on every singly occupied site and with the retained reference. On an accepted event with $M=0$ there is exactly one charge defect, at site 4. The spin is measured at the singly occupied neighbor.

| Preparation at wait 149 | Gate per original start | Any extra pair given this gate | Bell overlap with zero extra pairs | Bell overlap with extra pairs |
| --- | ---: | ---: | ---: | ---: |
| Pump and original binary energy pass | 0.099872% | 8.154% | 0.7274 | 0.8198 |
| Same pump, all energies retained | 0.843629% | 6.627% | 0.6486 | 0.6223 |
| Unpumped neutral ground, local receiver active | 0.076907% | 100% | No such arrivals | 0.2500 |

With energy selection, an extra pair and the signed spin gate occur together on 81.41–81.47 per million original starts. Before the local gate, 6.077% of energy-pass arrivals and 5.548% of unfiltered pump successes contain an extra pair. The unpumped half-filled ground gives **8.210%** pair events before the local gate. Conditioning that neutral stock on a signed defect necessarily selects a compensating opposite defect elsewhere. The neutral control uses the same initial ground herald and a live receiver, with the pump and its charged energy filter bypassed. Requiring an actual successful pump with the source off gives zero by construction.

The Bell separability threshold is $1/2$. The model enclosures for the zero-extra-pair class with energy selection lie in [0.72734, 0.72743] for either sign. Each Pauli bank contains 134,217,728 simulated starts with its own preparation, pump, filter and terminal refusals. The receipt gives the original-start frequencies and simultaneous 99% sampling intervals. The counts distinguish both classes of arrivals from a separable received spin. They measure ordinary site loads at one time and supply no count of independently bound, persistent constituents.

## Is the extra charge close to the marked arrival?

On a charged arrival with exactly one extra pair, two sites carry the source sign. Call the detected site 4 the mark and keep the location of the other like sign. A third site has the unique opposite sign. Measure its shortest distance to the mark on the eight-site ring. Since the spin port at 3 must be singly occupied, site 5 is its only possible nearest neighbor. For every arrival, the first control redistributes the opposite sign uniformly over the five remaining allowed sites. The second also preserves its distance to the other like sign, so it preserves that putative pair's size. Both controls keep the inventory, both like-sign positions and each measured reference and receiver spin agreement. [Full distance histograms and original counts](spatial.json)

| Source | Eligible arrivals per million original starts | Opposite sign adjacent to mark | Uniform placement | Placement preserving pair size |
| --- | ---: | ---: | ---: | ---: |
| Energy pass, wait 149 | 79.72 | 41.84% | 18.97% | 28.82% |
| Same pump, all energies at 149 | 550.69 | 30.84% | 18.32% | 23.78% |
| Same energy pass, parked at launch | 63.73 | 51.59% | 18.66% | 34.34% |
| Unpumped neutral ground, one pair | 736.48 | 97.08% | 16.67% | No second like sign |

The filtered source gives about 33.36 adjacent events per million starts, against 22.98 under the pair-size-preserving control. The opposite defect is spatially associated with the marked charge even after that control. The association is stronger before flight. The neutral host also favors adjacency, on a distinct two-defect inventory for which uniform placement has six available sites. A single appointment gives no trajectory or unique assignment of the two like signs to a putative composite. Run the adjacent-module target `charged_leptons.extra_pairs.spatial` in place of `charged_leptons.extra_pairs.measure` in the command below to replay this measurement.

## Two appointments for one charge pattern

At the first wait of 149, record all eight occupations and retain the cases with exactly three charge defects, the marked sign at 4, its opposite at 5, and a singly occupied spin site at 3. The record also names the other like-sign site $y$. This first read accepts **33.36 per million original starts**. It projects the charges and preserves their on-site spin spaces. Resume free evolution, then read every charge again on a fresh copy for each second appointment. A full shift through four sites requires the same signed occupation word at the far aperture, including the second like sign at $y+4$ modulo eight. Two identical charges can exchange roles between the reads. [Two-appointment counts and numerical enclosures](time_read.json)

| Free evolution after the first read | Probability of the full four-site shift per first accept | Full shifts per million original starts |
| --- | ---: | ---: |
| Parked, or hopping switched off | 0 | 0 |
| 16 time units, contact active | 0.002407% | 0.000803 |
| 16 time units, contact switched off | 0.154889% | 0.051668 |
| 149 time units, contact active | 0.494676% | 0.165015 |
| 149 time units, contact switched off | 0.019968% | 0.006661 |

For the later appointment, ask whether the third charge carries position information beyond either endpoint's spatial distribution. Select all returns with exactly one extra pair, the marked sign at 0, its opposite at 1 and a singly occupied spin site at 7. This aperture accepts **2.23635%** of the first reads with the contact active. In this same cohort the third charge matches its translated first position on **22.1198%** of returns. Pairing the two position marginals from independently admitted runs gives **18.4067%**. Keeping the terminal spin agreement class in that comparison gives **18.4378%**. The finite model bounds the first excess below by 3.6326 percentage points for addition and 3.6610 for removal.

Separate simulated banks use $2^{36}$ original starts per setting. Of the 51,304 added-charge arrivals at the far aperture, 11,294 have the full translated word. Grouping those arrivals into independent pairs gives 5,615 within-run matches and 4,660 across-run matches in 25,652 pairs. The simultaneous 99% count intervals bound the excess below by **1.69 percentage points** for addition and **1.71** for removal, including numerical uncertainty. These counts test memory within one selected aperture. The original-start column gives its much smaller absolute yield.

The complete terminal shape matches some translation of the first read on **6.45%** of first accepts at that later wait. The chosen distant spin port gives Bell overlap **0.4154**, below the entanglement witness threshold. These appointments resolve a displaced charge pattern with finite position memory. Resolving the first charge word projects the departing preparation, including its energy content. Breakup followed by re-formation between the appointments is compatible with these records. Binding and a physical electron assignment require further evidence. Use the module target `charged_leptons.extra_pairs.time_read` in the reproduction command below for this experiment.

## Two explanations that the original gate admits

On the accepted gate the charge is a fixed classical flag, while the spin follows a depolarizing channel with Bloch contraction $\eta$. A separate charge flag and spin carrier reproduce that entire accepted record by copying the measured admission probabilities, issuing the charge flag on success and sending the input spin to its neighboring receiver through that channel. All Pauli axes and original refusals agree on this apparatus. A stronger version makes the spin transfer independent of the charge at 4 whenever site 3 is singly occupied. The common bank rejects that version. On energy-pass arrivals, $\eta$ is between 0.64651 and 0.64662 with the requested charge and between 0.57283 and 0.57286 with any other charge. A correlated spin and charge source remains possible.

There is also an exact competing preparation on the ring. After flight, copy $M$ to a record and discard the record. Every original terminal measurement of site charges and Pauli spins commutes with every pair-count projector $P_m$. Hence the preparation $\sum_m P_m\rho P_m$ gives precisely the same joint probabilities, including prior flags and terminal refusals. This equivalence covers those charge-and-spin measurements at the chosen wait. A later free evolution or the separate ground-return drain has different effects.

Use an independent bank to keep the gate at 4 and 3 and probe bond 6–7. Keep just those terms of its spin-independent nearest-neighbor hop that turn two singly occupied sites into a hole and a double, and their reverses. For the resulting signed integer matrix $K$ the exact identity $K^3=4K$ gives three outcomes for $O=K/2$, namely $-1,0,+1$. Each nonzero matrix element changes $M$ by one, so $P_m O P_m=0$ for every $m$. The pair-recorded preparation predicts equal positive and negative counts even after the gate. Measuring the bond on the coherent energy-pass preparation gives a signed difference of **0.17666–0.17673 per gate**. One added-charge bank gives 58,818 positive and 34,972 negative counts. Recording and forgetting the pair number gives 46,929 and 47,172. The local charge-spin gate commutes with this disjoint bond. The pair census and bond measurement use separate banks.

The unpumped ground also gives a positive bond interference of 0.19382 per gate. This observable resolves coherence between different numbers of charge-defect pairs in the material. Assigning that coherence to an electron's internal structure would require an independently calibrated, source-dependent response that follows the carrier away from its host background.

The calculation uses the existing certified ground and low spectral windows. It bounds free evolution of both the unfiltered and selected pumps with unit-time Taylor polynomials and checks them by independent sparse propagation. The bond and its allowed pair-number changes are verified on the full integer matrices. From the research repository root, run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  .venv/bin/python -B -W error -m model.experiments.interval_echo_defect_catalogue.particle_search.charged_leptons.extra_pairs.measure
```
