# Same-arrival work on the matched charged bridge

On the four seven-contact templates at level-202 archive row 4,405,301, a separately read five-level work store accounts for each resolved marked-line change in the supplied instrument. Both endpoint clock readers use the same archived ordered port pair and clipped setting. Their common gap is **0.48486145 radians per booked reference**. The archive fixes the comparisons and turns. The work store uses that gap by construction. [Archived settings](../lepton_search/candidate_bridges/bridge-confirmed-bookings.json) · [Endpoint phase read](../lepton_search/bridge-phase-read.json) · [Joined work counts](records.json)

| Compared record | Count |
| --- | ---: |
| Original prepared starts in each arm | 100,663,296 |
| Active far-end arrivals | 785,332 |
| Active arrivals with store debit | 48,553 |
| Active arrivals with store credit | 48,930 |
| Active arrivals with unchanged store | 687,849 |
| Active arrivals violating material plus store balance | 0 |
| Parked far-end arrivals with unchanged store and line | 786,881 |

Each bank prepares a source rung and store rung 2. On each negative sign the joint turn acts on a fixed total-rung block. It applies the registered rotation within that block. The five store levels accommodate the full two-rung change in either direction. We multiply the seven lifted turns and compare their complete signed branch operators with the lift of the original rotation product. A terminal rung rise then has an equal store debit on that same event, and a fall gives an equal credit. The sharp-input material-line probabilities and the original-start arrival probability of 1/128 agree with the unmetered bridge. The sharp store changes some tested coherent X/Y return probabilities by up to 3.735 percentage points conditional on arrival. The resulting comparison measures local orbital work on a supplied instrument. [Acquisition and all-start counts](bridge_work.py) · [Finite work-store method](../../../row_02/balanced_work/README.md)

## Which energy premise the bridge excludes

At a far arrival each comparison-sign word has exactly one history that moved the marked stock at all seven contacts. Applying the four tested opposite address-phase shifts at successive stops therefore multiplies that history by a common scalar of modulus one. The full sign-conditioned far-end comparison agrees with its zero-plate law, with a maximum matrix residual of $7.11\times10^{-16}$ after quotienting the global phase. This holds with and without the store. The address phase plate supplies no resolved momentum reading on this detector. [Signed operator comparison](records.json)

End clocks with identical gaps also permit energy exchange between the clock lines and internal drives. For each template, consider the distinct recorded sign words with a single negative at seam `(2, 3)` or `(2, 10)`. Their marked triplet turns have exact rotation axes with nonzero cross product, and rotation angles strictly between zero and π. If a nonscalar Hermitian endpoint dial were invariant on every accepted sign word, its simple eigenline would be shared by both rotations. A shared real line would be a shared axis. A shared complex line would determine a shared real invariant plane and its normal axis. The recorded axes exclude both cases. Thus a passive, common **single-triplet endpoint** energy dial conserved on every sign word must be scalar. A collective energy or an instrument with work supplied by other registers has different hypotheses. [Exact axis certificate](records.json) · [Related local additive obstruction](../../../row_02/released_energy_receiver/README.md#matched-clock-gaps-on-the-1000-sweep-level-202-center)

The work-store ledger accounts for precisely the observed phase-rung changes as exchange with the supplied apparatus. A physical mass requires an independently calibrated longitudinal momentum and free-material energy increment on the same carrier, with its dispersion checked on a common scale. `ChargedRecoil.mass_from_recoil` then gives $m=(p^2-\Delta E^2)/(2\Delta E)$ in units where $c=1$. A momentum-sensitive arrival instrument and a free translating band are distinct premises on this preparation. [Finite mass implication](../../../row_02/charged_recoil/ChargedRecoil.lean) · [Ranged release comparison on the separate apparatus](../../../row_02/ranged_release/README.md)

## Can a two-route arrival measure a recoil magnitude?

The mass-shell inference uses $p^2$, so a receiver that distinguishes
the magnitude of spatial phase can be tested even when opposite signs
have equal probabilities. We tested every two-route relay on the 18
matched-end seven-contact geometries with a clear alternative. Four
geometries offer an alternative at both relays, giving 22 tests. Keep
all nine positive SWAP outcomes in each prepared aperture, apply a
relative address phase $k$ at one intermediate port, and use a real
terminal reader. The two far-arrival amplitudes each have magnitude
$1/256$. Their joint arrival probability per original start is
$|1+e^{ik}|^2/65536$. At $k=0$, $\pm\pi/2$, and $\pi$ this gives
$1/16384$, $1/32768$, and zero on each relay. The original geometry
and clear ports come from the archive. The relative phase and extra
bookings are supplied to the retained experiment.
[Executable comparison](../recoil_aperture.py)

At row 1,075,825 the recorded calibrations give ordered gateway
$(10,8)$ and setting 4 at both ends, with a common marked-triplet gap
of 0.48486145 radians per booked reference. We applied the same
aperture to all three source lines and read the terminal line on the
arrival. Every accepted comparison has positive sign, so the registered
instrument averages the address amplitudes and carries the marked
orbital unchanged. Its far-end operator is
$(1+e^{ik})I_3/256$ in the common endpoint frame. **The receiver resolves
the imposed phase magnitude, and every arriving mark has its original
clock rung.** The measured orbital increment is zero. Applying
`mass_from_recoil` to this dial requires a nonzero free increment on
the same arrival and a calibration from phase to physical momentum.
The finite negative result concerns the all-positive instrument and this
endpoint energy dial. [Original endpoint bookings](../lepton_search/candidate_bridges/bridge-bookings.json)
· [Finite mass-shell implication](../../../row_02/charged_recoil/ChargedRecoil.lean)

## Replay

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.mass_calibration_leptons.bridge_work
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.recoil_aperture "$sector_words"
```
