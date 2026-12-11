# What the observer's scale reads with the electric field attached

**A weak charge transfer costs 0.55127013 in the specified Level 202 device.** A simulated detector recovers 0.55099 to 0.55160 from binary returns and a bound on the other lines. This is the cost of moving one unit of charge between two contacts, with the same four occupied stocks and the same total charge. Preparing only the negative excess and measuring its supplier separately changes the result. Even after subtracting that supplier, moving its connection by one edge changes the calculated excess from 0.410742 to 0.572501.

**OW-02 and SM-e are open. HOLD for submission.** These numbers identify a charge-transfer energy on a declared apparatus. They do not identify an electron rest energy. In particular, halving the transfer reading assigns the apparatus interaction equally to both ends. The independent single-switch comparisons exclude that assignment as the work measured at either end. No laboratory mass or 511 keV conversion enters these experiments.

## Which records distinguish the possibilities?

| Comparison | Reading and scope |
|---|---|
| [Strict write and local energy](CONJUGATE.md) | Two output alternatives carry the same collar. A remote field meter distinguishes their radiation. A symmetry of the compensated three faces fails on the enlarged chart. |
| [Stationary energy and counting test](TRANSFER.md) | At half exchange gain the highest peak gives the wrong energy. A spectral bound separates the charge line. Erasing phase removes it. |
| [Separate negative and positive preparations](RESERVOIR.md) | The same weak reference admits neither defect, either one or both. The third contact records the balancing charge. |
| [Delayed charge return](ECHO.md) | Counts on the 10 to 13 contact predict two withheld sets of mode readings. The conserved field energy and the phase turn have different calibrations. |
| [Release on the whole enrolled graph](RELEASE.md) | All 76 available seats and 26 radiative modes contribute to the spectral and signed current bounds. The measured bank is a set of addresses. |
| [Two-seat clock test](DIMER.md) | Two continuous generators with identical isolated field steps predict opposite terminal charge patterns. |
| [Field memory in flight](PATH_CLOCK.md) | On a six-receiver path the third reading distinguishes a retained field from a reset after the first two readings agree. |
| [Conserved momentum](MOMENTUM.md) | Opposed impulses on the filtered line change the current distribution more than any conserved momentum can change. |
| [Equal-charge internal sign](IDENTITY.md) | A single weak lower has no second internal state of the same charge. The order test also bounds a nondegenerate dressed ground line. |
| [Moving packet](BAND.md) and [translated charge with compensators](CLOUD.md) | Two momentum calibrations have a common small-kick limit. Three finite kicks exclude an exact common mass shell in the tested bands. The translating assembly carries zero total charge. |

The journal identifies the contacts and the sharp source. A replica supplies the stocks, the additional coherent operations and the neutral exchange clock. The Collider supplies the sharp writes and free field step. The field-active Hamiltonians below are calculations with that apparatus. The ordinary repair kernel does not execute the simultaneous Hamiltonian or the coherent counters. The deposited samples test the readers. The archive has no independently acquired joint temperature, recoil or rest-phase record for these releases.

## What would identify a mass?

On the [observer record criterion](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean), an assignment must agree for every presentation with the same readings. For the two contacts all four sites remain weak singles on both arms of the phase test. Any scalar mass term on the weak doublet cancels site by site. The same cancellation holds for every gain and delay. The transfer reading is therefore insensitive to the additive single-stock energy whose value a weighing above vacancy would require. The [native offset theorem](../native_mass_identifiability/README.md) applies to the loading experiment as well.

A comparison that can supply this missing information is joint work and mechanical recoil on a freely reidentified negative excitation. On a calibrated common mass shell, nonzero kinetic gain $K$ and momentum $p$ give $E_0=((pc)^2-K^2)/(2K)$. A second momentum tests the same inferred $E_0$. The bank current fails the momentum test on this preparation. The translating four-stock test keeps its compensators. A charged lepton name also requires independent spin and family readings on the weighed excitation. [Particle identification](../../../particles/standard_model/charged_lepton_comparison/composite_doublets/README.md)

## Reproduction

Run from the OPH root with the [model dependencies](../../../../../requirements.txt) and Node 22. Set `COLLIDER` to [the Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/9d8143583b5748c2acca5dfbf967dfc91ce5c706) and `ARCHIVE` to the [electric release observations directory](../../../RUNS.md). Only the Level 1 manifest is required outside the two repositories. The replay verifies all three Collider modules, the WASM kernel and its reader.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$pkg.weigh" --archive "$ARCHIVE" --collider "$COLLIDER" --verify
python -B -W error -m "$pkg.echo" --verify
python -B -W error -m "$pkg.path_clock" --verify
python -B -W error -m "$pkg.conjugate" --verify
python -B -W error -m "$pkg.reservoir" --verify
python -B -W error -m "$pkg.identity"
python -B -W error -m "$pkg.pair"
python -B -W error -m "$pkg.counter"
python -B -W error -m "$pkg.band"
python -B -W error -m "$pkg.cloud"
python -B -m pytest -q -W error model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge
```
