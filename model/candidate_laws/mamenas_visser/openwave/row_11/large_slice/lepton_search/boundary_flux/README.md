# Signed boundary flux from the X donor

On the first gateway between row 6,396,870 port 8 and row 6,396,871 port 10, a link probe reads **zero ordinary signed current** in the independently calibrated Coulomb-source unit. The same probe resolves the direction of a prepared crossing and reads the X orbital on that arrival. In an ordinary replay with a cleared receiving port, X and Y give identical shared signs and identical receiving detector records throughout 1,000 bookings. [Numerical receipt](receipt.json) · [Executable](__main__.py)

## What the observers replay

The appointment is after the initial internal sweeps of the two enrolled owners. They posted the same byte `0x03` with two negative comparison signs. The first sweep's recorded orbitals supply the initial X, orthogonal Y and clear reference preparations. In the fresh ordinary arms, replay the native eight-shot booking rule with the same independently addressed draws. A cleared port changes its sector while keeping the prepared orbital. The reversed control clears the source port and puts the original marked X orbital at the peer port. It reverses the one-mark preparation **at the gateway**. Other port loads keep their archived values.

The two-owner replay checks 180 internal booking bytes and six shared booking bytes across sweeps 1, 2 and 1,000. It checks all 240 terminal bits on sweeps 1, 2, 213, 245 and 1,000. All 279 turns from the 30 internal seams and connecting gateway preserve both sector projectors. The remaining two gateways per owner perform identity turns for every count, as verified by the archived topology enrollment. Their own comparison banks can respond without turning either participating stock. The 1,000-date records beyond the captured dates are reconstructions using the run's schedule and draws. The rebooked launches are paired interventions on that run. [Enrollment and topology check](../SHARED_SPECTATORS.md) · [Original extracted records](../shared-spectators.json)

| Paired launch comparison | Changed shared bits on last 500 dates | Changed peer terminal bits on last 500 dates |
| --- | ---: | ---: |
| Y versus X, original marked peer | 677 | 2,863 |
| Clear source versus X, original marked peer | 710 | 2,802 |
| Y versus X, both with clear peer port | 0 | 0 |
| Reverse X versus forward X with clear receiving port | 0 | 3,879 |

Both sides of a mixed comparison have orthogonal sectors, so every ordinary SWAP sign has conditional minus probability 1/2 for **every** orbital and either orientation. The controls with one gateway mark post the same 8,000 bits, including 3,981 negatives. The exact equality of the law gives the same result for any recoding of the shared bank with the same independent inputs. Reversing which prepared port holds the mark changes the receiving preparation itself. In the two forward arms with the same clear receiver, the identical banks also give identical receiving terminal bits. With the original marked peer, changing the donor alters the recounted shared signs and remote orbital readings while each owner's load remains fixed. The held dates are a late window in paired replays of one run. [Equality of decoded records](BoundaryProbe.lean)

## Independent sign and arrival readouts

The finite Coulomb clock on seam (0,1) reads one source unit on X above the clear reference. Its clock gain is 0.1815927514. Use the corresponding occupied-sector meter as the load calibration and orient positive flux toward the peer. The added link probe prepares an ancilla in equal superposition. On one arm it applies `exp(-iπQ/2)` to the peer before the booking and `exp(+iπQ/2)` afterwards. Its Y quadrature distinguishes the independently prepared reference phases for displacement −1, 0 and +1. Read both terminal loads separately and resolve the destination orbital in the transported X basis. The joint receipt includes all starts and both retained comparison signs. [Coulomb source calibration](../electron_spin_charge.md) · [Earlier destination tag calibration](../native_charge_release/README.md)

| Preparation and service | Mean signed probe reading | Probability of the same signed crossing with X at destination |
| --- | ---: | ---: |
| Original X, ordinary | 0 | 0 |
| X into cleared peer, ordinary | 0 | 0 |
| X into cleared peer, retained | +½ | ½, forward |
| Y into cleared peer, retained | +½ | 0 |
| Reversed X, retained | −½ | ½, reverse |
| Both gateway ports clear, retained | 0 | 0 |

For every ordinary count, the posted turn preserves the sector projector at each port. The link probe's two phase kicks then cancel for any incoming orbital. The executable checks all nine settings and verifies loss inside plus gain outside on the joint meter records. For the retained comparisons the independently measured loads give the charge displacement and the quadrature reads its direction. These probabilities are exact within floating-point tolerance. Retaining the comparison is an added controlled operation on re-prepared stocks. The two-point field-phase probe is also an added readout, with its sign determined by the stated phase reference. [Finite phase cancellation](BoundaryProbe.lean) · [Fixed-booking regional bound](../native_charge_release/RegionalCurrent.lean)

The finite hopping-current theorem turns a measured oriented path and charge into a local continuity equation on the committed seam complex. This replay excludes a nonzero crossing of the calibrated mark on the tested **ordinary** gateway. The positive control establishes a tagged crossing for its retained apparatus. Extending either statement to an electromagnetic current requires the corresponding field coupling, charge normalization and source map. [Finite hopping-current and sourced Gauss implications](../../../../../../../../Lean/Screen/SeamChargeContinuity.lean)

Replay from the repository root. Use `--write` to regenerate the JSON.

```sh
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lepton_search.boundary_flux
```

Verify the finite implications from the repository's Lean directory.

```sh
lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lepton_search/boundary_flux/BoundaryProbe.lean
```
