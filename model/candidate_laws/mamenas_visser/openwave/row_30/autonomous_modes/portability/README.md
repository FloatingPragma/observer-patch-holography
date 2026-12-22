# Replaying the autonomous-mode detector counts

The acquisition sampler reproduces every byte of the signed 2,456,893-byte receipt under NumPy 2.3.5 and 2.5.3, using Python 3.12.6, SciPy 1.18.1 and one BLAS thread. A fresh draw with the NumPy 2.5.3 default yields the same three conclusions. All 72 ordinary moving comparisons agree with the standing reference, 69 of 72 added physical translations are resolved, and all 18 retained moving comparisons exclude the undamped recurrence. This compatibility check uses the original settings and seeds. The simulated acquisition and the finite scope of its OW-30 conclusion are described in the [primary report](../README.md).

| Sampling path | Complete receipt SHA-256 | Smallest retained residual lower limit, simultaneous 99% |
| --- | --- | ---: |
| Acquisition arithmetic on either version, also the NumPy 2.3.5 default | `c1e54c30125af6b6b4479efc8d04855d5429a35e1fa0ee5ecc4e2afd5d79f6be` | 1.045980429603 |
| NumPy 2.5.3 default | `0dfa6cafc17c73d9b035218bc54be1e3a6e5620f87247a85effe7ef33a1430e1` | 1.045978509215 |

## Where the counts diverge

Both versions send bit-identical probability vectors into all 144 retained first-negative disposition banks. Their ordered binary SHA-256 is `a624408a31e37b86417ebeeb48c47a93dbd6e99683121d4c1ef9707ae129d23a`. Every ordinary booking sign, ordinary terminal reading, retained material prediction and separately acquired ancillary sign also agrees. The installed 2.5.3 binomial sampler changes retained draws and some subsequent controls sharing their stream. The 294 changed JSON leaves comprise 203 integers, 56 compressed arrays and 35 reported real values. Decoding both terminal signs for every first-negative address gives 75,612 changed integer counts out of 2,903,040, with a maximum absolute difference of 17,340 in one bin. Each original-start identity continues to hold. The full decoded-count digests are `bc33f4f646e8c1733d04579c9328212a04a566aefe77acbdce7f1a6499061677` for the acquisition and `abad86c07990dfdf8e75dbd962a0ca2fd01beab304a0c6a9052ecfa6f7f599b7` for the NumPy 2.5.3 default. [Read-only replay and hash ordering](replay.py)

The replay uses the registered PCG64 seed in each of the six retained readout streams. It sends the ordered multinomial conditionals and the occupied vector entries of the terminal fair split through NumPy's legacy binomial routine. A zero-probability category or zero-trial entry consumes zero draws. Long sequences of subtractions can put a final positive category slightly above the numerical remainder. The replay checks the absolute discrepancy and the remaining tail before assigning that category unit conditional probability. For example, one 20-cell bank has 267 remaining trials, last positive mass 0.0000002398289405719686 and remainder 0.0000002398289405468421. The complete regenerated receipt provides an integer-level check of this convention. [Related sampler comparison with versioned NumPy sources](../../../row_09/recoil_endpoint/portability/README.md)

## Run from the research repository root

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_30.autonomous_modes.portability.replay --check
python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_30.autonomous_modes.portability.replay --native
python -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/mamenas_visser/openwave/row_30/autonomous_modes
```

Both commands regenerate the original source and all measuring instruments. They check the 144 primary probability vectors, original-start complements at every detector and the three registered outcomes. The acquisition command also requires equality with the signed file and the digest of its complete retained count arrays. The six regressions pass on each version, including an address mutation that preserves every total while changing the count digest. The recorded files and their original manifest are read-only inputs. [Sampler regressions](test_autonomous_sampler.py) · [Signed manifest](../MANIFEST.sha256)

An additional six-dimensional reference execution on each version matched all 80,640 deposited formation records from the 20-, 80- and 320-cell boards, including both sweeps, both independent readers and every native gateway comparison checked by the source. The per-board totals were 3,840, 15,360 and 61,440 with zero mismatches. The USB archive's `density_follow_reference.json` has SHA-256 `708910b7849a5b77ccc156fb00930443ec8dd3e3bd7f4bdf934b30e314470e6b`. Given the mounted deposit, the independent check runs with `python -B -W error -m model.experiments.mamenas_visser_formation.reference "$FORMATION_ARCHIVE" --follow`. [Formation source and archive instructions](../../../../../../experiments/mamenas_visser_formation/README.md)
