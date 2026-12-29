# What the Level 202 detectors can identify about matter

A receiver can count a pulse, read its mark and later establish whether the arrival filled a trap. In a separately prepared flow, three successive receivers can track a shortage of one payment. The tests below ask which of these readings would distinguish an electron from other excitations with the same counts.

On the 891 release, [independently challenging both signed stations](../families/production/guide_collision/free_exit/charge/after_capture/README.md) sends work four contacts beyond the positive station and leaves both original signs in place. The positive station and control then hold equal stock and quote different next doors.

| Observer comparison | Result on the specified preparation |
|---|---|
| Reverse one paid primer, then follow the same launched unit and an independent standard. | Observer 369 reads the scientific ticket on credit 1 or 2 while the terminal book at 272 agrees byte for byte. Four additional contacts in the flight explain the difference. [Interior clock and sealed outlet](aperture_clock/README.md) |
| Two pulses enter the same vacant station. After clearance, query each of two neighboring traps. | Both traps are occupied. Equal and distinguishable source marks give the same two answers. At an initially occupied junction a fourth available unit sends a second ticket through the first door on its next visit. Local capacity and cyclic service account for the output counts. [48 trap preparations and 60 occupied-junction trials](exchange/README.md) |
| Follow one marked release around two proper rotation axes. | The source triangle receives the marker in the opposite lane after five contacts, its original lane after ten, and its original lane after six around the held edge axis. Both lifts of the corresponding edge half-turn square to the nontrivial central element. Contact parity explains the lane reading across both axes. [Measured turns and finite double-cover comparison](spin/README.md) |
| Shift one grant between two equally funded sources. Ask three receivers on each route to count before their next payments. | Comparing the two preparations gives +1 along one route and −1 along the other. A fully funded control identifies the shortage in each preparation. Tickets from both ends of the next actual transfers confirm the routes. [Moving shortage and receiver clocks](signed/motion/README.md) |
| Switch the earlier lateral payer at both forks while keeping each initial ready door fixed. | In the paired comparison the recipient of +1 changes from 1016 to 1018. The recipient of −1 remains 1224. The ordinary payer rule predicts all 36 ordered fork payouts under both receiver priorities. [Single-fork, saturated-source and paired controls](signed/field/README.md) |
| From a collected payment, identify which initial or later grant funded it. | At 2683, 820 stations through 25 contacts have identical paid words in two preparations with different uniquely determined funders. At 330, one complete history admits two assignments for the same payment. [Outlet words, assignments and first outside witnesses](lineage/README.md) |

The trap and rotation tests use prepared neighborhoods of the complete Level 202 sphere. The signed-flow and outlet experiments use the candidate’s bounded Level 202 opening with different seeds and admissions. Together they establish operational tests for transport, occupation and local response. Electron identification still requires readings that connect intrinsic spin, fermionic exchange, electric charge and rest energy to the same freely tracked excitation. Two independent experiments test where the measured energy enters the apparatus. [Chamber recoil](../energy/recoil/README.md) · [Flight into a receiving meter](../energy/flight/README.md)

## Reproduction

From this directory, run the following with Python 3.11 or later, NumPy and a C11 compiler available as `cc`. Each command compares its result with the archived readings. The commands with `--acquire` also regenerate the local books and verify their archived content. The spin checker always reruns its seven native exposures. The lineage checker reads the pinned public flight books and computes all admissible payment assignments.

```sh
python3 -I -B aperture_clock/check.py --acquire
python3 -I -B exchange/check.py --acquire
python3 -I -B exchange/saturation.py --acquire
python3 -I -B spin/check.py
python3 -I -B signed/motion/study.py --acquire
python3 -I -B signed/field/experiment.py --acquire
python3 -I -B signed/field/experiment.py --capped --acquire
python3 -I -B signed/field/paired.py --acquire
python3 -I -B lineage/check.py
```
