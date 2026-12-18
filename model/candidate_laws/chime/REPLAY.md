# Records and independent replay

The receipt set is under [records](records/). All spheres are fresh simulations in this package. The seeds are chosen for reproducibility. No external array, v5 archive, fitted de Sitter metric, reference universe or trained model is loaded.

## Reading the evidence

* Each numbered folder holds one sphere. [home.json](records/1/home.json) has the oriented local incidences, initial preparation, ballots, presence flags, signed comparison codes, complete final loads, normal-form check, flood arrivals and control. Use [sphere.events](sphere.py) to decode both owners and both local counts.
* [monitor.npz](records/1/monitor.npz) holds all homodyne reports of that primary run. The edge array indexes round, half and lexicographic corner pair. The rate array indexes round and corner. The early and late position answers and the signed kicks are per corner. The lag counts the completed unobserved phase comparisons. [ticks.npz](records/1/ticks.npz) is the matching write-count replay of those same data. It records the local completion numbers of the supplied comparator cycle. It does not time an independent clock. The monitored registers are independent of the receipt counters. [muted.npy](records/1/muted.npy) holds the terminal reading when the release compares with zero phase and the same early reports, signs and waiting counts.
* [delivery.py](delivery.py) constructs per-home packets, propagates immutable references, checks opposite signs, then reassembles the observations from what each designated receiver heard. The same edge pointer is shared by both homes. The check tests communication, not two independent detectors. Every corner pointer has an identified custodian. Reading all origins assumes sufficient time, transmission and retention. [conditioning.py](conditioning.py) uses these messages to centre later readings. The predictions require the circuit calibration. There is no access to the simulator's private integration variables.
* [receiver.npz](records/1/receiver.npz) stores three reports per positive mode per fresh trial. They are the early residual, the measured impulse and the late residual. All trials simulate the local preparation. The repeat study retains the receiver's linear summaries and the seed of the first circuit. It does not retain every trial's raw pointer arrays. Trial i uses the first seed plus i. The independent units are fresh meter circuits at a fixed load history. An eigensolver can choose different axes in a degenerate multiplet. Compare complete multiplet statistics. The first archive includes the first three chosen axes.
* [confirmation.npz](records/1/confirmation.npz) on levels 1 and 2 records the new trials after the initial low-mode discrepancy. [sharp.npz](records/1/sharp.npz) is the separate terminal read on level 1. It stores the two spatial averages of the measured positions and their predictions from the preparation messages. The first half supplies the calibration and the second supplies the test.
* [ports.json](records/1/ports.json) gives the local five-mode service calibration. Each level uses identical tomography counts, so count this evidence once. [clock.json](records/1/clock.json) contains spin tomography, held likelihood counts and packed paired-clock answers. [sky.json](records/1/sky.json) contains the centre's tag times. [tags.json](records/1/tags.json) gives native round trips between the spin pairs in both directions. These are simulated continuations and apparatus trials on the recorded preparation. No copy is claimed to be another reading of the same destroyed quantum register.
* [finite.json](records/finite.json) and [reset.json](records/reset.json) are separate one- and two-oscillator diagnostics. Both use bounded meters and pointer alphabets. No full sphere in the primary study used those truncated meters.

The response ratio in [observations.py](observations.py) projects kick and terminal outcome against the predicted retarded response, normalized by its squared norm. The symmetrized ratio projects their early-late cross moment against the vacuum prediction after subtracting the known forced response. The independent lowest-band estimate uses the direct early-late product without that subtraction. In the repeated series the frozen-residual score holds the centred fluctuations fixed. The matched physical control on the primary uses the muted release and its own propagated mean. The likelihoods omit the common Gaussian normalization constant.

## Running the code

Run from the repository root. NumPy and SciPy are required. Use the existing environment. No installation, network, GPU or large sphere is needed.

```sh
python -m model.candidate_laws.chime.replay
python -m pytest -q model/candidate_laws/chime
```

To regenerate the evidence, run the following **in a separate working copy** if the original bytes must be preserved. These commands replace the corresponding files. Numerical eigensolver conventions, archive metadata and package versions can change checksums.

```sh
python -m model.candidate_laws.chime.acquire
python -m model.candidate_laws.chime.confirm
python -m model.candidate_laws.chime.sharp
python -m model.candidate_laws.chime.finite > model/candidate_laws/chime/records/finite.json
python -m model.candidate_laws.chime.reset > model/candidate_laws/chime/records/reset.json
python -m model.candidate_laws.chime.replay --write
```

The default replay checks file hashes before evaluating the saved records. The finite diagnostics have their own computations. Each numbered folder is one seeded load history, with meter seed 200 plus the level and separate seeds for repetitions.
