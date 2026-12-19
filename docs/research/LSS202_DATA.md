# The Unison Spindle runs: how to get and check them

The runs show what named homes of the
[Unison Spindle law](../../model/candidate_laws/unison_spindle/README.md) record
on complete spheres that the law's own repair settled. Anyone can download them,
check every byte and replay what two receivers received. Unison Spindle is the
reference law of the model, and the
[Unison Loom law](../../model/candidate_laws/unison_loom/README.md) is its
control. The two laws differ only in the free turn of each home's five-level hand.
The final law, the one that unifies the theory and discharges all premises, has
not been found. The search for that law is work in progress.

- **Download by click:** the [data page](https://floatingpragma.ai/experiments/lss202-data.html#data-spindle)
  offers each law as one ZIP with its inventory and checksums.
- **In the repository:** the three files of every run lie in the law's
  [`records/`](../../model/candidate_laws/unison_spindle/records/) folder, and its
  [manifest](../../model/candidate_laws/unison_spindle/manifest.json) binds them.

## Unison Spindle · reference

| | |
| --- | --- |
| Law | [Unison Spindle](../../model/candidate_laws/unison_spindle/law.py), forward passes with the Collider sphere kernel at commit `1510d6f5` through [`repair.mjs`](../../model/candidate_laws/unison_spindle/repair.mjs); the NumPy replay gives the same bytes |
| Spheres | Levels 1 and 2, 80 and 320 homes, bookings 6090 + L + 1, 7090 + L + 1, 8090 + L + 1 and 9090 + L + 1 on Level L |
| Opening | Loads 0, 1 and 2 drawn with weights 1 : 5 : 1, a random ballot order, zero electric field and every hand on the reset ray |
| Settlement | Every run stops by the law's own repair at the first agreed load minimum, then delivers until every home has sealed |
| Receivers | Home 0 and the last home, each with its own arrival record |
| Size | 8 runs · 420 active writes · 213 strict repairs, three files per run, 6.29 MB as a ZIP |
| Manifest SHA-256 | `ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767` |
| `spindle.zip` SHA-256 | `45ce956059b0ae36c972afa524eb8c017249a8f557c40cdcd85561cce514ae87` |
| Inventory SHA-256 | `c355430a83b34deec968c21adc87babc20806a1eb0deb32ce4ff71b96f01359a` |
| Level 202 | A slice of the same law is in preparation |

| Run | Homes | Active writes | Strict repairs | Hand reads | Home 0: last receipt / seal | Last home: last receipt / seal |
| --- | ---: | ---: | ---: | ---: | --- | --- |
| L1-6092 | 80 | 25 | 9 | 276 | 36 / 37 | 36 / 37 |
| L1-7092 | 80 | 6 | 9 | 154 | 17 / 18 | 17 / 18 |
| L1-8092 | 80 | 18 | 13 | 375 | 29 / 30 | 29 / 30 |
| L1-9092 | 80 | 9 | 11 | 184 | 20 / 21 | 20 / 21 |
| L2-6093 | 320 | 165 | 46 | 2,829 | 188 / 189 | 186 / 187 |
| L2-7093 | 320 | 87 | 44 | 2,161 | 110 / 111 | 108 / 109 |
| L2-8093 | 320 | 66 | 40 | 2,323 | 89 / 90 | 87 / 88 |
| L2-9093 | 320 | 44 | 41 | 1,861 | 67 / 68 | 65 / 66 |

A run is named by its level and booking, for example `L2-6093`. In every run home
0 and the last home keep distinct arrival records and reconstruct the same active
history: the two `active_sha256` values of its receipts are equal.

A confirmation cohort of eight fresh Level 2 bookings, 106093 to 113093 in steps
of 1,000, was settled on both laws with matching transactions. Its records lie in
[`clock_replica/`](../../model/candidate_laws/unison_spindle/clock_replica/manifest.json),
manifest SHA-256 `e4b24a40652213c479a4c57fe6aeb85832f3a66bed9da608deb9effa0224681c`.

## Unison Loom · control

Loom settles the same bookings. Its `home.json` and `pass.npz` are byte for byte
those of Spindle, and only `versions.npz`, which holds the hand reads, differs.
A reading computed from loads, transactions, meter reports or journal ancestry
therefore holds on both archives. A reading of hand signs belongs to one law.

| | |
| --- | --- |
| Records | [`unison_loom/records/`](../../model/candidate_laws/unison_loom/records/) and its [manifest](../../model/candidate_laws/unison_loom/manifest.json) |
| Manifest SHA-256 | `e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902` |
| `loom.zip` SHA-256 | `45f671f45674f173cc054560a32be6a80721e8540d6d48406c480ef98f6d625c` |
| Inventory SHA-256 | `85cf4c93bb98f315767f8912f0277c38acd5234fe0d45ead877d74c3df441eb2` |
| Download | [data page](https://floatingpragma.ai/experiments/lss202-data.html#data-loom) |

## Check what you download

Save the ZIP and its inventory from the data page in one folder and compare both
digests with the table above. The inventory names the three files of each run with
their digests.

```sh
openssl dgst -sha256 inventory.json spindle.zip
```

From the repository root, with the pinned requirements installed:

```sh
python -m model                                                  # settle the eight runs again and compare
python -B -m model.candidate_laws.unison_spindle.law --regenerate # check the stored files, then settle again
python -m pytest -q model/candidate_laws/unison_spindle           # the tests of the law and its readings
```

`python -m model` settles every run from its booking by the law's own repair,
through delivery and every seal, and compares the new `home.json` byte for byte
with the stored one. Home 0 and the last home then receive the delivered packets;
their active digests must agree, and their receipts must match the manifest.
`--full` adds the confirmation cohort.

The floating-point readings depend on the linear algebra library. On macOS with
Accelerate every stored file reproduces byte for byte. On Linux with OpenBLAS
(checked on aarch64) the `home.json` of every run is the same and the two array
files differ in their last bits, so their digests differ. `python -m model --arrays`
compares the arrays as well, and `--regenerate` compares every digest; both match
on macOS with Accelerate.

## What the files hold

| File of a run | What it holds |
| --- | --- |
| `home.json` | Addresses, neighbours, ballot order, opening loads, appointments, the recorded load transactions, the stopping words and the final loads |
| `pass.npz` | The meter reports: `lo` and `hi`, two readings of one electric component per seam; `rate`, four loop channels per corner; `close`, the closing reading per seam |
| `versions.npz` | Hand reads (plus, minus or none) per write and home, active and local commitments, and the seal of every home |

The law folder's `manifest.json` holds the settlement counts, the receipts of
both receivers and the digests of the three files of every run.

## Read one run

```python
import json

manifest = json.load(open("model/candidate_laws/unison_spindle/manifest.json"))
run = manifest["L2-6093"]
home0, last = run["receipts"]
print(run["writes"], run["strict"], run["signs"])
print(home0["seal"], last["seal"], home0["active_sha256"] == last["active_sha256"])
```

It prints `165 46 2829` and `189 187 True`: 165 active writes, 46 strict repairs
and 2,829 hand reads, home 0 sealing at its version 189, home 319 at its version
187, and one active history for both.

## How to read the numbers

- A version is a count of one home's own writes. It is no duration.
- Spindle assigns no SI second and no cosmic epoch. One Planck time per active
  write is a convention of units that no Spindle file uses.
- Field readings stop at the first agreed load minimum. During delivery each hand
  turns once per write, and each home adds one private read at its seal.
- Cite a reading with the law, the run, its manifest digest and the home.

## Archive · earlier members of the Unison family

The data page keeps the runs of earlier members of the Unison family of repair
laws, each settled by its own law's repair, with every file and its checksum:
[Unison Arc](https://floatingpragma.ai/experiments/lss202-data.html#data-arc),
[Unison Weave](https://floatingpragma.ai/experiments/lss202-data.html#data-weave),
[Unison Tide](https://floatingpragma.ai/experiments/lss202-data.html#data-tide) and
[Unison Dwell](https://floatingpragma.ai/experiments/lss202-data.html#data-dwell).
The reference law of the papers is Unison Spindle, with Unison Loom as its control.
