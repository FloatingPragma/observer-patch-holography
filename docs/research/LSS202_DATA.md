# The level 202 records: how to get and check them

The records show what observers of the
[reciprocal seam law](../../model/candidate_laws/reciprocal_seam_v5/README.md)
wrote down in one primary pass. Anyone can download them, check every byte and
read a single observer.

- **Look first:** the [Collider](https://ldc.floatingpragma.ai/v5/?mode=world)
  replays the records in the browser.
- **Download by click:** the [data page](https://floatingpragma.ai/experiments/lss202-data.html?law=v5)
  lists every file.
- **Counts and results:** the [run report](../../model/candidate_laws/reciprocal_seam_v5/cloud/RESULTS.md).

## What was run

| | |
| --- | --- |
| Release | `20261216-recorded-seam-v5` |
| Campaign | `20261216-v5-r13952-02` |
| Whole spheres | Levels 1, 2, 3, 4, 8 and 10, seed 2026120113 |
| Level 202 | Everything within 13,952 contacts of observer 0, with 96 extra rings; seed 2026120202; 292,008,385 reporting observers |
| Journals | Seven named receivers, 1,594,628,602 entries, 152,773,440 origins shared by all seven |
| Size | 164 measurement files, 43,404,634,353 bytes, and one manifest per run |

Observer 0 is the receiver with key 1597151118. Its first record is time zero for
observer 0 and for no other observer. Its journal is exact up to version 13,952,
before anything from beyond the cut can reach it.

## Check what you download

Three levels of SHA-256 digests bind the records. The campaign file names every
manifest, and each manifest names every file of its run. The campaign digest is
fixed here and in the [committed receipt](../../model/candidate_laws/reciprocal_seam_v5/cloud/receipts/campaign.json):

`444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b`

| Run | Files | Bytes | Manifest SHA-256 |
| --- | ---: | ---: | --- |
| `level1` | 20 | 26,528 | `464bb991a20658c92f919cbe7994b8a3a74c897bb52b8b8f4645b283bd26accc` |
| `level2` | 21 | 147,681 | `99e86256181f142248650516a51807caf5f6bbc4341a97c15328f0b4a718d807` |
| `level3` | 21 | 1,591,228 | `27d2885e379fd3a3a09e00d6f90ce41de0528bd15fa675a27fdffa66bdc31c4e` |
| `level4` | 21 | 25,112,156 | `74d873e58f2edb1e7c263de43d7ddc32ce76d0c77cc1700c37ca51548cc8cacf` |
| `level8` | 20 | 164,381,493 | `0efad870003bf1f8ebaf2529adb8f1586a8a48688b923d940d2b25bb25a82eb7` |
| `level10` | 20 | 2,629,732,225 | `f08c68dc0f6df2f934486bf2461edbc318283a85d58f12522b5bc876b05e7667` |
| `level202-r13952` | 41 | 40,583,643,042 | `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a` |

Save this script as `fetch.py`. It needs Python 3.11 and nothing else, and it stops
at the first digest that differs.

```python
import hashlib, json, pathlib, sys, urllib.request

BASE = ("https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/"
        "20261216-v5-r13952-02/observations/")
CAMPAIGN = "444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b"
run, parts = sys.argv[1], sys.argv[2:]          # a run, then parts of file names


def fetch(name, sha256):
    target = pathlib.Path("oph-records", name)
    target.parent.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256()
    with urllib.request.urlopen(BASE + name) as source, target.open("wb") as out:
        while block := source.read(1 << 20):
            digest.update(block)
            out.write(block)
    if digest.hexdigest() != sha256:
        sys.exit(f"{name}: digest differs")
    return target


campaign = json.loads(fetch("campaign.json", CAMPAIGN).read_text())
entry = campaign["runs"][run]
manifest = json.loads(fetch(entry["manifest"], entry["sha256"]).read_text())
for name, facts in manifest["files"].items():
    if not parts or any(part in name for part in parts):
        print(fetch(name, facts["sha256"]), facts["bytes"])
```

```sh
python3 fetch.py level1                                     # a whole small sphere
python3 fetch.py level202-r13952 histories.json exchanges.json  # index of the seven journals
python3 fetch.py level202-r13952 journals/1597151118        # the journal of observer 0, 171 MB
```

The full level 202 run takes about 41 GB.

## What the files hold

| Files of a run | Question they answer |
| --- | --- |
| `journals/<receiver>.npz`, or `<run>-observer0-journal.npz` on the spheres | Which origin reached this observer, at which of its rounds, through which slot, with which first load |
| `journals/histories.json`, `exchanges.json` | Last exact round of the seven receivers, and what they say about one another |
| `catalogue/strict_*.bin`, `tie_*.bin`, `quiet.bin`, `abstain.bin` | Every contact, sorted by what happened there: loads before and after, charge that crossed |
| `catalogue/formations.bin`, `footprints.bin` | Strict repairs that share a face, as groups |
| `material/*` | One row per observer: state, visits, neighbours, electric record |

The [byte layouts](https://github.com/muellerberndt/large-defect-collider/blob/main/science/reciprocal_seam_v5/CATALOGUE.md)
come with an independent reader that regenerates the small spheres and compares
every field.

## Read one journal

```python
import numpy as np

journal = np.load("oph-records/level1/level1-observer0-journal.npz")
origin = np.cumsum(journal["offset_delta"])     # who, as a key offset
version = np.cumsum(journal["version_delta"])   # at which round of this observer
slot, load = np.divmod(journal["port_and_load"], 4)
print(np.bincount(version))                     # origins gained in each round
```

On level 1 it prints `[ 1  3  4  5  8  9  9 12 12 10  5  2]`: the rings of a ball
that closes around the whole sphere of 80 observers.

## How to read the numbers

- A version is a count of one observer's rounds. It is no duration.
- Charges are in thirds of the unit of the [declared table](../../model/candidate_laws/reciprocal_seam_v5/SPEC.md).
  The transfer read from the other end has the opposite sign.
- An abstention leaves no charge reading. Code −128 marks it.
- A journal holds first loads. The contact files hold what happened afterwards.
- Cite a reading with the campaign, the run, its manifest digest and the key of the
  observer.

From the repository root,
`python3 -m model.candidate_laws.reciprocal_seam_v5.cloud.report --check` compares
the committed receipts with the published counts.
