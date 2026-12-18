# The Unison Arc runs: how to get and check them

The runs show what named homes of the
[Unison Arc law](../../model/candidate_laws/unison/round_screen/README.md) record
on complete spheres that the law's own repair settled. Anyone can download them,
check every byte and replay what two receivers received. Unison Arc is the
reference law of the model, and other laws are under investigation. The final law,
the one that unifies the theory and discharges all premises, has not been found.
The search for that law is work in progress.

- **Download by click:** the [data page](https://floatingpragma.ai/experiments/lss202-data.html)
  lists every file.
- **Fits and controls:** the [spectra guide](../../model/candidate_laws/unison/round_screen/spectra/README.md)
  says what the receivers fit from these records and under which assumptions.

## What was run

| | |
| --- | --- |
| Release | `20261218-spectra-v1` |
| Law | Unison Arc, kernel at commit `ffcc2590b73eaf3fc0d8cb3f7b0852180a7b5357` |
| Spheres | Levels 0 to 4, 20 to 5,120 homes, four seeds per level: 1801 + L, 2801 + L, 3801 + L and 41001 + L on Level L |
| Preparation | A momentum impulse of 2¹⁸ enters the first corner of home 0 in the first active pass |
| Settlement | Every run stops by the law's own repair at the first agreed load minimum |
| Receivers | Home 0 and the last home, each with its own arrival record |
| Size | Twenty runs of five files each, about 1.2 GB; the Level 4 runs hold most of it |
| Level 202 | A region of the same law is in preparation |

A run is named by its level and seed, for example `L3-1804`. In every run home 0
and the last home keep distinct arrival records and reconstruct the same active
history: the two `active_sha256` values of its receipts are equal. The data page
also lists the [unforced follow-up](../../model/candidate_laws/unison/round_screen/spectra/quiet.py),
which uses the same initial seeds and no impulse.

## Check what you download

Two levels of SHA-256 digests bind the records. The top manifest names the
manifest of every run with its digest, and each run manifest names the four record
files of its run with their sizes and digests. The digest of the top manifest is
fixed here:

`a16924a79d171568b4d6d84876bbc6272068f22a7ab90d16cfe354e6851d75c8`

Save this script as `fetch.py`. It needs Python 3.11 and nothing else, and it stops
at the first digest that differs.

```python
import hashlib, json, pathlib, sys, urllib.request

BASE = ("https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-arc/"
        "20261218-spectra-v1/")
TOP = "a16924a79d171568b4d6d84876bbc6272068f22a7ab90d16cfe354e6851d75c8"


def fetch(name, sha256):
    target = pathlib.Path("arc-runs", name)
    target.parent.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256()
    with urllib.request.urlopen(BASE + name) as source, target.open("wb") as out:
        while block := source.read(1 << 20):
            digest.update(block)
            out.write(block)
    if digest.hexdigest() != sha256:
        sys.exit(f"{name}: digest differs")
    return target


top = json.loads(fetch("manifest.json", TOP).read_text())
for run in sys.argv[1:] or top["runs"]:          # runs such as L3-1804; none means all twenty
    entry = top["runs"][run]
    manifest = json.loads(fetch(entry["manifest"], entry["sha256"]).read_text())
    for name, facts in manifest["files"].items():
        print(fetch(f"{run}/{name}", facts["sha256"]), facts["bytes"])
```

```sh
python3 fetch.py L3-1804        # one sphere of 1,280 homes, about 13 MB
python3 fetch.py                # all twenty runs
```

## What the files hold

| File of a run | What it holds |
| --- | --- |
| `home.json` | Addresses, neighbours, ballot order, initial loads, the recorded load transactions and the stopping words |
| `pass.npz` | The meter reports: the public arrays `lo`, `hi`, `rate` and `close` |
| `versions.npz` | Hand outcomes, active and local commitments, seals and seal counts |
| `result.json` | Receipts of the two receivers, the projections of their delivered readings, the fits and their flags |
| `manifest.json` | Settlement counts, receipts, the clock convention and the digests of the four files above |

## Read one run

```python
import json

manifest = json.load(open("arc-runs/L3-1804/manifest.json"))
home0, last = manifest["receipts"]["first"], manifest["receipts"]["last"]
print(manifest["settlement"]["passes"], manifest["settlement"]["final"])
print(home0["seal"], last["seal"], home0["active_sha256"] == last["active_sha256"])
```

On `L3-1804` it prints `220 [14, 1266, 0]` and `268 264 True`: 220 active writes,
a settled sphere with 14 vacancies, 1,266 singles and no double, home 0 sealing at
its version 268, home 1279 at its version 264, and one active history for both.

## Replay

The manifest states what the producer computed. From the repository root, with
NumPy and SciPy installed and the files fetched there, the first command below
checks the digests of `L3-1804` against its `result.json`, replays delivery at
home 0 and the last home, and repeats the receipts, the settlement counts and the
frequency fits. The second settles the same preparation again in a new folder. The
third runs the tests of the reader.

```sh
python3 -B -c 'from pathlib import Path; from model.candidate_laws.unison.round_screen.spectra.verify import check; print(check(Path("arc-runs/L3-1804"))[0]["receipts"])'
p=model.candidate_laws.unison.round_screen.spectra
python3 -B -m "$p.campaign" 3 1804 /tmp/arc-repeat
python3 -B -m pytest -q model/candidate_laws/unison/round_screen/spectra/
```

For all twenty downloads use `python3 -B -m "$p.verify" arc-runs MANIFESTS VIEWS`,
with two new folders in place of MANIFESTS and VIEWS. Separate settlements matched
the home files exactly. Between two machines the Level 4 meter files differed by up
to 5.69 × 10⁻¹⁴ in one reading, so recomputed digests differ at that level. Keep
both receivers on the same preparation and compare those readings numerically.

## How to read the numbers

- A version is a count of one home's own writes. It is no duration.
- One active write is assigned one Planck time, 5.391247 × 10⁻⁴⁴ s, by convention.
  Delivery and seals are excluded.
- Field readings stop at the first agreed load minimum. Delivery and sealing add no
  field readings.
- Cite a reading with the release, the run, its manifest digest and the home.
