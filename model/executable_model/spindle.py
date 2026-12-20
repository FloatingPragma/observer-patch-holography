"""Settle the stored runs of the Unison Spindle law again and read each one back at two homes.

Every run listed in ``unison_spindle/manifest.json`` (eight runs at Levels 1 and 2) is settled from its seed by the
law's own repair in ``unison_spindle/law.py``: every pass until the first agreed load minimum, then delivery until every
home has sealed. The new records go to a temporary folder; the stored ones in ``unison_spindle/records/<run>/`` stay
untouched. Home 0 and the last home then receive the delivered packets and reconstruct the active history. Both must
give the same digest. ``--full`` adds the eight fresh Level 2 runs of the confirmation cohort in
``unison_spindle/clock_replica/``. The Spindle folder stores no Level 0 run.

What is compared.

- ``home.json`` holds the integer history: opening loads, ballots, appointments, codes, stop words and final loads.
  It is identical on macOS and Linux for these runs and is compared byte for byte on every run.
- The integer receipts are compared with the stored manifest on every run: active writes, strict repairs, number of
  hand reads, and for both receivers the last repair, the last receipt and the seal.
- ``pass.npz`` and ``versions.npz`` hold the floating-point readings and the version hashes over them. Their bytes
  depend on the platform's linear algebra (Accelerate on macOS, OpenBLAS and glibc on Linux). They are compared byte
  for byte, with the active and local digests of both receivers, only when a run's manifest entry carries a
  ``platform`` field equal to ``platform_tag()`` of the running machine, or when ``--arrays`` asks for it. The stored
  manifests carry no platform tag, so by default the arrays are not compared. On macOS with Accelerate and the pinned
  NumPy, ``--full --arrays`` reproduces all 48 stored files byte for byte. On Linux with OpenBLAS (NumPy 2.3.5,
  aarch64) the eight archive runs give the same ``home.json`` and different arrays.

CI runs on Linux. There ``model/executable_model/test_spindle.py`` settles all eight archive runs and checks
``home.json`` byte for byte, the agreement of the two receivers and the integer receipts. It compares no array bytes.
"""
from __future__ import annotations

import argparse
import json
import platform
import tempfile
import zipfile
from pathlib import Path

import numpy as np

NAME = 'unison_spindle'
TITLE = 'Unison Spindle law'
FILES = ('home.json', 'pass.npz', 'versions.npz')
COUNTS = ('writes', 'strict', 'signs')
RECEIPTS = ('receiver', 'first', 'last_repair', 'last_receipt', 'seal')
DIGESTS = ('active_sha256', 'local_sha256')


def law():
    from model.candidate_laws.unison_spindle import law
    return law


def stores(full=False):
    """The stored record sets as (records folder, manifest): the archive, and with ``full`` the confirmation cohort."""
    here = law().HERE
    sets = [here / 'records'] + ([here / 'clock_replica' / 'records'] if full else [])
    return [(root, json.loads((root.parent / 'manifest.json').read_bytes())) for root in sets]


def runs(manifest):
    """(level, seed) for every run of a manifest, from its keys 'L<level>-<seed>'."""
    return [tuple(int(x) for x in key[1:].split('-')) for key in manifest]


def platform_tag():
    """The running machine as a manifest entry would name it, e.g. 'Darwin-arm64-accelerate'."""
    try:
        blas = np.show_config(mode='dicts')['Build Dependencies']['blas']['name']
    except (KeyError, TypeError):
        blas = 'unknown'
    return f'{platform.system()}-{platform.machine()}-{blas}'


def write(folder, log, tape, book):
    """The three record files, written as ``unison_loom/law.py`` writes them."""
    folder.mkdir(parents=True, exist_ok=False)
    (folder / 'home.json').write_text(json.dumps(log, sort_keys=True, separators=(',', ':')) + '\n',
                                      encoding='utf-8', newline='\n')
    np.savez_compressed(folder / 'pass.npz', **tape)
    np.savez_compressed(folder / 'versions.npz', **book)


def compare(new, old, names):
    """'identical' when every named file agrees byte for byte, else the first difference.

    An archive whose arrays agree byte for byte but whose compressed stream differs reads 'identical arrays'.
    """
    status = 'identical'
    for name in names:
        if (new / name).read_bytes() == (old / name).read_bytes():
            continue
        if not name.endswith('.npz'):
            return f'{name} differs'
        with zipfile.ZipFile(new / name) as a, zipfile.ZipFile(old / name) as b:
            if sorted(a.namelist()) != sorted(b.namelist()):
                return f'{name} holds other arrays'
            for member in sorted(a.namelist()):
                if a.read(member) != b.read(member):
                    return f'{name}: {member[:-4]} differs'
        status = 'identical arrays'
    return status


def receipts(info, signs, pair, entry, digests):
    """'match' when the receipts agree with the stored manifest entry, else the first difference."""
    counts = dict(writes=len(signs), strict=info['strict_repairs'], signs=int(np.count_nonzero(signs)))
    for key in COUNTS:
        if key in entry and entry[key] != counts[key]:
            return f'{key} {counts[key]} against {entry[key]} stored'
    fields = RECEIPTS + (DIGESTS if digests else ())
    for got, stored in zip(pair, entry['receipts'], strict=True):
        for key in fields:
            if got[key] != stored[key]:
                return f"home {stored['receiver']}: {key} differs from the stored receipt"
    return 'match'


def replay(level, seed, folder, records, manifest, arrays=False):
    """Settle one run into ``folder/<run>``, compare it with ``records/<run>`` and read it back at two homes."""
    from model.candidate_laws.unison import versions
    from model.candidate_laws.unison_dwell.read import receive
    key = f'L{level}-{seed}'
    target, stored, entry = Path(folder) / key, Path(records) / key, manifest[key]
    if target.resolve().is_relative_to(Path(records).resolve()):
        raise ValueError('the replay never writes into the stored records')
    log, tape, book = law().settle(level, seed)
    versions.audit(log, tape, book)
    write(target, log, tape, book)
    arrays = arrays or entry.get('platform') == platform_tag()
    row = dict(level=level, seed=seed, arrays=arrays, records=compare(target, stored, FILES if arrays else FILES[:1]))
    try:
        info, _, signs, pair = receive(target)
    except ValueError as exc:
        return dict(row, problem=str(exc))
    first, last = pair
    return dict(row, homes=len(info['faces']), writes=info['passes'], receivers=[first['receiver'], last['receiver']],
                seals=[first['seal'], last['seal']], active_sha256=first['active_sha256'],
                receipts=receipts(info, signs, pair, entry, arrays))


def failed(row):
    return 'problem' in row or not row['records'].startswith('identical') or row['receipts'] != 'match'


def line(row):
    head = f"Level {row['level']} · run L{row['level']}-{row['seed']}"
    if 'problem' in row:
        return f"{head} · records {row['records']} · {row['problem']}"
    (a, b), (sa, sb) = row['receivers'], row['seals']
    scope = 'all three files' if row['arrays'] else 'home.json'
    return (f"{head} · {row['homes']} homes · {row['writes']} active writes · {scope} {row['records']} · "
            f"receipts {row['receipts']} · home {a} seals at version {sa}, home {b} at {sb} · "
            f"shared active digest {row['active_sha256']}")


def run(argv=None):
    ap = argparse.ArgumentParser(prog='python -m model', description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--full', action='store_true', help='add the eight fresh Level 2 runs of the confirmation cohort')
    ap.add_argument('--arrays', action='store_true',
                    help='compare pass.npz, versions.npz and the receivers\' digests byte for byte as well')
    args = ap.parse_args(argv)
    sets = stores(args.full)
    total = sum(len(manifest) for _, manifest in sets)
    print(f'{TITLE}: {total} stored runs settled again by the law\'s own repair on {platform_tag()}; home.json '
          f'compared byte for byte, arrays {"as well" if args.arrays else "only where a run names this platform"}',
          flush=True)
    rows = []
    with tempfile.TemporaryDirectory(prefix='unison-spindle-') as folder:
        for index, (records, manifest) in enumerate(sets):
            for level, seed in runs(manifest):
                rows.append(replay(level, seed, Path(folder) / str(index), records, manifest, args.arrays))
                print(line(rows[-1]), flush=True)
    bad = [r for r in rows if failed(r)]
    if bad:
        print(f'{len(bad)} of {len(rows)} runs differ from the stored records or between the two homes')
        return 1
    return 0
