"""Settle the reference runs of the Unison Arc law again and read them back at two homes.

Each run of ``round_screen/law.py`` (``RUNS``) is settled from its seed by the law's own repair and written to a
temporary folder. The new records are compared byte for byte with the stored ones in ``round_screen/records/<seed>/``,
which stay untouched. Home 0 and the last home then receive the delivered packets through ``round_screen/receive.py``
and reconstruct the active history; both must give the same digest. Levels 0 to 2 by default; ``--full`` adds the
three Level 3 runs, in which a recorded impulse of 2^18 enters the first corner of home 0 in the first active pass.
"""
from __future__ import annotations

import argparse
import contextlib
import io
import tempfile
import zipfile
from pathlib import Path

NAME = 'unison_arc'
TITLE = 'Unison Arc law'
FILES = ('home.json', 'pass.npz', 'versions.npz')


def launches(level):
    """The recorded operations of a reference run, as in ``law.py``: the impulse at Level 3, none below."""
    from model.candidate_laws.unison.round_screen import law
    return [(1, None, law.PULSE)] if level == 3 else []


def compare(new, old):
    """'identical' when every stored file agrees byte for byte, else the first difference.

    An archive whose arrays agree byte for byte but whose compressed stream differs reads 'identical arrays'.
    """
    status = 'identical'
    for name in FILES:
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


def replay(level, seed, folder, records):
    """Settle one run into ``folder/<seed>``, compare it with ``records/<seed>`` and read it back at two homes."""
    from model.candidate_laws.unison.round_screen import law, receive
    target = Path(folder) / str(seed)
    stored = Path(records) / str(seed)
    if target.resolve().is_relative_to(Path(records).resolve()):
        raise ValueError('the replay never writes into the stored records')
    with contextlib.redirect_stdout(io.StringIO()):
        law.acquire(level, seed, launches(level), target)
    row = dict(level=level, seed=seed, records=compare(target, stored))
    try:
        log, _, pair = receive.both(seed, folder=target)
    except ValueError as exc:
        return dict(row, problem=str(exc))
    first, last = pair['first'], pair['last']
    return dict(row, homes=len(log['faces']), writes=log['passes'], receivers=[first['receiver'], last['receiver']],
                seals=[first['seal'], last['seal']], active_sha256=first['active_sha256'])


def line(row):
    if 'problem' in row:
        return f"Level {row['level']} · seed {row['seed']} · records {row['records']} · {row['problem']}"
    (a, b), (sa, sb) = row['receivers'], row['seals']
    return (f"Level {row['level']} · seed {row['seed']} · {row['homes']} homes · {row['writes']} active writes · "
            f"records {row['records']} · home {a} seals at version {sa}, home {b} at {sb} · "
            f"shared active digest {row['active_sha256']}")


def run(argv=None):
    ap = argparse.ArgumentParser(prog='python -m model', description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--full', action='store_true', help='add the three Level 3 runs with the recorded impulse')
    args = ap.parse_args(argv)
    from model.candidate_laws.unison.round_screen import law
    runs = [(level, seed) for level, seed in law.RUNS if args.full or level <= 2]
    rows = []
    print(f'{TITLE}: {len(runs)} reference runs settled again and compared with the stored records', flush=True)
    with tempfile.TemporaryDirectory(prefix='unison-arc-') as folder:
        for level, seed in runs:
            rows.append(replay(level, seed, folder, law.ROOT))
            print(line(rows[-1]), flush=True)
    failed = [r for r in rows if 'problem' in r or not r['records'].startswith('identical')]
    if failed:
        print(f'{len(failed)} of {len(rows)} runs differ from the stored records or between the two homes')
        return 1
    return 0
