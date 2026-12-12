"""Read both signed records. Do not use source charge labels or seed replay."""
import argparse
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DIGESTS = {
    'level1': 'af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3',
    'level202-r7904': 'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac',
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def acquire(archive, run):
    folder = archive / run
    body = (folder / 'manifest.json').read_bytes()
    m = json.loads(body)
    require(sha256(body).hexdigest() == DIGESTS[run] and m['run'] == run and
            m['release'] == '20261203-electric-seams-v1', 'wrong release or cut')
    n = m['owners']
    small = run == 'level1'

    def array(name, dtype, width):
        p = folder / 'material' / name
        entry = m['files'][run + '/material/' + name]
        require(p.stat().st_size == entry['bytes'] == n * width * np.dtype(dtype).itemsize, name)
        if small:
            require(sha256(p.read_bytes()).hexdigest() == entry['sha256'], name)
        return np.memmap(p, mode='r', dtype=dtype, shape=(n, width))

    rows = array('rows.u8', 'u1', 48)
    links = array('neighbors.u32', '<u4', 3)
    rev = array('reverse.u8', 'u1', 3)
    electric = array('electric.i8', 'i1', 8)
    core = None if small else array('core-mask.u8', 'u1', 1)
    keys = None if small else array('keys.u64', '<u8', 1)

    def inside(i):
        return 0 <= i < n and (small or bool(core[i, 0]))

    def addr(i):
        return i if small else int(keys[i, 0])

    def peer(i, s):
        require(inside(i) and 0 <= s < 3, 'invalid owner or slot')
        j, t = int(links[i, s]), int(rev[i, s])
        if inside(j):
            require(t < 3 and links[j, t] == i and rev[j, t] == s and
                    rows[i, 7] & (1 << s) and rows[j, 7] & (1 << t), 'disputed enrollment')
        return j, t

    births, transfers, windows = {}, [], []

    def birth(i, s):
        j, t = peer(i, s)
        if not inside(j):
            return None
        if rows[i, 0] == 2:
            i, s, j, t = j, t, i, s
        for a, k, before, other in ((i, s, 0, 2), (j, t, 2, 0)):
            require(list(rows[a, :4]) == [before, 1, 2, k] and
                    rows[a, 4+k] == 16 + before + 4*other, 'disputed formation')
        births[addr(i)] = [addr(i), s, addr(j), t, int(electric[i, s]), int(electric[j, t])]
        return addr(i)

    for w in range(1 if small else 16):
        start, width = (0, n) if small else (n//2 + 4096*w, 4096)
        tally = Counter()
        for i in range(start, start+width):
            if not inside(i):
                tally['halo'] += 1
                continue
            if rows[i, 2] == 2:
                birth(i, int(rows[i, 3]))
            if rows[i, 22] != 1:
                tally['no_initiating_booking'] += 1
                continue
            s = int(rows[i, 23])
            j, t = peer(i, s)
            if not inside(j):
                tally['receiver_outside'] += 1
                continue
            if rows[j, 1] != 2:
                tally['other_receiver'] += 1
                continue
            require(rows[j, 0] == 2 and rows[i, 1] == 1 and
                    electric[i, 7] == s and electric[j, 7] == t, 'book disagreement')
            formed = rows[i, 2] == 2
            require(formed or (rows[i, 0] == 1 and rows[i, 2] == 1), 'unknown sender')
            origin = birth(i, int(rows[i, 3])) if formed else None
            if formed and origin is None:
                tally['birth_outside'] += 1
                continue
            tally['formed' if formed else 'prepared'] += 1
            copies = [int(electric[a, k]) for a, slot in ((j, t), (i, s)) for k in (slot, 3, 4)]
            transfers.append([addr(j), t, addr(i), s, origin, *copies])
        require(sum(tally.values()) == width, 'missing owner')
        windows.append(dict(start=start, width=width, counts=dict(tally)))
        if len({r[6]-r[5] for r in transfers if r[4] is not None}) >= 2:
            break
    return dict(manifest_sha256=DIGESTS[run], windows=windows,
                births=list(births.values()), doubles=transfers)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('archive', type=Path)
    cli.add_argument('--write', action='store_true')
    args = cli.parse_args()
    results = {run: acquire(args.archive, run) for run in DIGESTS}
    for run, records in results.items():
        print(run, records['windows'], len(records['births']), Counter(
            (r[4] is not None, r[6]-r[5]) for r in records['doubles']))
    payload = json.dumps(results, separators=(',', ':')) + '\n'
    path = HERE / 'records.json'
    if args.write:
        path.write_text(payload)
    else:
        require(path.read_text() == payload, 'saved records differ')
