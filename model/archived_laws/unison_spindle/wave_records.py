"""Recover two signed transfer projections from the released home records."""

import base64
from fractions import Fraction
from hashlib import sha256
import json
from urllib.request import urlopen
import zlib

from flint import arb, ctx
import numpy as np

SURVEY = '4d7f9cb3c7194d64eaf129aea01391a0e02d1438'
TABLES = f'https://raw.githubusercontent.com/muellerberndt/universes/{SURVEY}/wave'
ARCHIVE = 'https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-spindle/20261219-settled-v1'
DIGESTS = {
    3: 'fbf1cd50dcd851321180cd291365e555c4cd33a00f1927e57fc34456753cdbdc',
    4: 'e1704f724dcb314491697a8350e28f13e561ac1ba0fb62478a7473cd8e9fbf94',
    5: '2ec08d233e41d05809c053d334fd0c4aeef6896028d73f7d54f1fe3e870ce9eb',
    6: '774ed37153ee5ae7e534ec52ec7cf7937513894b982011bf2b6e8f8ef3e99af6',
}
MANIFESTS = {
    'spindle': '2e5993c450b0fe3d861177b4992964e2c9023c7af82fb331f8b653e8235db46a',
    'loom': '05c3cd77a8f4f4060208e38d824f693c764ef03990442e6cdf31e28b18e8497f',
}
EARLIER = {
    'spindle': '92e95bed8ccff42a29c2eee054c04fc66aef67668d9d02801d6e5ce7fa78e9e9',
    'loom': '9e754d7e1162ad799f99fad1c18b4f6a81f94b257eba4a57c7d48bace99fe559',
}


def load(path, url, expected, fetch):
    if path.exists():
        body = path.read_bytes()
    elif fetch:
        with urlopen(url, timeout=90) as response:
            body = response.read(60_000_000)
    else:
        raise FileNotFoundError(path)
    if sha256(body).hexdigest() != expected:
        raise ValueError(f'wrong input digest at {path}')
    if not path.exists():
        path.write_bytes(body)
    return json.loads(body)


def records(root, fetch=False):
    """Reuse the published electric contrasts. Read both receipts and one shared journal."""
    if fetch:
        root.mkdir(exist_ok=True, parents=True)
    books = {a:load(root/f'{a}.json', f'{ARCHIVE}/{a}/manifest.json', h, fetch)['runs']
             for a, h in MANIFESTS.items()}
    for level, digest in DIGESTS.items():
        name = f'L{level}.json'
        data = load(root/name, f'{TABLES}/{name}', digest, fetch)
        for row in data['records']:
            key = row['sphere']
            for arm, expected in (MANIFESTS if level == 6 else EARLIER).items():
                source = row['source'][arm]
                files = books[arm][key]['files']
                if source['manifest_sha256'] != expected or source['files'] != files:
                    raise ValueError('archive differs from paired survey')
                rec = load(root/f'{key}-{arm}.json', f'{ARCHIVE}/{arm}/{key}/receipts.json',
                           files['receipts.json']['sha256'], fetch)
                ends = rec['receipts']
                if (ends != row['receipts'][arm] or rec['writes'] != row['writes']
                        or rec['law'] != arm or rec['level'] != level
                        or [r['receiver'] for r in ends] != [0, rec['homes']-1]
                        or ends[0]['active_sha256'] != ends[1]['active_sha256']):
                    raise ValueError('receiver disagreement')
            for f in ('home.json', 'pass.npz'):
                if books['spindle'][key]['files'][f] != books['loom'][key]['files'][f]:
                    raise ValueError('different transactions or field')
            info = load(root/f'{key}.json', f'{ARCHIVE}/spindle/{key}/home.json',
                        books['spindle'][key]['files']['home.json']['sha256'], fetch)
            if info['passes'] != row['writes'] or len(info['faces']) != rec['homes']:
                raise ValueError('different preparation')
            yield row, info


def weights(t, frequencies):
    """Round the antisymmetric windows to integers in units of 2^-24."""
    with ctx.workprec(110):
        sine = [(arb(i)/(t-1)).sin_pi() for i in range(2*t-2)]
        h = np.zeros((t, len(frequencies)), dtype=np.int64)
        for i in range(1, t-1):
            scale = sine[i]**2*(1 << 24)
            for j, k in enumerate(frequencies):
                value = scale*sine[(2*k*i) % (2*t-2)]
                rounded = (value+arb(1)/2).floor().unique_fmpz()
                if rounded is None:
                    raise ArithmeticError('unresolved time weight')
                h[i, j] = int(rounded)
    np.testing.assert_array_equal(h, -h[::-1])
    return h


def project(info, frequencies):
    """Contract first differences with h. Sum each home's gain at its side's first corner."""
    t = info['passes']
    n = len(info['faces'])
    if t > 15_000 or n > 81_920:
        raise ValueError('outside the audited release')
    h = weights(t, frequencies)
    sides = {}
    for i, (a, b, c) in enumerate(info['faces']):
        for x, y in ((a, b), (b, c), (c, a)):
            sides[x, y] = i
    if len(sides) != 3*n:
        raise ValueError('duplicate side')
    first = np.empty((n, 3), dtype=int)
    for (x, y), i in sides.items():
        first[i, info['partners'][i].index(sides[y, x])] = x
    # At most six incident sides, changes of at most two per report.
    # Both the time weights and the corner sums fit signed 64-bit integers.
    sums = np.zeros((2, first.max()+1, len(frequencies)), dtype=np.int64)
    gains = np.array([i//3 % 3-i//27 for i in range(81)], dtype=np.int8)
    payload = base64.b64decode(info['records'], validate=True)
    stream, digest = zlib.decompressobj(), sha256()
    for lo in range(0, n, 128):
        count = min(n-lo, 128)
        raw = stream.decompress(payload, 3*t*count)
        payload = stream.unconsumed_tail
        digest.update(raw)
        v = gains[np.frombuffer(raw, np.uint8)].reshape(count, t, 3)
        delta = v[:, 1:]-v[:, :-1]
        a, b, slot = np.nonzero(delta)
        corners = first[lo+a, slot]
        change = delta[a, b, slot, None]
        np.add.at(sums[0], corners, change*h[b])
        np.add.at(sums[1], corners, change*h[b+1])
    if not stream.eof or stream.unused_data or digest.hexdigest() != info['records_sha256']:
        raise ValueError('incomplete transaction stream')
    # Use arbitrary precision from the first product of two accumulated values.
    u, v = np.asarray([(x, y) for x, y in sides if x < y]).T
    w = sums[0, u]-sums[0, v]
    second = np.diff(np.pad(h, ((1, 1), (0, 0))), n=2, axis=0)
    gram = (w.astype(object)**2).sum(axis=0)*(second.astype(object)**2).sum(axis=0)
    current, previous = sums.astype(object)
    both = (current*previous).sum(axis=0)
    norm = (current**2).sum(axis=0)
    return {k:(Fraction(x, 1 << 48), Fraction(y, 1 << 48), Fraction(z, 1 << 96))
            for k, x, y, z in zip(frequencies, norm, both, gram, strict=True)}
