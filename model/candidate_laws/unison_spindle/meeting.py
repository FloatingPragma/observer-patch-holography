"""Optional comparison after every owner's original seal. No additional hand draws."""
from hashlib import sha256
import json
import sys
import numpy as np

from ..chime import delivery
from ..unison import observer, versions
from . import clock, profile, seal
from .clock import HERE, STOP


def capsules(info, book):
    for h, peers in enumerate(info['neighbors']):
        end = int(book['seal'][h])
        yield dict(home=h, neighbors=peers, end=end,
                   mark=int(book['hand'][end-1, h]), root=book['local_root'][h])


def compare_inbox(active, extra):
    """The receiver has the original packets and the separate comparison inbox."""
    info, readings, signs, digest = observer.unpack(active, corner_bundle=True)
    origins = {p['home']: p['root'] for p in active}
    n = len(origins)
    hops = seal.seal_clock.distances(info['neighbors'])
    delay = hops.max(axis=1)+1
    local = seal.local(info, readings['lo']-readings['hi'], signs != 0, delay)
    if sorted(p['home'] for p in extra) != list(range(n)):
        raise ValueError('missing comparison')
    receipt = sha256(bytes.fromhex(digest))
    for packet in sorted(extra, key=lambda p: p['home']):
        h = packet['home']
        if (packet['neighbors'] != info['neighbors'][h] or packet['mark'] not in [-1, 1]
                or packet['end'] != info['passes']+delay[h]):
            raise ValueError('wrong comparison')
        routes = [(int(i), int(hops[h, i]), None) for i in hops[h].argsort()]
        versions.check_seal(routes, info['passes'], h, origins[h], digest,
                            packet['mark'], packet['root'])
        local['plus'][h] = packet['mark'] > 0
        receipt.update(packet['root'].tobytes())
    return local, receipt.hexdigest(), info, readings, signs


def joint(active, terminal):
    # Both parts have one fresh draw per reset. Never include the second
    # receiver's view as a second observation of any draw.
    combined = np.zeros(len(active)+len(terminal), terminal.dtype)
    combined[len(active):] = terminal
    for field in ('age', 'plus', 'high'):
        combined[field][:len(active)] = active[field]
    combined['poly'][:len(active), :STOP+1] = active['poly']
    return combined


def experiment(key, spec, recompute=False):
    folder = HERE/'records'/key
    log = json.loads((folder/'home.json').read_bytes())
    with np.load(folder/'pass.npz', allow_pickle=False) as z:
        tape = dict(z)
    with np.load(folder/'versions.npz', allow_pickle=False) as z:
        book = dict(z)
    original = list(observer.packets(log, tape, book))
    extra = list(capsules(log, book))
    hashes, journeys = [], {}
    for receipt in spec['receipts']:
        who = receipt['receiver']
        active, _ = delivery.receive(log, original, who)
        inbox, routes = delivery.receive(log, extra, who)
        local, digest, info, readings, signs = compare_inbox(active, inbox)
        if sha256(b''.join(p['root'].tobytes() for p in
                                     sorted(active, key=lambda p: p['home']))).hexdigest() != receipt['active_sha256']:
            raise ValueError('wrong active commitment')
        if hashes and not np.array_equal(local, common):
            raise ValueError('different comparison')
        hashes.append(digest)
        journeys[str(who)] = routes
        common = local
    if len(set(hashes)) != 1:
        raise ValueError('different digests')
    result = dict(comparison_sha256=digest, arrivals=journeys)
    if key.startswith('L2'):
        path = HERE/('intervals-'+key+'.json')
        d = clock.design(info, readings['lo'][:STOP]-readings['hi'][:STOP], signs[:STOP])
        if recompute:
            panel = profile.region(d, depth=13, cutoff=40)
            path.write_text(json.dumps(panel, indent=2, allow_nan=False)+'\n')
        panel = json.loads(path.read_bytes())
        tests = seal.compare(common, panel)
        result['tests'] = tests
        result['remaining'] = [int(k) for k, v in tests.items() if v['log_gain_lower'] < np.log(40)]
        file = 'profile.json' if key == 'L2-6093' else 'repeat.json'
        first = json.loads((HERE/file).read_bytes())[key]
        cumulative = seal.compare(joint(d, common), first)
        result['joint'] = cumulative
        result['joint_remaining'] = [int(k) for k, v in cumulative.items()
                                     if v['log_gain_lower'] < np.log(20)]
    return result


if __name__ == '__main__':
    out = {}
    for k, v in json.loads((HERE/'manifest.json').read_bytes()).items():
        data = out[k] = experiment(k, v, '--recompute' in sys.argv)
        print(k, data.get('remaining'), data.get('joint_remaining'), {n: round(x['log_gain_lower'], 3)
                                        for n, x in data.get('joint', {}).items()}, flush=True)
    (HERE/'meeting.json').write_text(json.dumps(out, separators=(',', ':'), allow_nan=False)+'\n')
