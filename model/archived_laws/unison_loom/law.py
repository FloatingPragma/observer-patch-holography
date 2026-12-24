"""Unison Loom. The moving hand crosses the same link its load drives."""
import argparse
import base64
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import zlib

import numpy as np

from ..chime import sphere
from ..unison import versions
from ..unison.candidate import appointments
from ..unison_dwell.read import receive
from ..unison_weave.law import Weave
from .connection import Mesh, S, adj, central, channels, turns

HERE = Path(__file__).parent
BOOKINGS = [(l, b+l+1) for l in (1, 2) for b in (6090, 7090, 8090, 9090)]


class Loom(Weave):
    def turns(self, lo, hi):
        return turns(self.port, lo - hi)

    def tick(self):
        self.word[:, 3:] *= np.exp(-1j*versions.THETA)

    def interact(self, codes, turns, links, flux):
        if self.pending is not None:
            raise ValueError('uncommitted sign')
        self.tick()
        for ids, i, j, left, _ in self.layers:
            k = self.idx[ids]
            a = turns[k] @ self.word[i, :, None]
            b = adj(turns[k]) @ self.word[j, :, None]
            words = codes[i, left].astype(int)
            odd = (words//27 + words//9 % 3) % 2
            swap = ((odd == 1) & (flux[k] != 0))[:, None, None]
            self.word[i] = np.where(swap, adj(links[k]) @ b, a)[:, :, 0]
            self.word[j] = np.where(swap, links[k] @ a, b)[:, :, 0]
        self.pending = self.read(versions.changes(codes))


def simulate(level, seed, *, exchange=Loom, hand_stream=637, collider=None, experiment=None,
             draws=None, mesh_type=Mesh, allocation=None, reactions=None):
    """A supplied draw stream sets the preparation and meter inputs only."""
    if reactions is not None and (allocation is not None or experiment is not None):
        raise ValueError("conflicting contact rules")
    rng = np.random.default_rng(seed) if draws is None else draws
    faces = sphere.sphere(level).tolist()
    n = len(faces)
    initial = np.array([0, 1, 1, 1, 1, 1, 2], dtype=np.uint8)[rng.integers(7, size=n)]
    log = dict(
        level=level,
        seed=seed,
        faces=faces,
        neighbors=sphere.adjacency(faces),
        ballots=rng.permutation(n).tolist(),
        initial_loads=initial.tolist(),
    )
    visits, order, ind, sides, area = appointments(log)
    log["partners"] = visits
    layers = [sphere._layers(order, visits, rev) for rev in [False, True]]
    lower = np.array([i for i, j in order])
    position = np.array([visits[i].index(j) for i, j in order])
    loads = initial.copy()
    check = initial.copy()
    flood = sphere._flood(log["neighbors"])

    def stop_word():
        return sphere._consent(
            loads, np.asarray(log["neighbors"]).T, flood["latest_seal_version"]
        )

    flags = [stop_word()]
    writes = exchange(log, flags[0], np.random.default_rng([seed, hand_stream]))
    mesh = mesh_type(log)
    edge_count = len(sides)
    links = None
    electric = np.zeros((edge_count, 5, 5), complex)
    readings = {k: [] for k in ["lo", "hi", "rate", "close"]}
    journal = []
    while flags[-1] == 3:
        lo, hi = central(electric) + np.sqrt(2/S)*rng.normal(size=(2, edge_count))
        if experiment is not None and journal:
            bias = experiment.bias(readings["close"][-1])
            lo -= bias
            hi += bias
        if np.any(lo == hi):
            raise ArithmeticError("unresolved comparator tie")
        if reactions is not None:
            previous = journal[-1][lower, position] if journal else None
            codes = reactions.step(order, visits, layers, loads, check, lo[ind], hi[ind],
                                   previous, collider)
        else:
            winner = ((lo[ind] > hi[ind]).astype(np.uint8) if allocation is None else
                      allocation(loads.copy(), layers, lo[ind], hi[ind]))
            codes = (sphere._pass(loads, layers[0], winner) if collider is None else
                     collider(order, visits, loads, winner))
            if not np.array_equal(codes, sphere._pass(check, layers[1], winner)):
                raise ValueError("order dependence")
        code = codes[lower, position].astype(int)
        flux = np.empty(edge_count)
        flux[ind] = code // 3 % 3 - code // 27
        turns = writes.turns(lo, hi)
        if links is None:
            links = turns.copy()
        writes.interact(codes, turns, links, flux)
        loops, grad = mesh.evaluate(links)
        rate = channels(loops) + rng.normal(size=(len(area), 4))/np.sqrt(S)
        links, electric = mesh.step(links, electric, flux, grad)
        if experiment is not None and not journal:
            electric += experiment.pulse(mesh)
        close = central(electric) + rng.normal(size=edge_count)/np.sqrt(S)
        flag = stop_word()
        writes.repair(codes, lo, hi, rate, close, flag)
        journal.append(codes)
        for name, v in zip(readings, [lo, hi, rate, close]):
            readings[name].append(v)
        flags.append(flag)
    passes = len(journal)
    raw = np.concatenate(journal, axis=1).tobytes() if journal else b""
    log.update(
        passes=passes,
        comparisons_per_observer=3 * passes,
        records=base64.b64encode(zlib.compress(raw)).decode(),
        records_sha256=sha256(raw).hexdigest(),
        stop_flags=flags,
        final_loads=loads.tolist(),
        schedules_checked=2,
        strict_repairs=int(min(np.sum(initial == 0), np.sum(initial == 2))),
        flood=flood,
    )
    log["last_pass_gain"] = sphere.last_pass_gain(log).tolist()
    if reactions is None:
        sphere.verify(log)
    else:
        reactions.certify(log)
    tape = {
        k: np.asarray(v).reshape(
            (passes, len(area), 4)
            if k == "rate"
            else (passes, edge_count)
        )
        for k, v in readings.items()
    }
    return log, tape, writes.finish()


def generate(root, *, run=simulate):
    for l,s in BOOKINGS:
        log,tape,book = run(l,s)
        versions.audit(log,tape,book)
        folder = root/f'L{l}-{s}'
        folder.mkdir(parents=True,exist_ok=False)
        (folder/'home.json').write_text(json.dumps(log,sort_keys=True,separators=(',',':'))+'\n',
                                        encoding='utf-8', newline='\n')
        np.savez_compressed(folder/'pass.npz',**tape)
        np.savez_compressed(folder/'versions.npz',**book)
        print(folder.name,log['passes'],log['strict_repairs'],flush=True)


def verify(root):
    result = {}
    for l,s in BOOKINGS:
        folder = root/f'L{l}-{s}'
        info,tape,signs,receipts = receive(folder)
        if ((0 in info['final_loads'] and 2 in info['final_loads']) or info['level']!=l or
                'lab' in tape or len(signs)!=info['passes']):
            raise ValueError('wrong assembly')
        meta = json.loads((folder/'home.json').read_bytes())
        if meta['seed']!=s:
            raise ValueError('wrong seed')
        with np.load(folder/'versions.npz',allow_pickle=False) as book:
            versions.audit(meta,tape,dict(book))
        result[folder.name] = dict(writes=len(signs),strict=info['strict_repairs'],
            signs=int(np.count_nonzero(signs)),receipts=receipts,files={k:sha256((folder/k).read_bytes()).hexdigest()
            for k in ('home.json','versions.npz','pass.npz')})
    return result


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--generate',action='store_true')
    parser.add_argument('--regenerate',action='store_true')
    args = parser.parse_args()
    root = HERE/'records'
    manifest = HERE/'manifest.json'
    if args.generate:
        generate(root)
        manifest.write_text(json.dumps(verify(root),indent=2)+'\n', encoding='utf-8', newline='\n')
    else:
        ref = json.loads(manifest.read_bytes())
        if verify(root)!=ref:
            raise ValueError('different archives')
        if args.regenerate:
            with TemporaryDirectory() as tmp:
                generate(Path(tmp))
                if verify(Path(tmp))!=ref:
                    raise ValueError('regeneration differs')
