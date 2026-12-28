"""Bound stable sharp-door labels on the published isolated Level 202 flights."""

from collections import Counter
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
TRIAL_DIR = HERE.parents[2] / 'observer_trials'
sys.path.insert(0, str(TRIAL_DIR))
from tickets import solo_flight


def read_flows(archive):
    menus = {}
    lengths = {}
    for trial in archive['trials']:
        grant = trial['grant']
        route = solo_flight(trial, archive['sink'])
        sites = trial['sites']
        words = {home: bytes.fromhex(book['words']) for home, book in sites.items()}
        observed = {}
        for (before, at, receipt), (after, _, _) in zip(route, route[1:]):
            assert at == receipt[0] == after[0]
            assert receipt[1] + 1 == after[1] and receipt[2] == after[2]
            home = str(at)
            book = sites[home]
            index = receipt[1] - book['version'] - 1
            incoming, outgoing = words[home][index:index + 2]
            assert book['incoming'][(incoming & 7) - 3] == before[0]
            assert outgoing & 7 == after[3]
            key = (at, book['near'].index(before[0]), after[3], incoming >> 3, outgoing >> 3)
            witness = (receipt[2], before[0], before[3], before[4], after[4])
            observed.setdefault(key, witness)
        menus[grant] = observed
        lengths[grant] = len(route)
    return menus, lengths


def components(menus, excluded=(), tag=False):
    groups = []
    representatives = {}
    links = []
    for grant, readings in menus.items():
        tied = {grant}
        for key, witness in readings.items():
            if key[0] in excluded:
                continue
            detector = (key, grant) if tag else key
            prior = representatives.setdefault(detector, (grant, witness))
            if prior[0] in tied:
                continue
            group = next(g for g in groups if prior[0] in g)
            groups.remove(group)
            tied |= group
            links.append(dict(grants=[prior[0], grant], reading=key, local=[prior[1], witness]))
        groups.append(tied)
    return [sorted(group) for group in groups], links


def analyze():
    source = TRIAL_DIR / 'data/isolated-trials.json.gz'
    digest = sha256(source.read_bytes()).hexdigest()
    inventory = json.loads((source.parent / 'inventory.json').read_text())
    assert digest == inventory['sha256'][source.name]
    with gzip.open(source) as stream:
        archive = json.load(stream)
    menus, lengths = read_flows(archive)
    assert list(menus) == list(range(1, 33))
    train = {k: v for k, v in menus.items() if k <= 16}
    trained, _ = components(train)
    all_groups, links = components(menus)
    away, _ = components(menus, excluded={0})
    control, _ = components(menus, tag=True)
    known = set().union(*train.values())
    tests = {grant: len(known.intersection(readings)) for grant, readings in menus.items() if grant > 16}
    keys = set().union(*menus.values())
    pair_counts = Counter((inc, out) for _, inc, out, _, _ in keys)
    example = [dict(incident=i, outgoing=o, credit=witness[0],
                    issueByPriorStation=witness[1:4], outgoingOrdinal=witness[4])
               for (home, i, o, _, _), witness in menus[1].items() if home == 43]
    assert {(e['outgoing'] - e['incident']) % 3 for e in example} == {0, 1, 2}
    return dict(inputSHA256=digest, opening=archive['root'], transfers=lengths,
                workingHandoffs=sum(length - 1 for length in lengths.values()),
                stations=len({k[0] for k in keys}), distinctLocalReadings=len(keys),
                distinctSitesPerPair={f'{i}-{o}': n for (i,o), n in sorted(pair_counts.items())},
                masks=sorted({k[3:] for k in keys}), trainingComponents=trained,
                knownReadingsOnEachHeldFlight=tests, allComponents=all_groups,
                excludingLaunchHomeComponents=away, grantTaggedControlCount=len(control),
                grant1At43=example, spanningForest=links)


if __name__ == '__main__':
    result = json.dumps(analyze(), indent=2) + '\n'
    path = HERE / 'readings.json'
    if sys.argv[1:] == ['--write']:
        path.write_text(result)
    else:
        assert path.read_text() == result
    print('Verified bounded Level 202 native flight analysis.')
