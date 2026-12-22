"""Estimate an unoriented port assignment from terminal tags of free pairs."""

import gzip
from hashlib import sha256
import json
from math import log

import numpy as np

from ..calorimeter import flight
from ..frames import forecast, launch, survey
from . import tetrahedron

SLOTS = (0, 1, 5)


def edge(a, b):
    return tuple(sorted((a, b)))


def extract(path, names):
    """Separate the two terminal outcomes from the prefix. Drop port numbers."""
    raw = gzip.decompress(path.read_bytes())
    contacts = set()
    samples, targets, audit = [], [], []
    for n, (_, rows, probabilities) in enumerate(json.loads(raw)):
        holders = [0, 13]
        first_step = None
        words = [[], []]
        ticks = [0, 0]
        counts = [0, 0]
        for row in rows:
            kind, address, setting, mask, status = row[:5]
            is_face = flight.KINDS[kind] == "face"
            homes = (
                sorted(set(forecast.MEMBERS[address]))
                if is_face
                else forecast.PAIRS[address]
            )
            if not is_face:
                contact = edge(*[names[i] for i in homes])
                if n == 0:
                    contacts.add(contact)
                else:
                    assert contact in contacts
            assert len(homes) == (5 if is_face else 2) and 0 <= mask < 2 ** len(homes)
            outcome = flight.OUT[status]
            for k, holder in enumerate(holders):
                if holder not in homes:
                    continue
                end = homes.index(holder)
                ticks[k] += (mask >> end) & 1
                counts[k] += 1
                if outcome not in ("odd", "strict"):
                    continue
                assert kind == 0 and mask == 3
                # Local setting at this end, retained through renaming.
                sense = (2 * setting - 1) * (1 - 2 * end)
                words[k].append((contact, sense))
                if outcome == "odd" and len(row) == 7:
                    holders[k] = homes[1 - end]
                    if not k and first_step is None:
                        first_step = names[holders[k]]
            if outcome == "strict":
                assert set(holders) == set(homes) and len(row) == 9
                for k, holder in enumerate(holders):
                    receiver = 1 - homes.index(holder)
                    samples.append(
                        (
                            words[k],
                            ticks[k],
                            counts[k],
                            names[homes[receiver]],
                            first_step,
                        )
                    )
                    targets.append(int(row[7 + receiver] == 4))
                    audit.append(probabilities[receiver])
                break
        else:
            raise ValueError("No strict meeting")
    assert len(contacts) == 30
    return (
        sorted(contacts),
        samples,
        np.array(targets),
        np.array(audit),
        sha256(raw).hexdigest(),
    )


def frame():
    rows = json.loads(survey.OUT.read_text())["1"]["records"]
    # No lookup of the native port table. Slots are temporary names.
    base = survey.contrast(rows["base_0"])
    h = [survey.contrast(rows[f"hold_0_{j}"]) @ np.linalg.inv(base) for j in (1, 4, 6)]
    plus = np.array(h)
    minus = np.linalg.inv(plus)
    x = minus[0] @ minus[0] @ base[:, 0]
    y = np.eye(3)[0] @ np.linalg.matrix_power(minus[0], 3) @ plus[2]
    for k in range(3):
        tetrahedron.check(minus[k] @ minus[k] @ base[:, k], x)
        tetrahedron.check(
            np.eye(3)[k] @ np.linalg.matrix_power(minus[k], 3) @ plus[2], y
        )
    return x, y, {1: plus, -1: minus}


def predict(edges, assignments, samples, cal):
    x, y, turns = cal
    index = {
        e: np.array([SLOTS.index(c[i]) for c in assignments])
        for i, e in enumerate(edges)
    }
    p = []
    for word, *_ in samples:
        v = np.broadcast_to(x, (len(assignments), 3))
        for e, sign in word:
            v = (turns[sign][index[e]] @ v[..., None])[..., 0]
        p.append((1 + v @ y) / 2)
    p = np.array(p).T
    assert p.min() > -1e-10 and p.max() < 1 + 1e-10
    return np.clip(p, 0, 1)


def score(p, answers):
    """Use a probability forecast as numerator, an upper bound as denominator."""
    hit = np.where(answers, p, 1 - p)
    ll = np.log(np.clip(hit, 1e-10, 1 - 1e-10)).sum(axis=-1)
    ceiling = np.log(np.minimum(1.0, hit + 1e-8)).sum(axis=-1)
    return ll, ceiling


def compare(p, answers, index):
    ll, hi = score(p, answers)
    others = np.arange(len(p)) != index
    mixture = np.logaddexp.reduce(ll) - log(len(p))
    surviving = np.flatnonzero(mixture - hi <= log(200))
    assert list(surviving) == [index]
    pooled = p.mean(axis=0)
    return dict(
        answers=len(answers),
        observed=int(answers.sum()),
        expected=float(p[index].sum()),
        best_gap=float(ll[index] - ll[others].max()),
        min_log_ratio=float(mixture - hi[others].max()),
        brier=float(np.mean((p[index] - answers) ** 2)),
        pooled_brier=float(np.mean((pooled - answers) ** 2)),
        pooled_gap=float(ll[index] - score(pooled, answers)[1]),
    )


def chart(edges):
    """Compute the three-mode Gram matrix from delivered contacts alone."""
    d = np.full((20, 20), 20)
    np.fill_diagonal(d, 0)
    for a, b in edges:
        d[a, b] = d[b, a] = 1
    for a in range(20):
        d = np.minimum(d, d[:, a, None] + d[a, :])
    assert d.max() == 5
    adjacency = (d == 1).astype(int)
    links = [list(map(int, np.flatnonzero(row))) for row in adjacency]
    _, order = tetrahedron.surface(links)
    rot, mir = tetrahedron.symmetries(order)
    root = np.sqrt(5)
    gram = np.array([1, root / 3, 1 / 3, -1 / 3, -root / 3, -1])[d]
    # Integer parts of 3C = U + sqrt(5)V. Check AC=sqrt(5)C and C^2=20C/3.
    u = np.array([3, 0, 1, -1, 0, -3])[d]
    v = np.array([0, 1, 0, 0, -1, 0])[d]
    assert np.array_equal(adjacency @ v, u) and np.array_equal(adjacency @ u, 5 * v)
    assert np.array_equal(u @ u + 5 * (v @ v), 20 * u)
    assert np.array_equal(u @ v + v @ u, 20 * v)
    assert np.array_equal(adjacency @ np.ones(20), 3 * np.ones(20))
    values, frame = np.linalg.eigh(adjacency)
    tetrahedron.check(values[-4:], [root] * 3 + [3])
    frame = frame[:, -4:-1] * np.sqrt(20 / 3)
    tetrahedron.check(gram, frame @ frame.T)
    return d, gram, order, rot, mir


def minority(edges, colours, order):
    lookup = dict(zip(edges, colours, strict=True))
    parity = []
    for h, ns in enumerate(order):
        triad = [SLOTS.index(lookup[edge(h, j)]) for j in ns]
        assert sorted(triad) == [0, 1, 2]
        parity.append((triad[1] - triad[0]) % 3)
    counts = [parity.count(i) for i in parity]
    return tuple(i for i, n in enumerate(counts) if n == 4)


def signature(anchor, d, gram, tet):
    """Name the tetrahedron vertices by contact distance from the anchor."""
    frame = sorted(tet, key=lambda h: d[anchor, h])
    assert d[anchor, frame].tolist() == [1, 2, 3, 4]
    tetrahedron.check(gram[np.ix_(frame, frame)], (4 * np.eye(4) - 1) / 3)
    projections = gram[:, frame]
    tetrahedron.check(0.75 * projections @ projections.T, gram)
    return [tuple(row) for row in d[:, frame].tolist()]


def renamed(seed):
    return list(map(int, np.random.default_rng(seed).permutation(20)))


def register(first, selection, second, anchor, cal):
    """Match a second panel with new names, retaining only one shared home."""
    edges, root, tet = first
    links, rows, tags, _, _ = second
    d, c, _, _, _ = chart(edges)
    signature_first = signature(root, d, c, tet)
    assert len(set(signature_first)) == 20
    e, g, order, rot, mir = chart(links)
    possibilities = {minority(links, w, order) for w in tetrahedron.colourings(links)}
    maps = []
    for t in sorted(possibilities):
        if sorted(e[anchor, list(t)]) != [1, 2, 3, 4]:
            continue
        opposite = signature(anchor, e, g, t)
        if len(set(opposite)) != 20 or set(opposite) != set(signature_first):
            continue
        perm = tuple(signature_first.index(key) for key in opposite)
        assert perm[anchor] == root
        tetrahedron.check(c[np.ix_(perm, perm)], g)
        maps.append(perm)
    assert len(set(maps)) == 6
    assert sum(pm[anchor] == anchor for pm in rot | mir) == 6
    lookup = dict(zip(edges, selection, strict=True))
    classes = [tuple(lookup[edge(pm[a], pm[b])] for a, b in links) for pm in maps]
    assert len(set(classes)) == 6
    # The second 24 releases never enter the selection.
    p = predict(links, classes, rows, cal)
    train = score(p[:, :48], tags[:48])[0]
    pick = int(np.argmax(train))
    valid = compare(p[:, 48:], tags[48:], pick)
    directions = [r[4] for r in rows[48::2] if r[4] is not None]
    assert set(directions) == set(order[anchor])
    placed = [maps[pick][j] for j in directions]
    mismatches = [
        sum(pm[j] != a for j, a in zip(directions, placed, strict=True))
        for i, pm in enumerate(maps)
        if i != pick
    ]
    return maps[pick], dict(
        choices=len(maps),
        training_gap=float(train[pick] - np.delete(train, pick).max()),
        held=valid,
        departures=len(directions),
        nearest=min(mismatches),
        furthest=max(mismatches),
        first_bearings=placed,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    names = renamed(22913)
    edges, s, t, audit, digest = extract(launch.OUT, names)
    assert digest == "3e662e452abf572dac6dc70e327d92c79f240586d53d0a1ed287a11b2da2de09"
    colours = tetrahedron.colourings(edges)
    assert len(colours) == 60
    cal = frame()
    train = predict(edges, colours, s, cal)
    best = int(np.argmax(score(train, t)[0]))
    report = compare(train, t, best)
    other, v, u, second_audit, second_digest = extract(launch.SECOND, names)
    assert (
        second_digest
        == "d39d5d0c0ba30746d5ce0d83288fc4a60de966b1735636b9ec5aef5583555063"
    )
    assert edges == other
    held = predict(edges, colours, v, cal)
    test = compare(held, u, best)
    d, c, order, rot, mir = chart(edges)
    chosen = colours[best]
    tet = minority(edges, chosen, order)
    assert len(tet) == 4
    # All four form an isotropic second moment, but the third moment
    # orders the three neighbours of the nominated sender.
    projections = c[:, list(tet)]
    tetrahedron.check(projections.sum(axis=1), 0)
    tetrahedron.check((projections**2).sum(axis=1), 4 / 3)
    cubic = (projections**3).sum(axis=1)
    tetrahedron.check(sorted(cubic), [-8 / 9] * 4 + [0] * 12 + [8 / 9] * 4)
    tetrahedron.check(sorted(cubic[order[names[0]]]), [-8 / 9, 0, 8 / 9])
    assert sum({p[h] for h in tet} == set(tet) for p in rot) == 12
    assert all({p[h] for h in tet} != set(tet) for p in mir)
    # A separate challenge to the common dictionary. Change one undirected
    # contact at a time, preserving every other setting.
    variants = [
        (j, label)
        for j, value in enumerate(chosen)
        for label in SLOTS
        if value != label
    ]
    changed = [chosen[:j] + (label,) + chosen[j + 1 :] for j, label in variants]
    relaxed = predict(edges, changed, s + v, cal)
    gain = (
        score(relaxed, np.r_[t, u])[0]
        - score(np.r_[train[best], held[best]], np.r_[t, u])[0]
    )
    # Compare both handed classes and the ten candidates with a fixed home star.
    reflected = {tuple(sorted(pm[h] for h in tet)) for pm in mir}
    proper = {tuple(sorted(pm[h] for h in tet)) for pm in rot}
    assert len(proper) == len(reflected) == 5 and not proper & reflected
    image = [minority(edges, w, order) for w in colours]
    mirror = [i for i, vv in enumerate(image) if vv in reflected]
    star = [
        i
        for i, w in enumerate(colours)
        if i != best
        and all(chosen[j] == w[j] for j, e in enumerate(edges) if names[0] in e)
    ]
    assert len(mirror) == 30 and len(star) == 9
    ll = score(held, u)[0]
    new_names = renamed(20261222)
    anon = extract(launch.SECOND, new_names)
    pm, blind = register((edges, names[0], tet), chosen, anon, new_names[0], cal)

    # Only now use the old names, native probabilities and generator's port labels.
    assert [pm[i] for i in new_names] == names
    for archive, seen in ((audit, train[best]), (second_audit, held[best])):
        tetrahedron.check(archive, seen)
    from_reference = forecast.calibration(
        json.loads(survey.OUT.read_text())["1"]["records"]
    )
    for archive_path, results in ((launch.OUT, s), (launch.SECOND, v)):
        for j, (_, rows, _) in enumerate(
            json.loads(gzip.decompress(archive_path.read_bytes()))
        ):
            for index, h in enumerate((0, 13)):
                ref = forecast.follow(rows, h, from_reference)
                _, ticks, count, detector, _ = results[2 * j + index]
                assert (ticks, count, detector) == (
                    ref["ticks"],
                    ref["questions"],
                    names[ref["detector"]],
                )
    restored = {
        edge(names[a], names[b]): p
        for (a, b), p in zip(forecast.PAIRS, forecast.PORT, strict=True)
    }
    rename = {a: b for a, b in zip(chosen, [restored[e] for e in edges], strict=True)}
    assert len(set(rename.values())) == 3 and all(
        rename[z] == restored[e] for e, z in zip(edges, chosen, strict=True)
    )
    inverse = [names.index(i) for i in range(20)]
    blind["first_bearings"] = [inverse[a] for a in blind["first_bearings"]]
    minority_homes = sorted(inverse[h] for h in tet)
    challenges = [
        dict(
            edge=sorted(inverse[h] for h in edges[j]),
            replacement=SLOTS.index(label),
            gain=float(delta),
        )
        for (j, label), delta in zip(variants, gain, strict=True)
        if delta > 0
    ]
    recovered = sorted(
        (*sorted(inverse[h] for h in pair), SLOTS.index(k))
        for pair, k in zip(edges, chosen, strict=True)
    )
    return dict(
        assignments=recovered,
        better=sorted(challenges, key=lambda x: x["edge"]),
        compass={str(inverse[h]): float(cubic[h]) for h in order[names[0]]},
        first=report,
        next=test,
        minority=minority_homes,
        mirror_gap=float(ll[best] - ll[mirror].max()),
        star_gap=float(ll[best] - ll[star].max()),
        blind=blind,
        questions=[sum(r[2] for r in panel) for panel in (s, v)],
        ticks=[sum(r[1] for r in panel) for panel in (s, v)],
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
