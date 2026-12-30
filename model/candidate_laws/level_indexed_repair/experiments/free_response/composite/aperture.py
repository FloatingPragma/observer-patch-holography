"""One opening for both launches. Translate by cyclic contact order only."""

from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
study = runpy.run_path(str(HERE / "reunion.py"))
contacts, working = study["contacts"], study["working"]
D, P, Q, T, V = 32676953, 32676930, 32676940, 32676958, 32674355
SPLIT = 32676936, 32676938
DOUBLE = 32674364, 32674364
OPENING = {
    32674339: 32674342, 32674341: 32674364, 32674342: 32674341,
    32674347: 32674350, 32674349: 32674360, 32674350: 32674349,
    32674353: 32676936, 32674355: 32674358, 32674357: 32674358,
    32674358: 32674355, 32674360: 32674339, 32674362: 32674367,
    32674364: 32674341, 32674367: 32674360, 32676930: 32676953,
    32676936: 32676977, 32676938: 32676981, 32676940: 32676953,
    32676943: 32676938, 32676948: 32676955, 32676953: 32676930,
    32676955: 32676958, 32676958: 32676953, 32676971: 32676948,
    32676977: 32676936, 32676981: 32676986, 32676986: 32676971,
}
SOURCES = sorted(OPENING.keys() - study["ball"](D, 2))


def translate(d, rotation):
    names, turn = {D: d}, {D: rotation}
    pending = [D]
    while pending:
        u = pending.pop()
        x = names[u]
        ring = contacts(x)
        if not all(map(working, ring)):
            return
        for k, v in enumerate(contacts(u)):
            if v not in OPENING:
                continue
            y = ring[(k + turn[u]) % 3]
            shift = (contacts(y).index(x) - contacts(v).index(u)) % 3
            if v in names:
                if (names[v], turn[v]) != (y, shift):
                    return
            else:
                names[v], turn[v] = y, shift
                pending.append(v)
    assert names.keys() == OPENING.keys()
    if len(set(names.values())) != len(names):
        return
    for u, x in names.items():
        if {names[i] for i in contacts(u) if i in names} != set(contacts(x)) & set(names.values()):
            return
    return names


def mounts():
    for group in study["design"]["layouts"]():
        _, (d, *_) = study["design"]["route"](group, contacts)
        for k in range(3):
            names = translate(d, k)
            if names is None:
                continue
            edges = {names[u]: names[v] for u, v in OPENING.items()}
            assert {names[u] for u in SOURCES} == edges.keys() - study["ball"](d, 2)
            yield f"{d}/{k}", names, edges
