"""Join on paid ring residues. Test which passive contrasts see the odd harmonic."""

import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "turns"
READER = run_path(str(HERE / "fan_read.py"))
RUN = run_path(str(OLD / "three_read.py"))
FILTER = run_path(str(OLD / "coincidence.py"))


def labels():
    # Calibrated graph of the stopped drives, not a drive in a free release.
    data = json.loads(gzip.decompress((OLD / "three.json.gz").read_bytes()))
    plans = (OLD / "THREE_PLAN.md").read_text(encoding="utf-8")
    inputs = [""] + plans.split("```text\n")[1].splitlines()[0].split()
    graph = FILTER["graph"](data, 0)
    assert graph[1:] == FILTER["graph"](data, 1)[1:]
    out = []
    for word in inputs:
        case = data["forward"][word]
        cut = "".join(map(str, RUN["audit"](data, case, word, False)))
        triple = tuple(cut[i:i+6] for i in (0, 6, 12))
        answers = tuple(table.index(h) for table, h in
                        zip((READER["FIVE"], READER["EIGHT"], READER["EIGHT"]), triple))
        assert answers == RUN["panel"](data, case["books"], 0)
        assert answers == RUN["panel"](data, case["books"], 1)
        out.append(triple)
    assert len(set(out)) == 120
    return out, graph[1], graph[2]


def released(triples):
    data = json.loads(gzip.decompress((HERE / "fan.json.gz").read_bytes()))
    saved = None
    for level in (4, 5, 202):
        block = data[str(level)]
        roster = {int(u): row for u, row in block["roster"].items()}
        labs = [READER["fan"]["mount"](roster.get, *a) for a in READER["ANCHORS"][level]]
        menu = dict(READER["fan"]["trials"](level))["frames"]
        index = {tuple(h for h, _ in row): j for j, row in enumerate(menu)}
        for cols in block["cases"]["frames"]:
            rows = list(READER["unpack"](cols, len(menu)))
            for side in range(2):
                addresses = [u for lab in labs for u in lab[2][side]]
                slots = [sorted(roster).index(u) for u in addresses]
                bits = []
                for item in triples:
                    books = rows[index[item]]
                    answer = READER["read_panel"]([[x >= 3 for x in books[j][:2]] for j in slots])
                    bits.append(tuple(map(int, answer)))
                assert len(set(bits)) == 120
                if saved is not None:
                    assert saved == bits
                saved = bits
    return saved


def components(keys, z):
    # Every feasible odd sign is a signed sum of these component vectors.
    edges = {k: set() for k in keys}
    for i, k in enumerate(keys):
        edges[k].add(keys[z[i]])
    colours, vectors = {}, []
    for k in edges:
        if k in colours:
            continue
        queue = [k]
        colours[k] = 1
        for v in queue:
            for w in edges[v]:
                if w not in colours:
                    colours[w] = -colours[v]
                    queue.append(w)
                elif colours[w] == colours[v]:
                    return []
        members = set(queue)
        vectors.append([colours[x] if x in members else 0 for x in keys])
    return vectors


def signs(a, i, j, k, d):
    local = 1 if k or (j and not i) else -1
    joint = -local if a and i and (j or k) and not d else local
    return local, joint


def check():
    triples, rows, z = labels()
    bits = released(triples)

    def spectrum(values):
        return set(FILTER["project"](values, rows, z))

    null = {(0, 0)}
    # All functions that omit a source lie in a sum of these indicator spaces.
    for s in (0, 6, 12):
        keys = [x[:s] + x[s+6:] for x in bits]
        assert all(spectrum([v == k for v in keys]) == null for k in set(keys))
    for n in (3, 4):
        for slots in combinations(range(18), n):
            if len({s // 6 for s in slots}) != 3:
                continue
            keys = [tuple(x[s] for s in slots) for x in bits]
            for f in components(keys, z):
                assert spectrum(f) == null
    local, joint = zip(*(signs(r[0], r[7], r[9], r[10], r[17]) for r in bits))
    assert all(v[z[j]] == -x for v in (local, joint) for j, x in enumerate(v))
    assert spectrum(local) == null and len(spectrum(joint)) == 9
    print("Both signs reverse on all 120 labels. Five detector bits suffice for nonzero overlap.")
    return local, joint


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
