"""What can be identified without carrying any price between purchases?"""

from collections import defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import pairwise, permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))
CUT, H, SOURCE = LAB["CUT"], LAB["H"], LAB["SOURCE"]
ORDINARY = {(83, 114): 1, (110, 83): -1}
EXTENDED = {**ORDINARY, (125, 90): -1, (158, 125): 1, (203, 162): 1}


def compatible(edges, shift):
    """Can each close receive a perturbation with these directed differences?"""
    adj = defaultdict(list)
    for a, b in edges:
        cost = shift.get((a[0], b[0]), 0)
        adj[a].append((b, cost))
        adj[b].append((a, -cost))
    value = {}
    for first in adj:
        if first in value:
            continue
        value[first] = 0
        stack = [first]
        while stack:
            a = stack.pop()
            for b, cost in adj[a]:
                if b not in value:
                    value[b] = value[a] + cost
                    stack.append(b)
                elif value[b] != value[a] + cost:
                    return False
    return True


def controlled(words, links, shift):
    pred, succ, edges = links
    basis = {}
    path, root = CUT["forest"](edges, basis)
    CUT["fit"](pred, succ, edges, path, root, shift)
    assert CUT["reduce_row"](LAB["DELTA"], basis)
    assert compatible(edges, shift)
    assert words[110]


def complete(words, links):
    pred, succ, edges = links
    basis = {}
    path, root = CUT["forest"](edges, basis)
    CUT["fit"](pred, succ, edges, path, root, signs=(0,))
    assert not CUT["reduce_row"](LAB["DELTA"], basis)
    counts = []
    for u in (0, 5):
        closes = [(u, i) for i, (inc, _) in enumerate(words[u])
                  if inc and (i+1 == len(words[u]) or not words[u][i+1][0])]
        counts.append(len(closes)-1)
        for a, b in pairwise(closes):
            assert root[a] == root[b]
            gap = CUT["add"](path[b], path[a], -1)
            n, r = divmod(sum(gap.values()), 2)
            assert not r and n > 0
            assert not CUT["reduce_row"](CUT["add"](gap, CUT["ROUND"], -n), basis)
    return counts


def main():
    raw = decompress((HERE / "survey.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "b1d2bc77eb2b9bcaea95a5dbe4f89f8210d59c0987ec907ab39d9ead04279855"
    survey = json.loads(raw)
    trials = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    source = json.loads(decompress((LAB["LOOPS"] / "source.json.gz").read_bytes()))
    a, b = SOURCE["A"], SOURCE["B"]
    for i, (words, row) in enumerate(H["panels"]()):
        if i >= 2:
            break
        start = {int(k): x for k, x in row["start"].items()}
        shift = ORDINARY if i else {(110, 83): 1, (151, 114): -1}
        controlled(words, LAB["links"](words, start, row["sink"]), shift)
    labels = {f"{i}-{j}" for i, j in permutations(source[b]["collar"]["grants"], 2)}
    assert len(labels) == 132 and set(survey) == labels | {"split", "reversed"}
    exceptions = set()
    for label in sorted(labels):
        w, start = LAB["decode"](source[b], survey[label], label, False)
        links = LAB["links"](w, start, source[b]["sink"])
        if not compatible(links[2], ORDINARY):
            exceptions.add(label)
            controlled(w, links, EXTENDED)
    assert exceptions == {"44-5", "44-14"}
    for priority, cases in enumerate(trials):
        w, start = LAB["decode"](source[a], cases[a]["to0"], "to0", priority)
        assert complete(w, LAB["links"](w, start, source[a]["sink"])) == [53, 50]
        case = survey["reversed" if priority else "split"]
        w, start = LAB["decode"](source[b], case, "split", priority)
        assert complete(w, LAB["links"](w, start, source[b]["sink"])) == [50, 52]
    print("All 103 A and 102 B gaps fixed separately at either priority.")
    print("All 132 single transfers on B retain a variable round contrast.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
