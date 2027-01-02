"""Compare matched arrivals at 81 with the other payer's earlier contacts."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "insert.py"))
LAB, ANS = READER["LAB"], READER["ANS"]
WIDTH = LAB["WIDTH"]
TRIALS = {
    "peer": ("46", "fc3304b74faeba9ca28892b86924d81ce62ea8b4284efa0f7bca1144d04a7ff7"),
    "challenge": ("5-31", "ebcbfeacd65819389c7561f61adfa11196ecb6ef12f91dbdc857159aba78a031"),
}


def purchases(arm):
    rows, records, _, _, new = ANS["archive"]()
    if arm in TRIALS:
        suffix, digest = TRIALS[arm]
        raw = decompress((HERE / (arm+".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == digest
        pairs = json.loads(raw)
        buyers = ANS["LAB"]["TEST"]["BUYERS"][:10]
        assert pairs.keys() == {f"{i}-{j}-{suffix}" for i, j in combinations(buyers, 2)}
        for tag, (before, after) in pairs.items():
            yield tag, ANS["panel"](rows, "A/0/00/"+tag, before), after
        return
    if arm == "A":
        for tag, (before, after) in READER["archive"]().items():
            yield tag, ANS["panel"](rows, "A/0/00/"+tag, before), after
        return
    assert arm == "B"
    src, cases, _ = ANS["LAB"]["archive"]()
    raw = decompress((HERE / "meeting.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "b056c6cfd99c12b252c0fcf4227f65455c592f2e665b0690389cfdba40e484aa"
    other = json.loads(raw)
    assert set(other) == set(LAB["menu"]())
    for tag, after in sorted(other.items()):
        yield tag, LAB["control"](src, cases, tag), after
    for key in sorted(new):
        tag = key.split("/")[-1]
        yield tag, LAB["control"](src, cases, tag), records[key]


def payers(w, x):
    u, end = x
    return tuple(v for _, v in w[u][end-WIDTH(w, x)+1:end+1])


def forecast(control):
    if READER["insert"](control) != (51, (54, 112)):
        return None
    mark = LAB["lookup"](control)(233, 5, 81)
    groups = sorted(i for u, i in control[2] if u == 14)
    return mark, {187: 35, 190: 36}.get(mark), groups.index(mark)+23


def fixes_ratio(w, rc, edges, rounds):
    """Test 8 T = rounds E even when neither interval is fixed in round units."""
    path, root, basis = ANS["HAND"]["forest"](w, edges)
    a, b, c = [rc[54, i] for i in (55, 63, 79)]
    if not all(x in root for x in (a, b, c)) or not root[a] == root[b] == root[c]:
        return False
    add = ANS["add"]
    reference = add(path[b], path[a], -1)
    span = add(path[c], path[a], -1)
    return not ANS["reduce"](add(span, reference, -rounds, 8), basis)


def peer(data):
    w, _, rc, edges = data
    assert LAB["outcome"](data) == (51, (54, 112))
    for j in (55, 63, 79):
        assert payers(w, rc[54, j]) == (75,)
    for i, j in ((55, 34), (79, 51)):
        assert payers(w, rc[81, j]) == (54, 112)
        assert (rc[54, i], rc[81, j]) in edges
    past = ANS["past"](data, (54, 79))
    selected = sorted((x, y) for x, y in past if {81, 112}.isdisjoint((x[0], y[0])))
    clean = [(x, y) for x, y in selected if 14 not in (x[0], y[0])]

    def spans(subset, signed):
        read, _ = ANS["price"](w, rc, subset, signed)
        return read(54, 55, 63), read(54, 55, 79)

    base = spans(selected, False)
    adjusted = spans(selected, True)
    omitted = spans(clean, True)
    assert base[0] == 8 and base[1]
    ratio = fixes_ratio(w, rc, clean, base[1])
    return base, adjusted, omitted, ratio


def phase(data, mark, sink, changed=False):
    _, _, rc, _ = data
    back = LAB["lookup"](data)
    groups = sorted(i for u, i in rc if u == 14)
    g = groups.index(mark)
    assert back(81, 34, 41) == groups[0]
    assert back(233, 5, 81) == mark
    labels = READER["labels"](data, sink)
    dates = [labels[14][rc[14, j][1]] for j in groups[:g+1]]
    assert dates == list(range(-81-2*g, -80, 2))
    assert labels[81][rc[81, 34][1]] == dates[0]+41
    if changed:
        assert labels[81][rc[81, 51][1]] == 6
        assert labels[54][rc[54, 63][1]] - labels[54][rc[54, 55][1]] == 16
    return g+23


def original_interval(data):
    """Compare the two arrivals from 112, even when their other payers differ."""
    _, _, rc, _ = data
    end, _ = LAB["outcome"](data)
    assert (rc[112, 37], rc[81, end]) in data[3]
    assert payers(data[0], rc[81, 49])[-1] == 112
    outside = sorted(data[3] - {(rc[112, 37], rc[81, end])})
    raw, _ = ANS["price"](data[0], rc, sorted(data[3]), True)
    gap = raw(81, 49, end)
    if gap:
        assert end == 50 and raw(112, 34, 37) == gap
        assert (rc[112, 34], rc[81, 49]) in data[3]
        for k in (34, 37):
            assert WIDTH(data[0], rc[112, k]) == 1
        for signed in (True, False):
            read, _ = ANS["price"](data[0], rc, outside, signed)
            assert read(112, 34, 37) is None
            assert read(81, 49, 50) == gap
    return gap


def evaluate(arm):
    rows, *_ = ANS["archive"]()
    opening = "B" if arm == "B" else "A"
    sink = rows[ANS["LAB"]["LAB"]["SOURCE"][opening]]["sink"]
    selected, ordered = Counter(), Counter()
    table = stable = excluded = 0
    direct = {}
    for tag, control, after in purchases(arm):
        prediction = forecast(control)
        expected = READER["insert"](control)
        data = ANS["panel"](rows, opening+"/0/02/"+tag, after)
        actual = LAB["outcome"](data)
        assert expected is not None and actual == expected
        ordered[actual] += 1
        if arm == "A":
            ANS["possible"](data)
            gap = original_interval(data)
            if gap:
                direct[tag] = gap
        if prediction is None:
            continue
        mark, naive, rounds = prediction
        assert phase(control, mark, sink) == phase(data, mark, sink, changed=True) == rounds
        base, adjusted, clean, ratio = peer(data)
        assert base == (8, rounds)
        assert adjusted[0] == 8 and adjusted[1] in (None, rounds)
        assert clean[0] in (8, None) and clean[1] in (None, rounds)
        if arm != "A":
            ANS["possible"](data)
        selected[rounds] += 1
        table += naive == rounds
        stable += adjusted[1] == rounds
        excluded += ratio
        assert not clean[1] or ratio
    if arm == "A":
        assert direct == {"31-50": 5, "50-71": 6, "71-71": 6}
    return ordered.total(), dict(selected), table, stable, excluded


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    results = {
        "A": (77, {35: 7, 36: 13}, 20, 13, 3),
        "B": (81, {33: 2, 34: 8, 35: 7}, 7, 6, 1),
        "peer": (45, {35: 6, 36: 5}, 11, 5, 0),
        "challenge": (45, {}, 0, 0, 0),
    }
    for menu, target in results.items():
        score = evaluate(menu)
        print(menu, score)
        assert score == target
