"""Read three charged tags before and after any number of live field steps on six guarded leaves."""

from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess

import networkx as nx
import sympy as sp

from ..release_energy.chart import Patch, dot, key
from ..weak_reactions.cascade import CAMERA, RUNS, local_rows, records
from ..independent_energy.five import doublets

HERE = Path(__file__).resolve().parent
WORDS = list(combinations(range(6), 3))
PAIRS = list(combinations(range(6), 2))
CHARGE = [i for i, q in enumerate(WORDS) if 5 in q]
NEUTRAL = [WORDS.index(tuple(j for j in range(6) if j not in WORDS[k])) for k in CHARGE]
LOWER_WORDS = [WORDS[k][:-1] for k in CHARGE]
ACTIVE = [(0, 1), (0, 3), (0, 4), (1, 3), (1, 4), (2, 3), (2, 4)]


def integer(matrix):
    assert all(x.is_integer for x in matrix)
    return [[int(v) for v in row] for row in matrix.tolist()]


def fixture(args):
    data = (args.collider / CAMERA).read_bytes()
    history = json.loads((HERE.parent / "defect_histories/readings.json").read_bytes())
    five = json.loads((HERE.parent / "independent_energy/five.json").read_bytes())
    assert sha256(data).hexdigest() == history["digests"]["camera"]
    assert RUNS[five["run"]] == five["manifest_sha256"]
    camera = json.loads(data)["nodes"]
    if args.archive:
        local_rows(args.archive, camera)
    by_site = {row[0]: row for row in camera}
    g, _, _, _ = records(camera)
    path = five["path"]
    c = path[2]
    dist = nx.single_source_shortest_path_length(g, c)
    tree = nx.bfs_tree(g, c, sort_neighbors=sorted)
    leaves = sorted(
        (d, x, next(iter(g[x])))
        for x, d in dist.items()
        if g.degree(x) == 1 and None not in by_site[x][4]
    )
    take = leaves[:6]
    assert [d for d, x, p in take] == [12, 12, 13, 15, 16, 16] and leaves[6][0] == 17
    tips = [x for _, x, _ in take]
    parents = [p for _, _, p in take]
    assert len(set(parents)) == 6 and not g.subgraph(parents).number_of_edges()
    guard = sorted({x for p in parents for x in g[p] if x not in tips})
    inner = five["references"][:6]
    cover = sorted(
        {y for i in (1, 3) for y in g[path[i]] if y not in path and y not in inner}
    )
    colours = inner + guard + cover + [five["references"][6]]
    assert len(colours) == 18 and len(guard) == 10
    block = set(tips + parents + path + colours)
    assert len(block) == 35
    for v in parents + path[1::2]:
        assert None not in by_site[v][4] and set(g[v]) <= block
    # All possible double-vacancy comparisons are covered, including the
    # two outside neighbours of the original doubles.
    sites = {v for u in block for v in nx.shortest_path(tree, c, u)}
    enclosed = tree.subgraph(sites)
    edges = sorted(key(a, b) for a, b in g.subgraph(sites).edges)

    # The strict singlet is oriented in the source's path order.
    def timed(v, w):
        if v in path and w in path and path.index(v) > path.index(w):
            v, w = w, v
        return g[v][w]["rank"], v, w

    schedule = sorted(timed(v, w) for v, w in edges)
    for rank, x, y in schedule:
        i = by_site[x][4].index(y)
        j = by_site[x][5][i]
        assert by_site[y][4][j] == x and by_site[y][5][j] == i
        assert by_site[x][7][i] == by_site[y][7][j] == rank
        assert by_site[x][8][i] == -by_site[y][8][j]
    # The archived source gives the same primary comparisons in native address order.
    assert [g.nodes[v]["opening"] for v in path] == [0, 6, 0, 6, 0]
    layout = dict(
        chain=path,
        tips=tips,
        parents=parents,
        colours=colours,
        tree=list(nx.bfs_edges(enclosed, c)),
        edges=edges,
        schedule=schedule,
        words=WORDS,
    )
    result = json.loads(
        subprocess.check_output(
            ["node", HERE / "replay.mjs", args.collider],
            input=json.dumps(layout).encode(),
        )
    )
    assert all(result[k] == history["digests"][k] for k in ("wasm", "reader"))
    assert result["launch"] == five["collider"]["balanced"]["launches"]
    assert result["flags"] == integer(sp.eye(10))
    assert result["guardFailures"] == [
        g[x][p]["rank"] for x, p in zip(tips, parents, strict=True)
    ]
    return camera, history, layout, take, result


def fields(patch, layout, native):
    # Independently solve the tree flows on all twenty preparations by
    # summing enclosed charge at each subtree cut.
    edges = list(map(tuple, layout["edges"]))
    tips, parents = layout["tips"], layout["parents"]
    colours = layout["colours"]
    tree = nx.DiGraph(layout["tree"])
    assert nx.is_arborescence(tree)
    protected = native.pop("protectedFields")
    plain = native.pop("unprotectedFields")
    bridge = {key(t, p) for t, p in zip(tips, parents)}
    assert len(bridge) == 6
    for t, p in zip(tips, parents):
        assert patch.adjacent[t, p] == patch.adjacent[p, t]
    stable, exposed = [], []
    for i, w in enumerate(WORDS):
        for inputs, store, matching in [
            (protected, stable, True),
            (plain, exposed, False),
        ]:
            q = dict.fromkeys(tree, 0)
            q.update(dict.fromkeys(colours, 1))
            q.update({t: -3 * int(j not in w) for j, t in enumerate(tips)})
            selected = w if matching else (0, 1, 5)
            q.update({p: -3 * int(j in selected) for j, p in enumerate(parents)})
            assert sum(q.values()) == 0
            field = {}
            for a, b in layout["tree"]:
                total = sum(q[x] for x in nx.descendants(tree, b) | {b})
                field[key(a, b)] = total * (1 if b < a else -1)
            assert [field.get(e, 0) for e in edges] == inputs[i]
            store.append(field)
    common = {e: f for e, f in stable[0].items() if e not in bridge}
    assert all(
        {e: f for e, f in f0.items() if e not in bridge} == common for f0 in stable
    )
    common_work = F(dot(common, common), 36)
    assert all(F(dot(v, v), 36) == common_work + F(3, 4) for v in stable)
    # One-step return bound. The upper charge was moved only on the weak
    # stocks in the unprotected arm. Mirror positions stay fixed in that arm.
    impacts = {}
    for i, j in combinations(range(20), 2):
        damage = []
        for arm in stable, exposed:
            v = {s: arm[i][s] - arm[j][s] for s in arm[i]}
            damage.append(dot(v, patch.apply(v)))
        assert damage[0] == 0 and damage[1] > 0
        impacts[i, j] = damage[1]
    _, _, columns = doublets()
    lower = []
    for tag in columns.columnspace():
        p = [F(q * q / (tag.dot(tag))) for q in tag]
        loss = F(0)
        for i, j in combinations(range(10), 2):
            # h²/(4 kappa) times 3/8 bounds the factor in the c5 exponent.
            gamma = impacts[CHARGE[i], CHARGE[j]] / 1728
            loss += 2 * p[i] * p[j] * gamma / (1 + gamma)
        assert loss > 0
        lower.append(loss)
    return dict(
        common_work_at_loading=str(common_work),
        bridge_work="3/4",
        total_work_at_loading=str(common_work + F(3, 4)),
        distinct_word_pairs=len(impacts),
        protected_transverse_differences=0,
        unprotected_min_curl_norm_sq=str(min(impacts.values())),
        unprotected_loss_at_one_record_lower=list(map(str, lower)),
        complete_faces=patch.summary(),
        common_signed_field=[common.get(e, 0) for e in edges],
    )


def readings(native):
    moves = {}
    for j, (a, b) in enumerate(PAIRS):
        table = [r[j] for r in native["transmissions"]]
        M = sp.eye(20)[:, table]
        assert M.T == M and M * M == sp.eye(20)
        for i, w in enumerate(WORDS):
            q = tuple(sorted(({a: b, b: a}.get(x, x) for x in w)))
            assert WORDS[table[i]] == q
        moves[a, b] = M
    # Work in the dressed sharp basis. The first five positions carry the
    # charged word or its complementary neutral word. Position six is the probe.
    identity = sp.eye(20)
    charged = identity[:, CHARGE]
    neutral = identity[:, NEUTRAL]
    raw = sp.Matrix([x["conditional_amplitudes_times_two"] for x in native["launch"]]).T
    a, b, c = raw.columnspace()
    tags = sp.Matrix.hstack(2 * a + b, b, 2 * c + b)
    norm = tags.T * tags
    assert norm == sp.diag(12, 4, 12)
    assert (raw.T * tags).diagonal() == sp.Matrix([[6, 4, 6]])
    acceptance = [str((raw.T * tags)[i, i] ** 2 / (4 * norm[i, i])) for i in range(3)]
    X, Y = charged * tags, neutral * tags
    L = sp.Matrix([[int(i in pair) for pair in LOWER_WORDS] for i in range(5)])
    weak = sp.eye(10) - L.T * (L * L.T).inv() * L
    odd = {pair: (identity - M) / 2 for pair, M in moves.items()}
    assert L * tags == sp.zeros(5, 3)
    assert weak.diagonal() == sp.ones(1, 10) / 2
    assert (
        L.T * L
        == 8 * sp.eye(10)
        - 2
        * charged.T
        * sum((v for p, v in odd.items() if p[1] < 5), sp.zeros(20))
        * charged
    )
    # A copied or unobserved parent layout keeps the two uppers
    # distinguishable when comparing the tips alone.
    weights = sp.Matrix([[q * q / (v.dot(v)) for q in v] for v in tags.columnspace()])
    copied = weights * weights.T
    assert all(sum(copied.row(j)) < 1 for j in range(3))
    assert copied.diagonal() == sp.ones(1, 3) / 4
    assert weights * weak.diagonal().T == sp.ones(3, 1) / 2
    for T in (X, Y):
        assert odd[0, 1] * T == T * sp.diag(0, 1, 1)
        assert odd[3, 4] * T == T * sp.diag(1, 1, 0)
    monitored = sum((odd[p] for p in ACTIVE), sp.zeros(20))
    for T in (X, Y):
        assert monitored * T == T * sp.diag(3, 5, 7) / 2
    probe = sum((moves[i, 5] for i in range(5)), sp.zeros(20))
    assert probe * X == 2 * X + Y and probe * Y == 2 * Y + X
    bright = neutral.T * probe * X / 5
    assert bright.T * bright == norm / 25
    control = (5 * identity - probe) / 2
    assert control * (X + Y) == X + Y and control * (X - Y) == 2 * (X - Y)
    # Coherent undressing with a bright output and the initial D layout.
    selector = sp.Matrix(native["flags"])
    assert selector == sp.eye(10)
    # Ten mutually orthogonal layouts per input word. Collecting only
    # the common output of the controller multiplies each amplitude by 1/10.
    layouts = [set(WORDS[i]) for i in CHARGE]
    gram = sp.Matrix([[int(a == b) for b in layouts] for a in layouts])
    controller = sp.ones(len(layouts), 1) / len(layouts)
    assert (controller.T * gram * controller)[0] == sp.Rational(1, 10)
    coherent = (selector / sp.Integer(10)).T * selector / 10
    assert coherent * tags == tags / 100
    # A swap on the weak part alone leaves every probe parent unchanged.
    # A successful isolated probe flip then identifies the originally moved
    # lower, making the two paired totals 0 and -6 respectively.
    lower_fail = 0
    for i in CHARGE:
        for j in range(5):
            if j in WORDS[i]:
                continue
            changed = WORDS.index(tuple(sorted([j, *WORDS[i][:-1]])))
            assert changed in NEUTRAL
            own, peer = WORDS[i], WORDS[changed]
            before = [-3 * int(t in own) - 3 * int(t not in own) for t in range(6)]
            after = [-3 * int(t in own) - 3 * int(t not in peer) for t in range(6)]
            assert before == [-3] * 6 and sorted(after) == [-6, -3, -3, -3, -3, 0]
            lower_fail += 1
    assert lower_fail == 30
    return dict(
        charged_order=["".join(map(str, q)) for q in LOWER_WORDS],
        tag_numerators=integer(tags),
        squared_norms=[int(x) for x in norm.diagonal()],
        source_retention=acceptance,
        bright_mirror_selection="1/10",
        charge_filter_given_bright="1/10",
        both_flags="1/100",
        reverse_flags_given_storage="1/100",
        tested_charged_weak_weight_if_parents_ignored="1/2",
        paired_weak_weight="1",
        paired_selected_tag_given_matching="1",
        copied_or_ignored_parent_tag_matrix=[
            [str(x) for x in row] for row in copied.tolist()
        ],
        odd_flags_01_34=[[0, 1], [1, 1], [1, 0]],
        internal_exchange_lines=["3/2", "5/2", "7/2"],
        charged_then_neutral_cut_thirds=[-3, 0],
        probe_tip_thirds=[0, -3],
        charged_then_neutral_wide_cut_thirds=[-3, -3],
        probe_pair_thirds=[-3, -3],
        probe_bright_flip_same_tag="1/25",
        probe_odd_action_at_pi_flip_same_tag="1",
        lone_tip_probe_flips_failing_paired_totals=lower_fail,
    )


def run(args):
    camera, master, layout, take, native = fixture(args)
    patch = Patch(camera, layout["chain"][2])
    ledger = fields(patch, layout, native)
    observed = readings(native)
    return dict(
        release=master["release"],
        manifests=RUNS,
        digests=master["digests"],
        leaf_columns=["distance", "tip", "parent"],
        leaves=take,
        layout=layout,
        c4=dict(h="1/3", action_unit=18),
        field=ledger,
        readings=observed,
        collider=native,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--verify", action="store_true")
    cfg = cli.parse_args()
    generated = json.dumps(run(cfg), indent=2) + "\n"
    if cfg.verify:
        assert generated == (HERE / "readings.json").read_text()
        print("Six compensated leaves and full paired readings verified.")
    else:
        print(generated, end="")
