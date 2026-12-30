"""Read the funded relay and test the transferred phase against every signed order."""

from collections import defaultdict, deque
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PHASE = run_path(str(HERE.parent / "phases.py"))
R = PHASE["R"]
P = R["PREFIX"]
ORIGIN = "clock origin"


def history(run, case, shot, roster, label):
    stations = case["stations"]
    rows = [{"words": shot["words"]}]
    frames, paid, _ = P["streams"](rows, roster, tuple(stations[:2]))
    _, _, _, parents, _ = P["R"]["clock_order"](rows, roster, tuple(stations[:2]))
    keys = {}
    local = defaultdict(int)
    for node, (s, _, _, _) in frames.items():
        local[s] += 1
        keys[node] = (
            (s, run["formation"].get(str(s), ""), shot["words"][str(s)][: 2 * local[s]])
            if s in stations
            else (label, node)
        )
    order = [(keys[p], keys[n], 0, True) for n, pr in parents.items() for p in pr]
    marks = []
    for node, (s, tk, received, _) in frames.items():
        if received and s in stations:
            j = stations.index(s)
            if tk[1] == case["motors"][j] and tk[3] <= shot["turns"][j]:
                marks.append((keys[node], j, tk[3]))
    times = {tk: (keys[v["send"][0]], keys[v["receive"][0]]) for tk, v in paid.items()}
    return order, marks, times


def equal(edges, a, b, d):
    edges.extend([(a, b, F(d), False), (b, a, -F(d), False)])


def paths(edges, start):
    """Exact strict difference bounds for weights having denominator dividing 64.

    A simple path has at most N-1 strict edges. Scaling by N+1 and adding
    one per strict edge therefore preserves feasibility and reports openness.
    """
    names = set(k for a, b, _, _ in edges for k in (a, b))
    scale = len(names) + 1
    graph = defaultdict(list)
    for a, b, w, strict in edges:
        assert (64 * F(w)).denominator == 1
        graph[a].append((b, int(64 * w) * scale + int(strict)))
    values = {start: 0}
    queue = deque([start])
    pending = {start}
    distance = {start: 0}
    while queue:
        a = queue.popleft()
        pending.remove(a)
        for b, w in graph[a]:
            v = values[a] + w
            if b not in values or v > values[b]:
                values[b] = v
                distance[b] = distance[a] + 1
                if distance[b] >= len(names):
                    raise ValueError("Inconsistent strict timing constraints")
                if b not in pending:
                    queue.append(b)
                    pending.add(b)
    return values, scale


def lower(edges, start, stop):
    values, scale = paths(edges, start)
    amount, strict = divmod(values[stop], scale)
    return F(amount, 64), bool(strict)


def bounds(edges, node, reference=ORIGIN):
    lo, slo = lower(edges, reference, node)
    back, shi = lower(edges, node, reference)
    return lo, slo, -back, shi


def all_dates(edges):
    floating = object()
    allnames = set(k for a, b, _, _ in edges for k in (a, b))
    # A freely dated auxiliary predecessor reaches every connected component.
    weights, scale = paths(
        edges + [(floating, n, 0, False) for n in allnames], floating
    )
    dates = {n: F(w - weights[ORIGIN], 64 * scale) for n, w in weights.items()}
    assert all(
        (dates[b] - dates[a] > w if s else dates[b] - dates[a] >= w)
        for a, b, w, s in edges
    )
    return dates


def check(old, new, arm):
    prior = old["trials"][arm]
    fresh = new["trials"][arm]
    h, case = next(iter(fresh["continuation"].items()))
    base = prior["continuation"][h]
    assert (
        old["sources"] == new["sources"]
        and prior["opening_bids"] == fresh["opening_bids"]
    )
    assert prior["formation"] == fresh["formation"]
    assert (case["stations"], case["motors"]) == (base["stations"], base["motors"])
    x, y, z = case["stations"]
    obs = case["observations"]
    chart = new["roster"]
    shots = base["shots"]
    d = F(1, 8)
    oldedges = []
    incoming_calibrations = []
    anchors = defaultdict(list)
    for lab, shot in shots.items():
        edges, marks, times = history(prior, base, shot, old["roster"], lab)
        oldedges.extend(edges)
        for key, j, k in marks:
            equal(oldedges, ORIGIN, key, k + (0, F(11, 64), -F(59, 64))[j])
        if lab in R["LABELS"]:
            edge = tuple((x, y, z)["XYZ".index(q)] for q in lab)
            p = R["PULSE"]["echo_tickets"](
                [{"words": shot["words"]}], old["roster"], edge
            )
            for tk in p:
                a, b = times[tk]
                if lab in ("XY", "YX"):
                    incoming_calibrations.append(len(oldedges))
                equal(oldedges, a, b, d)
                anchors[8 + 2 * R["LABELS"].index(lab) + int(tk[1:3] != edge)].append(b)
        if lab == "flight":
            launch, arrival = times[0, x, y, 1]
            issue, landing = times[0, y, z, 1]
            landmarks = (launch, arrival, issue, landing)
    launch, arrival, issue, landing = landmarks
    anchors[5].append(launch)
    anchors[6].append(arrival)
    anchors[7].append(landing)
    # Compare first two dates, periods, origins and reciprocal times across models.
    model = PHASE["stronger"](arm, 0)
    equal(oldedges, ORIGIN, launch, model[5])
    landing_date_constraint = len(oldedges)
    equal(oldedges, ORIGIN, arrival, model[6])
    newedges = oldedges.copy()
    for name, obsrow in obs.items():
        shot, cuts = obsrow["shot"], obsrow["cuts"]
        initial = obs["flight"]["cuts"]["receipt"]
        assert initial == cuts["receipt"]  # even the complete laboratory cut agrees
        if name == "flight":
            assert (
                shot["words"] == shots["flight"]["words"]
                and shot["ledger"] == shots["flight"]["ledger"]
            )
        outward = "outward" in cuts
        returned = "return" in cuts
        assert outward == (name != "withhold")
        for endpoint in (initial, *([cuts["outward"]] if outward else [])):
            assert R["cut_book"](endpoint, new["sources"], fresh) == ([], True)
        entry = obsrow["admission"]
        retired, grant = {
            "flight": (0, 0),
            "withhold": (1, 0),
            "one": (1, 1),
            "six": (1, 6),
        }[name]
        assert (
            entry["home"] == y and entry["clock"] == obs["flight"]["admission"]["clock"]
        )
        assert entry["retired"] == retired and entry["admitted"] == grant
        assert entry["stock_before"] == obs["flight"]["admission"]["stock_before"]
        assert entry["stock_after"] == entry["stock_before"] - retired + grant
        edges, marks, times = history(fresh, case, shot, chart, "new-" + name)
        assert ((0, y, z, 1) in times) == outward
        if outward:
            assert times[0, y, z, 1] == (issue, landing)
        signature = (returned, R["cut_book"](shot, new["sources"], fresh) == ([], True))
        expected = {
            "flight": (False, True),
            "withhold": (False, True),
            "one": (arm == "C3", True),
            "six": (True, arm == "C3"),
        }
        assert signature == expected[name]
        if arm == "C3" and returned:
            counted = cuts["return"]["turns"]
            assert counted == ([5, 5, 5] if name == "six" else [10, 10, 10])
            assert shot["turns"] == ([6, 6, 6] if name == "six" else [10, 10, 10])

        # Source-disturbing controlled echoes only qualify through acquisition
        # of the outward signal; truncate them before the later source contact.
        if not signature[1]:
            early = cuts["outward"]
            edges, marks, times = history(
                fresh, case, early, chart, "new-" + name + "-cut"
            )
        newedges.extend(edges)
        for key, j, k in marks:
            equal(newedges, ORIGIN, key, k + (0, F(11, 64), -F(59, 64))[j])
        if signature == (True, True):
            tickets = R["PULSE"]["echo_tickets"](
                [{"words": shot["words"]}], chart, (y, z)
            )
            assert len(tickets) == 2
            for tk in tickets:
                a, b = times[tk]
                equal(newedges, a, b, d)
    if arm == "C3":
        checks = [
            (
                "Y emission",
                ORIGIN,
                issue,
                (F(203, 64), True, F(4), True),
                (F(203, 64), True, F(31, 8), True),
            ),
            (
                "Z arrival",
                ORIGIN,
                landing,
                (F(211, 64), True, F(4), True),
                (F(211, 64), True, F(4), True),
            ),
            (
                "Y to Z ticket",
                issue,
                landing,
                (F(0), True, F(53, 64), True),
                (d, False, d, False),
            ),
        ]
        for label, ref, n, a, b in checks:
            assert bounds(oldedges, n, ref) == a and bounds(newedges, n, ref) == b
            print(label, "bounds on original / extended journals", a, b)
    if arm != "C3":
        # Keep even the period, origins and original X launch date common
        # with the controls previous example. Change the independently
        # unspecified incoming-edge duration and its corresponding arrival.
        alternate = newedges.copy()
        for i, value in [(k, F(1, 16)) for k in incoming_calibrations] + [
            (landing_date_constraint, model[5] + F(1, 16))
        ]:
            a, b, _, _ = alternate[i]
            alternate[i : i + 2] = [(a, b, value, False), (b, a, -value, False)]
        alt_dates = all_dates(alternate)
        assert alt_dates[arrival] - alt_dates[launch] == F(1, 16)
        print(arm, "also admits first transit of 1/16 at original periods and origins")
    for variant in range(1 + (arm == "C3")):
        fixed = PHASE["stronger"](arm, variant)
        edges = newedges.copy()
        for i, nodes in anchors.items():
            for n in nodes:
                equal(edges, ORIGIN, n, fixed[i])
        dates = all_dates(edges)
        print(
            arm,
            variant,
            tuple(str(dates[n]) for n in (launch, arrival, issue, landing)),
        )
        if arm == "C3":
            assert dates[landing] - dates[issue] == d
            ratio = (dates[landing] - dates[arrival]) / (dates[arrival] - dates[launch])
            assert ratio == (F(5, 4), F(2))[variant]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    get = R["M"]["load"]
    old = get(HERE.parent / "books.json.gz")
    new = get(HERE / "books.json.gz")
    assert old["14"] == old["18"] and new["14"] == new["18"]
    for arm in ("C3", "direct", "blank"):
        check(old["14"], new["14"], arm)
