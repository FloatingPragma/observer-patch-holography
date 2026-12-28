"""Measure a live transverse pulse and a signed incident count on matched books."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import takewhile
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "motion"))
from study import Settlement, layout, prepare, read

TRACK = [824, 919, 1016, 1121]
FORK = TRACK[-1]
LATERAL = {"1228": 1228, "1018": 1018}


def acquire(capped=False):
    result = {}
    for priority in ("ordinary", "reversed"):
        options = dict(stock=1, seed=1477, placement=1, reverse_priority=priority == "reversed")
        base = prepare(202, **options)
        distances, rays, common = layout(base)
        remote = min(u for u, d in distances.items() if d == 14 and u % 2 == 0)
        names = set(TRACK) | set(LATERAL.values())
        for _ in range(2):
            names.update(int(v) for u in list(names) for v in base.near[u])
        assert remote not in names and base.sink not in names
        result[priority] = dict(remote=remote, cases={})
        for mount in (("short", "extra") if capped else ("short",)):
            for field in ("blank", *LATERAL):
                for dose in (-1, 0, 1):
                    mesh = prepare(202, **options)
                    for u in distances:
                        if u % 2 == 0:
                            mesh.stock[u] += 3
                    mesh.stock[LATERAL.get(field, remote)] += 1 if capped else -1
                    mesh.stock[TRACK[0]] += dose
                    mesh.stock[remote] -= dose
                    for path in rays + [common]:
                        for u, v in zip(path, path[1:]):
                            mesh.hand[u] = (mesh.near[u].tolist().index(v) + 1) % 3
                    for u in LATERAL.values():
                        side = mesh.near[u].tolist().index(FORK)
                        mesh.hand[u] = side if capped else (side + 1) % 3
                    if mount == "extra":
                        for u, v in zip(TRACK, TRACK[1:]):
                            mesh.hand[u] = mesh.near[u].tolist().index(v)
                    run = Settlement(mesh).advance()
                    assert run.settled
                    funding = int(sum(mesh.stock[mesh.active] - 1))
                    assert int(run.stock[mesh.sink]) == funding == (508 if capped else 506)
                    case = dict(funding=funding, collected=int(run.stock[mesh.sink]), books={})
                    for u in sorted(names):
                        case["books"][str(u)] = dict(
                            opening=int(mesh.stock[u]), near=mesh.near[u].tolist(),
                            priority=mesh.priority[u].tolist(), words=run.words(u).tobytes().hex())
                    result[priority]["cases"][f"{mount}/{field}/{dose}"] = case
    return result


def compact(r):
    return dict(peer=r["peer"], entry=r["entry"], credit=r["credit"], ticket=r["ticket"])


def visit(decoded, home, group):
    _, issued, received, groups = decoded
    intake, out = groups[home][group]
    assert all(r["ticket"] in issued for r in intake)
    assert all(r["ticket"] in received for r in out)
    assert intake[0]["before"] == out[-1]["after"] == 0
    assert len(intake) == len(out)
    return [r["peer"] for r in intake], [r["peer"] for r in out]


def difference(x, y):
    a = Counter(x)
    a.subtract(y)
    return {u: n for u, n in a.items() if n}


def examine(case):
    decoded = read(case)
    events, issued, received, groups = decoded
    first_in, first_out = visit(decoded, FORK, 0)
    beam_in, beam_out = visit(decoded, FORK, 1)
    inputs, payouts = groups[FORK][1]
    near = case["books"][str(FORK)]["near"]
    first_side = near.index(first_out[0])
    earlier = sum(1 for r in events[FORK][:payouts[0]["entry"]-1] if not r["incoming"])
    prediction = [near[(first_side + earlier + k) % 3] for k in range(len(beam_in))]
    assert prediction == beam_out
    follow = {}
    for v in near:
        following, _ = groups[v][1]
        # For these even peers the second positive intake is the one just after
        # the fork's second payout. Check that interval by matching actual tickets.
        seen = [r["ticket"] for r in following if r["peer"] == FORK]
        wanted = [s["ticket"] for s in payouts if s["peer"] == v]
        assert seen == wanted
        follow[v] = dict(peers=[r["peer"] for r in following], arrivals=[compact(received[t]) for t in seen])
    feed = {}
    for u in TRACK[1:-1]:
        arriving, _ = visit(decoded, u, 0)
        feed[u] = arriving
    _, beam_source_issues = visit(decoded, TRACK[-2], 0)
    preparation = {}
    for v in LATERAL.values():
        first_payments = list(takewhile(lambda r: not r["incoming"], events[v]))
        assert all(s["ticket"] in received for s in first_payments)
        at_fork = [s["ticket"] for s in first_payments if s["peer"] == FORK]
        assert at_fork == [r["ticket"] for r in groups[FORK][0][0] if r["peer"] == v]
        preparation[v] = dict(firstIssues=[s["peer"] for s in first_payments],
                              localCredit=first_payments[0]["credit"],atFork=at_fork)
    return dict(earlyIntake=first_in, earlyIssues=first_out,
                earlyTickets=[compact(r) for r in groups[FORK][0][0]],
                preparation=preparation,feed=feed, upstreamIssues=beam_source_issues,
                beamIntake=beam_in, beamIssues=beam_out,
                beamTickets=[compact(r) for r in inputs], beamStart=compact(payouts[0]),
                predicted=prediction, following=follow)


def analyze(raw,capped=False):
    result = {}
    for priority, run in raw.items():
        records = {key:examine(case) for key,case in run["cases"].items()}
        comparisons = []
        for mount in (("short", "extra") if capped else ("short",)):
            for field in ("blank", *LATERAL):
                for dose in (-1, 0, 1):
                    case = records[f"{mount}/{field}/{dose}"]
                    baseline = records[f"{mount}/{field}/0"]
                    quiet = records[f"{mount}/blank/{dose}"]
                    incident = difference(case["earlyIntake"], quiet["earlyIntake"])
                    expose = field != "blank" and not capped
                    assert incident == ({LATERAL[field]:-1} if expose else {})
                    for v in LATERAL.values():
                        paid = case["preparation"][v]["firstIssues"]
                        missing = expose and v == LATERAL[field]
                        assert len(paid) == 3 - int(missing)
                        assert paid.count(FORK) == 1 - int(missing)
                    feed = [difference(case["feed"][u],baseline["feed"][u]) for u in TRACK[1:-1]]
                    beam = difference(case["beamIntake"],baseline["beamIntake"])
                    expected = dose == -1 and mount == "short"
                    if expected:
                        assert feed == [{TRACK[0]:dose},{TRACK[1]:dose}] and beam == {TRACK[2]:dose}
                    else:
                        assert not any(feed) and not beam
                    outgoing = difference(case["beamIssues"],baseline["beamIssues"])
                    assert len(outgoing) == int(expected)
                    # Cross the field-only fork calibration with an independent,
                    # no-pulse upstream count. No held fork intake enters this forecast.
                    quiet_blank = records[f"{mount}/blank/0"]
                    beam_delta = (quiet["upstreamIssues"].count(FORK)
                                  - quiet_blank["upstreamIssues"].count(FORK))
                    cycle = quiet_blank["earlyIssues"][:3]
                    assert cycle[0] == baseline["earlyIssues"][0] and len(set(cycle)) == 3
                    start = len(baseline["earlyIssues"])
                    width = len(baseline["beamIntake"]) + beam_delta
                    crossed = [cycle[(start+k) % 3] for k in range(width)]
                    assert case["beamIssues"] == crossed
                    if expected:
                        side, amount = next(iter(outgoing.items()))
                        assert amount == dose
                        observed = difference(case["following"][side]["peers"],baseline["following"][side]["peers"])
                        assert observed.get(FORK) == dose
                    comparisons.append(dict(mount=mount,field=field,dose=dose,tracked=expected,
                                            earlierField=incident,approach=feed,arrival=beam,
                                            crossedPrediction=crossed,direction=outgoing))
        first = {key:dict(first=r["earlyIntake"],issues=r["earlyIssues"],
                          second=r["beamIntake"],out=r["beamIssues"],
                          credit=r["beamStart"]["credit"],entry=r["beamStart"]["entry"])
                 for key,r in records.items()}
        result[priority] = dict(remote=run["remote"],comparisons=comparisons,readings=first)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--acquire", action="store_true")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--capped", action="store_true")
    args = parser.parse_args()
    prefix = "capped-" if args.capped else ""
    archive = HERE / (prefix + "books.json.gz")
    if args.acquire:
        data = json.dumps(acquire(args.capped), separators=(",",":")).encode()
        if args.write:
            archive.write_bytes(gzip.compress(data,mtime=0))
        else:
            assert gzip.decompress(archive.read_bytes()) == data
    result = analyze(json.loads(gzip.decompress(archive.read_bytes())),args.capped)
    result["booksSHA256"] = sha256(archive.read_bytes()).hexdigest()
    rendered = json.dumps(result, indent=2) + "\n"
    out = HERE / (prefix + "readings.json")
    if args.write:
        out.write_text(rendered)
    else:
        assert out.read_text() == rendered
    for row in result["ordinary"]["comparisons"]:
        if row["tracked"]:
            print(row["mount"],row["field"],row["arrival"],row["direction"])
