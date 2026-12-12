"""Read-only by default. Enumerate the complete sharp primary instrument exactly."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
SOURCE = LAW / "particles/standard_model/charged_lepton_comparison/defect_histories/readings.json"
FILES = {
    SOURCE: "87a42a6f9e992b24f382af74815c421a5ab935ac4748db0fd3ffdef6492a8de8",
    LAW / "electric.py": "990a421bad592d30eed5459e770b384b2e7720faafda13c3e87ad98f4c3de76d",
    LAW / "../../experiments/joined_seam/replay.py": "d777cf61d5647650e452575ffcd6a68ab5aa636987ebf69145db801bc0566806",
    HERE / "DESIGN.md": "b284f6f9e6733e00e38e0c9aea199c4e4155ca0ef02ec9dea9e859d9be56f4ad",
    HERE / "EXTENSION.md": "5ff66f780fd61ebe1f7ee165451767463b50edea3d04ff1620a22e0a6ab28c8e",
}
LOAD = (0, 1, 1, 1, 1, 1, 2)
Q = (0, 1, 1, 1, 0, -3, -3)
U, L, D = 4, 5, 6
PRIMARY = ("keep", "keep", "strict")
MIXED = ("swap", "swap", "strict")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def advance(a, b, rule=PRIMARY):
    """(left, right, private coin, Born weight). Flux follows from the two charges."""
    key = tuple(sorted((LOAD[a], LOAD[b])))
    op = {(0, 1): rule[0], (1, 2): rule[1], (0, 2): rule[2]}.get(key, "keep")
    if op == "strict":
        return [(x, y, c, F(1, 4)) for c in (0, 1) for x, y in ((U, L), (L, U))]
    if op == "swap":
        return [(b, a, None, F(1))]
    require(op == "keep", "unknown response")
    return [(a, b, None, F(1))]


def verify_columns():
    """Separate check against the actual law. Never used to generate the forecast."""
    sys.path.insert(0, str(LAW.parents[2]))
    from model.candidate_laws.reciprocal_seam import electric

    require(Q == electric.CHARGE_THIRDS, "electric table")
    for a in range(7):
        for b in range(7):
            native = Counter()
            for t in electric.repair_terms(a, b):
                require(t.flux == Q[t.left] - Q[a] == Q[b] - Q[t.right], "electric step")
                coin = None if t.collar is None else t.collar[0]
                native[t.left, t.right, coin] += F(str(t.amplitude ** 2))
            require(native == {(x, y, c): p for x, y, c, p in advance(a, b)}, "sharp law")
            if advance(a, b, MIXED) != advance(a, b):
                t = electric.swap_term(a, b)
                require((t.left, t.right, t.flux) == (b, a, Q[b] - Q[a]), "swap control")


def paths(word, rule=PRIMARY, i=0, contacts=(), probability=F(1)):
    if i == len(word) - 1:
        yield contacts, word, probability
        return
    a, b = word[i:i+2]
    for x, y, coin, weight in advance(a, b, rule):
        require(LOAD[x] + LOAD[y] == LOAD[a] + LOAD[b], "load budget")
        delta = Q[x] - Q[a]
        require(delta == Q[b] - Q[y], "charge budget")
        # Input loads in path order, strict, two facing changes (left then right).
        event = (LOAD[a], LOAD[b], int(coin is not None), delta, -delta)
        yield from paths(word[:i] + (x, y) + word[i+2:], rule,
                         i+1, contacts+(event,), probability*weight)


def observations(contacts, word):
    """Only the last two owners, without knowledge of which launch produced the record."""
    left, right = contacts[-2:]
    return (left[:3]+(left[4],), right,
            tuple((LOAD[x], Q[x]) for x in word[-2:]))


def tv(a, b):
    return sum(abs(a[k] - b[k]) for k in set(a) | set(b)) / 2


def compare(families, rule=PRIMARY):
    banks = {}
    for label, word in families.items():
        bank = {k: Counter() for k in ("joint", "extra", "presence", "charge")}
        for contacts, final, p in paths(word, rule):
            record = observations(contacts, final)
            bank["joint"][record] += p
            bank["extra"][record, contacts[0][2]] += p
            bank["presence"][LOAD[final[-1]]] += p
            bank["charge"][Q[final[-1]]] += p
        require(all(sum(c.values()) == 1 for c in bank.values()), "missing branch")
        banks[label] = bank
    return banks


def all_tests(banks, changed):
    for j in (0, 2):
        upper, lower = banks[f"{j}U"], banks[f"{j}L"]
        require(tv(upper["charge"], lower["charge"]) == int(changed), "tag control")
        for v in (upper, lower):
            require(v["presence"] == {1: F(1)}, "arrival missing")
            require(tv(v["presence"], banks["sham"]["presence"]) == int(not changed),
                    "changed sham result differs from first run")
    if not changed:
        origins = ("sham", "0U", "0L", "2U", "2L", "4U", "4L")
        for a, b in combinations(origins, 2):
            upstream = all(t[0] in "02" for t in (a, b))
            require(tv(banks[a]["joint"], banks[b]["joint"]) == int(not upstream),
                    "downstream separation")
            require(tv(banks[a]["extra"], banks[b]["extra"]) == int(a[0] != b[0] or a[0] == "4"),
                    "upstream witness")


def alternatives(families):
    choices = ("keep", "swap")
    rows = []
    for rule in product(choices, choices, (*choices, "strict")):
        banks = compare(families, rule)
        arrivals = {name: b["presence"][1] for name, b in banks.items() if name[0] != "4"}
        differences = [tv(banks[f"{i}U"]["charge"], banks[f"{i}L"]["charge"]) for i in (0, 2)]
        detects = all(p == 1 for name, p in arrivals.items() if name != "sham")
        rejects = arrivals["sham"] == 0
        tags = differences == [1, 1]
        rows.append(dict(rule_01_12_02=rule,
                         p_single={k: str(v) for k, v in arrivals.items()},
                         charge_tv_0_2=list(map(str, differences)),
                         detects=detects, rejects_sham=rejects, reads_tags=tags))
    require(len(rows) == 12, "rule coverage")
    require(not any(t["detects"] and t["rejects_sham"] and t["reads_tags"] for t in rows),
            "counterexample to the bounded obstruction")
    return rows


def calibrated_record(case):
    """Check both copies of the original four contacts and all deposited launch traces."""
    sites = case["sites"]
    require(len(set(sites)) == 5 and case["opening_load"] == [0, 2, 0, 2, 0], "path")
    services = case["services"]
    ranks = [e["rank"] for e in services]
    require(ranks == [9, 35, 36, 37], "contact order")
    opening = (0, D, 0, D, 0)
    families = {"sham": opening}
    for j in (0, 2, 4):
        for name, tag in (("U", U), ("L", L)):
            families[f"{j}{name}"] = opening[:j]+(tag,)+opening[j+1:]
    found = False
    for events, final, _ in paths(opening):
        matches = []
        for i, (e, (a, b, strict, dl, dr)) in enumerate(zip(services, events, strict=True)):
            require([e["a"], e["b"]] == sites[i:i+2], "wrong address")
            expected = [16*strict+a+4*b, 16*strict+b+4*a]
            require(e["words"] == expected, "contact copies")
            matches.append(e["electric_thirds"] == [dl, dr])
        found |= all(matches) and [Q[x] for x in final] == case["archived_settled_thirds"]
    require(found, "archived joint branch")
    require(len(case["extra_single_trials"]) == 3, "three placements")
    for j, trial in zip((0, 2, 4), case["extra_single_trials"], strict=True):
        require(sites[j] == trial["add_at"], "placement")
        for tag, reading in (("U", "upper"), ("L", "lower")):
            initial = families[f"{j}{tag}"]
            lower = F(0)
            for events, final, p in paths(initial):
                loads = [LOAD[x] for x in initial]
                trace = [loads.copy()]
                for i, event in enumerate(events):
                    if event[2]:
                        loads[i:i+2] = [1, 1]
                    trace.append(loads.copy())
                require(trace == trial["loads"], "launch trace")
                require([r for r, e in zip(ranks, events) if e[2]] == trial["strict_ranks"], "launch flags")
                lower += p * (final[-1] == L)
                require(final[j] == initial[j], "launcher tag lost")
            require(lower == F(trial["endpoint_lower_for_"+reading]), "terminal probability")
    return families


def reporters(m):
    """Enumerate every fixed subset of first strict flags and every placement."""
    patterns = []
    for j in range(m+1):
        opening = tuple(U if i == 2*j else D if i%2 else 0 for i in range(2*m+1))
        seen = set()
        for events, final, _ in paths(opening):
            seen.add(tuple(e[2] for e in events[::2]))
            require(all(LOAD[x] == 1 for x in final), "non-unit terminal load")
        require(seen == {tuple(int(i < j) for i in range(m))}, "threshold")
        patterns.append(seen.pop())
    for size in range(m+1):
        for chosen in combinations(range(m), size):
            distinct = len({tuple(row[i] for i in chosen) for row in patterns})
            require(distinct == size+1, "fixed-subset distinguishability")
    return {"owners": 2*m+1, "first_strict": patterns, "minimum_fixed_reporters": m}


def run():
    for path, digest in FILES.items():
        require(sha256(path.read_bytes()).hexdigest() == digest, f"changed input {path.name}")
    data = json.loads(SOURCE.read_text())
    case = data["longest"]
    families = calibrated_record(case)
    result = dict(release=data["release"], manifests=data["manifests"],
                  input_sha256={f.name: v for f, v in FILES.items()}, sites=case["sites"],
                  services=case["services"], reporter_tests=[reporters(m) for m in range(1, 5)])
    for rule, name in ((PRIMARY, "primary"), (MIXED, "mixed_quiet_exchange")):
        bank = compare(families, rule)
        all_tests(bank, rule == MIXED)
        result[name] = {
            "joint_with_first_bit": {
                k: [{"local_record": rec, "first_strict": bit, "p": str(p)}
                    for (rec, bit), p in sorted(v["extra"].items())]
                for k, v in bank.items()},
            "distances": {
                a+"_"+b: {key: str(tv(bank[a][key], bank[b][key])) for key in bank[a]}
                for a, b in combinations(bank, 2)}}
    result["alternative_rules"] = alternatives(families)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true", help="first creation only")
    parser.add_argument("--native", action="store_true", help="also check all 49 sharp law columns")
    args = parser.parse_args()
    if args.native:
        verify_columns()
    target = HERE / "receipt.json"
    rendered = json.dumps(run(), indent=2) + "\n"
    if args.create:
        with target.open("x") as stream:
            stream.write(rendered)
    require(target.read_text() == rendered, "saved receipt differs")
    print("Verified the path, joint records, both tag controls and fixed reporter subsets.")
