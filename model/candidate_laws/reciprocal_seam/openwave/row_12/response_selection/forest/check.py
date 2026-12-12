"""Exact exceptions on a tree and the minimum contact count on a ten-link ring."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROW = HERE.parents[1]
CIRCUIT = ROW / "complete_code_circuit"
RETURN = ROW.parent / "experiments/return_balance"
INVENTORY = ((0, 0), (1, 0), (1, 0), (1, 0), (0, 0), (0, 1), (0, 1))
FIVE = {Fraction(n) for n in (-2, -1, 0, 1)} | {Fraction(-1, 2)}


def require(test, message):
    if not test:
        raise ValueError(message)


def change(before, after):
    c, lower = INVENTORY[before]
    a, b = INVENTORY[after]
    return a - c, b - lower


def material(ldc):
    raw = json.loads(subprocess.check_output(["node", RETURN / "walk.mjs", ldc, "--material"]))
    cols = raw["columns"]
    digest = sha256(json.dumps(cols, separators=(",", ":")).encode()).hexdigest()
    prior = json.loads((RETURN / "selection.json").read_bytes())
    require(prior["material_sha256"] == digest and raw["wasm"] == prior["wasm"], "column digest")
    by_input = defaultdict(set)
    for op, a, b, j, k, amp in cols:
        require(amp and change(a, j) == change(k, b), "inventory balance")
        if op == "exchange":
            require((j, k, amp) == (b, a, 2), "swap")
        by_input[a, b].add((j, k))
    require(len(by_input) == 49 and len(cols) == 153, "missing column")
    return by_input, dict(material_sha256=digest, terms=len(cols), wasm_sha256=raw["wasm"],
                          reader_sha256=raw["js"])


def collision(left, right):
    # Solve x(c-c') = lower-lower' simultaneously on *every* edge.
    roots = set()
    for (c, lower), (a, b) in zip(left, right, strict=True):
        if c != a:
            roots.add(Fraction(lower-b, c-a))
        elif lower != b:
            return None
    return roots.pop() if len(roots) == 1 else None


def roots(shifts):
    records = Counter()
    for u, v in combinations(shifts, 2):
        x = collision(u, v)
        if x is not None:
            records[x] += 1
    return dict(sorted(records.items()))


def star(columns):
    # Orient each seam out of the leaf. Explore all contact choices,
    # keeping the output labels and both currents, dropping multiplicity.
    by_inventory = defaultdict(set)
    for initial in product(range(7), repeat=4):
        paths = {(initial, ((0, 0),)*3)}
        for leaf in (1, 2, 3, 1):
            nxt = set()
            for word, shifts in paths:
                for hub, arm in columns[word[0], word[leaf]]:
                    stocks, currents = list(word), list(shifts)
                    stocks[0], stocks[leaf] = hub, arm
                    c, lower = shifts[leaf-1]
                    a, b = change(word[leaf], arm)
                    currents[leaf-1] = c+a, lower+b
                    nxt.add((tuple(stocks), tuple(currents)))
            paths = nxt
        key = tuple(INVENTORY[k] for k in initial)
        for final, shifts in paths:
            # Independent leaf cut reconstruction.
            require(shifts == tuple(change(initial[i], final[i]) for i in (1, 2, 3)), "leaf shift")
            by_inventory[key].add(shifts)
    shifts = set.union(*by_inventory.values())
    all_roots = roots(shifts)
    fixed = Counter()
    for group in by_inventory.values():
        fixed.update(roots(group))
    require(set(all_roots) == FIVE and set(fixed) == {-1, 0}, "tree exceptions")
    # All single labels. Each pair is an equal coherent input superposition
    # followed by a booked swap and projection on its ideal bright output.
    witness = {}
    for u, v in combinations(product((1, 4, 5), repeat=2), 2):
        x = collision((change(*u),), (change(*v),))
        if x is not None:
            witness.setdefault(x, [u, v])
    require(set(witness) == FIVE, "single-edge witnesses")
    return dict(opening_words=7**4, inventory_classes=len(by_inventory),
                different_currents=len(shifts),
                collisions={str(x): n for x, n in all_roots.items()},
                fixed_inventory_collisions={str(x): fixed[x] for x in sorted(fixed)},
                single_swap_inputs={str(x): witness[x] for x in sorted(witness)})


def tour(initial, hole, direction):
    stocks, n = list(initial), len(initial)
    require(stocks[hole] == 0, "marker")
    c, lower = [0]*n, [0]*n
    steps = []
    for _ in range(n*(n-1)):
        behind = (hole-direction) % n
        i = behind if direction == 1 else hole
        j = (i+1) % n
        hole = behind
        if stocks[i] == stocks[j] == 0:
            continue
        a, b = change(stocks[i], stocks[j])
        c[i] += a
        lower[i] += b
        steps.append(i)
        stocks[i], stocks[j] = stocks[j], stocks[i]
    require(stocks == list(initial), "open tour")
    return tuple(zip(c, lower)), steps


def circuits(ldc, archive):
    prior = json.loads((CIRCUIT / "observations.json").read_bytes())
    native = json.loads((CIRCUIT / "native.json").read_bytes())
    if archive:
        for subdir, key in [("level202-r7904", "manifest_sha256"), ("level1", "level1_manifest_sha256")]:
            file = archive / subdir / "manifest.json"
            require(sha256(file.read_bytes()).hexdigest() == prior[key], subdir)
    checks = 0
    for word in permutations(range(1, 6)):
        opening = word + (0,)*5
        four = tuple(0 if k == 4 else k for k in opening)
        for hole, direction in product(range(5, 10), (-1, 1)):
            shifts, complete = tour(opening, hole, direction)
            small, steps = tour(four, hole, direction)
            require(shifts == small == ((-3*direction, -direction),)*10, "winding")
            require(len(complete) == 50 and set(Counter(steps).values()) == {4}
                    and len(steps) == 40, "contact count")
            require(collision(small, ((0, 0),)*10) == Fraction(1, 3), "resonance")
            checks += 1
    require([r["first_observer"] for r in native["circuits"]] == [r[0] for r in prior["rings"]]
            and all(r["checked_word_orientation_marker_combinations"] == checks
                    for r in native["circuits"]), "ring identity")
    # Ask the Collider for the actual terminal signed readings of the
    # forty-contact programme and omissions. All three use the same bookings.
    start = [1, 2, 3, 0, 5] + [0]*5
    _, steps = tour(start, 9, 1)
    cases, expected = [], []
    for ring in prior["rings"]:
        for omit, delta in ((0, 0), (1, 1), (5, -3)):
            stocks = [0 if k == omit else k for k in start]
            cases.append(dict(ring=ring, start=stocks, steps=steps, mask=0, turn=0))
            expected.append(dict(end=stocks, flux=[delta]*10))
    result = json.loads(subprocess.check_output(
        ["node", RETURN / "walk.mjs", ldc], input=json.dumps(dict(cases=cases, rings=[])).encode()))
    require(result["cases"] == expected and result["calls"] == 240, "Collider replay")
    return dict(release=prior["release"], manifest_sha256=prior["manifest_sha256"],
                level1_manifest_sha256=prior["level1_manifest_sha256"],
                star=native["weak_only_star_observers"], rings=prior["rings"],
                word_direction_marker_combinations=checks, four_stock_opening=start,
                ordered_edge_indices=steps, collider_exchanges=result["calls"],
                raw_thirds_by_case=result["cases"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, default=ROW.parents[5] / "large-defect-collider")
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    columns, source = material(args.ldc)
    data = dict(source=source, star=star(columns), circuit=circuits(args.ldc, args.archive))
    receipt = HERE / "checks.json"
    output = json.dumps(data, indent=2) + "\n"
    if args.write:
        receipt.write_text(output)
    require(receipt.read_text() == output, "receipt differs")
    print(data["star"], data["circuit"]["collider_exchanges"])
