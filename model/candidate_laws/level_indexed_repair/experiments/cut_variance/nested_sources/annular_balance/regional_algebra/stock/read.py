"""Count completions from observed joint records on each registered contact cut."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
import gzip
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
AREA = HERE.parents[1]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def net(word):
    entries = bytes.fromhex(word)
    assert all((w & 7) < 6 for w in entries)
    return sum(1 if (w & 7) < 3 else -1 for w in entries)


def paired_inventories(arms, smallest):
    # Compare all stations, including every exterior participant, on each matched mask.
    for mask in range(8):
        before, after = (arms[f"{mask}/{d}"] for d in (0, 3))
        change = {}
        for h in before.keys() | after.keys():
            delta = net(after.get(h, "")) - net(before.get(h, ""))
            if delta:
                change[int(h)] = delta
        assert change == {0: -1, 3: 1}
        assert change.keys() <= smallest and sum(change.values()) == 0


def stock(arms, inside, homes):
    # Register the completed fresh histories as pairs of inside and outside books.
    # Identify the preparations from the recorded net transfers before using any labels.
    inside_homes = sorted(inside)
    outside_homes = sorted(homes - inside)
    pairs = set()
    completions = [Counter(), Counter()]
    for label, raw in arms.items():
        words = {int(h): w for h, w in raw.items()}
        grants = {h: net(w) for h, w in words.items() if net(w)}
        assert set(words) <= homes and set(grants.values()) == {1}
        donor, = set(grants) & {0, 3}
        mask = sum(1 << j for j, h in enumerate((9, 4, 6)) if h in grants)
        assert len(grants) == 1 + mask.bit_count() and label == f"{mask}/{donor}"
        inner = tuple(words.get(h, "") for h in inside_homes)
        outer = tuple(words.get(h, "") for h in outside_homes)
        assert (inner, outer) not in pairs
        pairs.add((inner, outer))
        completions[int(donor == 3)][inner] += 1
    left, right = completions
    assert len(pairs) == 16 and sum(left.values()) == sum(right.values()) == 8
    assert not left.keys() & right.keys() and {0, 3} <= inside
    # The log of this rational, divided by eight, is dS/dp at the counted reference.
    # The derivative of the measured mean log number of outside completions is its negative.
    sizes = [sorted(group.values()) for group in completions]
    def powers(counts):
        return prod(n ** n for n in counts)
    ratio = Fraction(powers(sizes[0]), powers(sizes[1]))
    all_counts = Counter(i for i, _ in pairs)
    assert all_counts == left + right
    return dict(jointPairs=len(pairs), donorCompletionSizes=sizes,
                entropySlopeExp8=str(ratio), opennessSlopeExp8=str(1 / ratio))


def read():
    geo = load(AREA.parents[1] / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geo["sites"].items()}
    measure = run_path(str(AREA.parents[1] / "shared" / "measure.py"))
    cuts = list(measure["rims"](sites, geo["sink"]))
    banks = load(AREA / "books.json.gz") | load(HERE / "books.json.gz")
    assert set(banks) == {"1500", "1502", "1507", "1508"}
    for bank in banks.values():
        paired_inventories(bank["arms"], cuts[3][0])
    result = {seed: {str(k): stock(bank["arms"], cuts[k][0], set(sites)) for k in (3, 4, 5)}
              for seed, bank in sorted(banks.items())}
    assert [row["entropySlopeExp8"] for row in result["1502"].values()] == ["256", "1", "1"]
    assert all(row["entropySlopeExp8"] == "1" for row in result["1500"].values())
    return result


def check_area_proxy():
    # Each of the 20 launchers was tried at each masked preparation.
    # Count how often a given number of distinct first-exit doors was available.
    surveys = json.loads((AREA / "exit_aperture" / "readings.json").read_text())["ensembles"]
    hist = [Counter(), Counter()]
    for mask in range(8):
        counts = surveys[f"1502/{mask}"]["3"]["ports20"]["distinct"]
        for arm, count in zip(hist, counts, strict=True):
            arm[count] += 1
    assert hist == [Counter({6: 4, 7: 4}), Counter({6: 4, 7: 2, 8: 2})]
    return hist


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    result = read()
    path = HERE / "counted.json"
    if args.record:
        path.write_text(json.dumps(result, indent=2) + "\n")
    assert json.loads(path.read_text()) == result
    print("Cut 3 first-exit door counts by donor:", check_area_proxy())
    for seed, cuts in result.items():
        print(seed, [v["entropySlopeExp8"] for v in cuts.values()])
