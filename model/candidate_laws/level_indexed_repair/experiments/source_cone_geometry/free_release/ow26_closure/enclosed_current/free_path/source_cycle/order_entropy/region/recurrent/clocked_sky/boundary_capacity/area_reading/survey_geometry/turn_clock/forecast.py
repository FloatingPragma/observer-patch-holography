"""Forecast serial and simultaneous numbered pulses after matched science receipts."""
from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
AREA = HERE.parents[1]
Q = run_path(str(AREA / "common_receipts/read.py"))
SITES = Q["SITES"]
BUNDLES = {0: 3, 1: 2}


def cases():
    """Select the first occurrence of the unique common six-purchase survey in each cohort."""
    panel = Q["PLAN"]["census"]()[0]
    probes = Q["read_book"](AREA / "common_receipts/books.json.gz")["drives"]
    warm = len(Q["PLAN"]["F"]["F"]["LAB"]["WARM"])
    for name, bank in probes.items():
        original = Q["read_book"](AREA / f"{name}-books.json.gz")
        science = list(Q["GEOMETRY"]["routes"](panel, original))[warm:]
        cuts = list(Q["slices"](bank))
        pairs = defaultdict(dict)
        for i, (route, (leaf, door), _) in enumerate(science):
            if leaf != 33 or route[0] not in (7,65):
                continue
            start = warm + 7*i + 1
            inquiry = tuple(cuts[start:start+6])
            pairs[door,route[0]].setdefault(inquiry,i)
        for door, amount in BUNDLES.items():
            common, = pairs[door,7].keys() & pairs[door,65].keys()
            entry = Q["previous_doors"](b"".join(s[0] for s in common), panel)
            assert entry is not None
            hands = [(k+1)%3 for k in entry]
            for cut in common[:5]:
                hands = [(k+sum(op<3 for op in tape))%3 for k,tape in zip(hands,cut,strict=True)]
            for donor in (7,65):
                i = pairs[door,donor][common]
                yield name, door, donor, i, panel, tuple(hands), amount, common


def predict(panel, initial, amounts):
    """Use each numbered rotor once per issue and the enrolled signed entrance order."""
    hands = dict(zip(SITES,initial,strict=True))
    stock = dict.fromkeys(SITES,1)
    records = []
    for n in amounts:
        stock[0] += n
        words = {u:bytearray() for u in SITES}
        lane = 0
        while any(v>1 for v in stock.values()):
            pending = []
            for u in SITES:
                if u%2 != lane:
                    continue
                for _ in range(min(3,stock[u]-1)):
                    k = hands[u]
                    v = panel["doors"][str(u)][k]
                    words[u].append(k)
                    hands[u] = (k+1)%3
                    stock[u] -= 1
                    if v != panel["sink"]:
                        pending.append((v,panel["incoming"][str(v)].index(u)))
            for v,slot in sorted(pending):
                words[v].append(3+slot)
                stock[v] += 1
            lane = 1-lane
        records.append(tuple(bytes(words[u]) for u in SITES))
    return records, tuple(hands[u] for u in SITES)


def main():
    for name,door,donor,i,panel,hands,amount,common in cases():
        serial, after_s = predict(panel,hands,[1]*amount)
        batch, after_b = predict(panel,hands,[amount])
        assert serial[0] == common[5] and after_s == after_b
        first = batch[0][0]
        outgoing = [panel["doors"]["0"][k] for k in first[:amount]]
        incoming = [panel["incoming"]["0"][k-3] for k in first[amount:2*amount]]
        assert outgoing == {0:[33,7,65],1:[7,65]}[door]
        assert incoming == {0:[65,33,7],1:[65,7]}[door]
        print(name, "33 outlet",door,"donor",donor,"science index",i,
              "outbound",outgoing,"first returns",incoming)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
