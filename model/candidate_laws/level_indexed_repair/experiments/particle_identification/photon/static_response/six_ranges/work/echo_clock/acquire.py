"""Apply the six-grant reply-triggered gravity protocol to the original optical ring."""
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[2]
WORK = run_path(str(HERE.parent / "acquire.py"))
API, S, SMALL = (WORK[k] for k in ("API", "S", "SMALL"))


def measure(level, width=None):
    old = json.loads(gzip.decompress((STATIC / ("small.json.gz" if level == 1 else "books.json.gz")).read_bytes()))
    sites = old["sites"][:12]
    if level == 1:
        mesh = SMALL["prepare"](1, placement=1, stock=1)
        ids = {u: u for u in range(mesh.sink)}
    else:
        mesh, ids, _ = API["LAB"]["apparatus"](width)
    names = {int(i): int(h) for h, i in ids.items()}
    local = [ids[h] for h in sites]
    hands = np.zeros_like(mesh.hand)
    hands[local] = old["initial"]
    chart, trials = {}, {}

    def register(u):
        name = str(names[u])
        if name not in chart:
            chart[name] = {k: [names.get(int(v)) for v in row] for k, row in
                           (("doors", mesh.near[u]), ("incoming", mesh.priority[u]))}
        return chart[name]

    for u in local:
        ref = old["chart"][str(names[u])]
        assert [register(u)[k] for k in ("doors", "incoming")] == ref
    for mount, rims in API["MOUNTS"].items():
        stocks = np.zeros_like(mesh.stock)
        stocks[local[:6] + [local[i + 6] for i in rims]] = 1
        opening = S.Settlement(replace(mesh, stock=stocks, hand=hands, mask=np.zeros_like(mesh.mask))).advance()
        assert opening.settled and not len(opening.tape)
        for i in range(6):
            for j in ((i - 1) % 6, (i + 1) % 6):
                caller, target = local[i], local[j]
                arrival = 3 + register(target)["incoming"].index(sites[i])
                departure = register(target)["doors"].index(sites[i])
                stage = opening
                rows = []
                for _ in range(3):
                    funds = [caller] * 6
                    bank = S.reserve(stage, funds)
                    S.advance_reserved(bank, funds, limit=0)
                    seen = False
                    returned = False
                    cursor = int(stage.credit[target] + stage.debit[target])
                    while not bank.settled and not returned:
                        bank.advance(limit=1)
                        fresh = bank.words(target)
                        for word in fresh[cursor:]:
                            op = int(word) & 7
                            if op == arrival:
                                seen = True
                            if seen and op == departure:
                                returned = True
                        cursor = len(fresh)
                    words = {}
                    for u in np.flatnonzero((bank.credit + bank.debit) != (stage.credit + stage.debit)):
                        if u == mesh.sink:
                            continue
                        start = int(stage.credit[u] + stage.debit[u])
                        suffix = bank.words(u)[start:].tobytes()
                        if level == 202:
                            for byte in suffix:
                                op = byte & 7
                                if op < 3 and mesh.near[u, op] == mesh.sink:
                                    assert S.drain(S.chart(names[u])[op] // 2), "artificial collar contact"
                        words[str(names[u])] = suffix.hex()
                        register(u)
                    rows.append(dict(words=words, returned=returned, cleared=bool(bank.settled)))
                    stage = bank
                    if not returned:
                        break
                trials[f"{mount}/{i}/{j}"] = rows
    return dict(sites=sites, chart=chart, trials=trials)


def main():
    if not __debug__ or sys.argv[1:] not in (["--small"], ["--record"], []):
        raise SystemExit("Use --small for training, --record to create the held archive, or no flags to replay.")
    if sys.argv[1:] == ["--small"]:
        result, filename = measure(1), "small.json.gz"
    else:
        result, filename = measure(202, 18), "held.json.gz"
        assert result == measure(202, 24)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / filename
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(f"Verified {filename}, {len(result['trials'])} registered optical caller/reflector programmes.")


if __name__ == "__main__":
    main()
