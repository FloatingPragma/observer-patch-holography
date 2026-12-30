"""Read the real held bills after the original travelling pulse on one larger chart."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "acquire.py"))
from engine import Settlement
from continuation import reserve, advance_reserved


def acquire():
    a, ix, coords, chart, rim, _ = R["setup"](150)
    b = Settlement(a)
    ref = json.loads(gzip.decompress((HERE.parent / "wider.json.gz").read_bytes()))[
        "202/44/0/0"
    ]["both"]
    prefix = R["prefix"](
        b,
        ix,
        coords,
        "both",
        False,
        False,
        R["RIG"]["PATHS"],
        ref,
        9,
    )
    totals = {}
    for dose, buyer in [(0, None)] + [(n, u) for n in (96, 192) for u in R["BUYERS"]]:
        grants = {} if buyer is None else {ix(buyer): dose}
        fork = reserve(b, grants)
        advance_reserved(fork, grants)
        assert fork.settled and not fork.remaining and fork.sent[rim].sum() == 0
        if buyer is not None:
            index = ix(buyer)
            assert fork.funding_log[index, int(b.credit[index] + b.debit[index])] == (
                dose,
            )
        observed = {}
        for u in chart:
            i = ix(u)
            payers = [int(2 * a.names[j // 2] + j % 2) for j in a.priority[i]]
            assert sorted(payers) == sorted(chart[u])
            observed[u] = {
                "payers": payers,
                "book": fork.words(i).tobytes().hex(),
                "purchaseAfter": int(b.credit[i] + b.debit[i]),
            }
        totals[f"{buyer}/{dose}"] = observed
        print(dose, buyer, flush=True)
    return {"prefix": prefix, "surveys": totals}


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "local_books.json.gz"
    if sys.argv[1:] and not dest.exists():
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(dest.read_bytes())
