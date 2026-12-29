"""Read or reacquire observers 0 and 3's own fresh source books on four held controls."""
from argparse import ArgumentParser
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
HOMES = (0,3)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def acquire(annulus):
    lab = annulus.parent.parent
    kit = run_path(str(lab / "acquire.py"))
    instruments = run_path(str(lab / "shared" / "measure.py"))
    geography = load(lab / "books-202-1500.json.gz")
    sites = {int(h):v for h,v in geography["sites"].items()}
    boundaries = list(instruments["rims"](sites, geography["sink"]))
    assert all(set(HOMES) <= boundaries[k][0] for k in (3,4,5))
    enrolled = sorted({h for k in (3,4,5) for pair in boundaries[k][1] for h in pair})
    assert not set(HOMES).intersection(enrolled)
    previous = load(HERE / "books.json.gz")
    result = {}
    for seed in (1507,1508):
        bank = kit["Settlement"](kit["prepare"](202, seed=seed, stock=4, reverse_priority=True)).advance()
        old = bank.debit + bank.credit
        records = {}
        for mask, donor in [(m,d) for m in range(8) for d in HOMES] + [(6,5),(0,None)]:
            optional = [h for i,h in enumerate((9,4,6)) if mask & (1 << i)]
            grants = ([] if donor is None else [donor]) + optional
            run = kit["settle"](bank,grants)
            new = run.debit + run.credit
            label = f"{mask}/{donor}" if donor is not None else "blank"
            if donor in HOMES:
                cohort = {str(h):run.words(h)[old[h]:new[h]].tobytes().hex()
                          for h in enrolled if new[h]!=old[h]}
                assert cohort == previous[str(seed)][label]
            records[label] = {str(h):run.words(h)[old[h]:new[h]].tobytes().hex() for h in HOMES}
        result[str(seed)] = dict(arms=records,origins={
            str(h):[int(bank.credit[h]),int(bank.debit[h])] for h in HOMES})
    return result


def verify(raw):
    assert set(raw)=={"1507","1508"}
    for seed, record in raw.items():
        cases = record["arms"]
        design = {f"{m}/{d}" for m in range(8) for d in HOMES}
        assert set(cases)==design|{"blank","6/5"}
        assert all(not tape for tape in cases["blank"].values())
        firsts={h:[] for h in HOMES}
        for key, journals in cases.items():
            for h in HOMES:
                tape = bytes.fromhex(journals[str(h)])
                credit,debit = record["origins"][str(h)]
                balance = best = 0
                for page, w in enumerate(tape,1):
                    slot = w & 7
                    assert slot < 6
                    if slot<3:
                        debit += 1
                        balance += 1
                    else:
                        credit += 1
                        balance -= 1
                    if balance>best:
                        firsts[h].append((key,page,credit,debit))
                        best=balance
                assert best == balance == int(key.endswith(f"/{h}"))
        print(seed,"origins [credit,debit]",record["origins"],"first positive prefixes",firsts,
              "matched off-source entry counts",{h:len(v)//2 for h,v in cases["6/5"].items()})


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("annular_balance",type=Path,nargs="?",default=HERE.parents[1])
    cli.add_argument("--native",action="store_true")
    cli.add_argument("--record",action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    dest = HERE/"sources.json.gz"
    if args.native or args.record:
        raw = acquire(args.annular_balance.resolve())
        verify(raw)
        if args.record:
            dest.write_bytes(gzip.compress(json.dumps(raw,separators=(",",":"),sort_keys=True).encode(),mtime=0))
        assert raw == load(dest)
    else:
        verify(load(dest))
