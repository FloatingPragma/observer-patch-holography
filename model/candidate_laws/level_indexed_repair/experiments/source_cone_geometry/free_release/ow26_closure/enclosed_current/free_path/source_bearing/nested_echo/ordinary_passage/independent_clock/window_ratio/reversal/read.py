"""Check every journal and the two reversals using signed causal paths and local words."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OBS = run_path(str(HERE.parents[2] / "read.py"))
W = run_path(str(HERE.parent / "window.py"))
EXPECTED = {
    "145/6/83": (53,282), "145/7/83": (98,235), "145/8/83": (37,192),
    "110/0/52": (26,188), "110/1/52": (55,329),
}
P = (0,4)
Q = (1,4)
X = (0,5)
Z = (1,3)


def interval(book, home, a, b, word):
    tape = bytes.fromhex(book[str(home)])
    assert tape[a-1] >= 3 and tuple(tape[a:b]) == word
    assert tape[b-1] >= 3 and all(op < 3 for op in tape[a:b-1])


def nest(book, sent, received, outer, inner, extra=None):
    u, a, b, word = outer
    v, x, y, other_word = inner
    interval(book,u,a,b,word)
    interval(book,v,x,y,other_word)
    if extra:
        z, extra_word = extra
        interval(book,v,y,z,extra_word)
    else:
        z = y
    # The foreign predecessor frontier includes all homes on each signed path.
    pairs, recorded = W["frontier"](book,sent,received,"word")
    W["lookup_rows"](pairs,recorded,[((u,a),(v,x)),((v,z),(u,b))])


def original_controls():
    b = json.loads(gzip.decompress((HERE.parents[2] / "books.json.gz").read_bytes()))["passage"]
    stock, _, roster, _, _ = OBS["PREP"]["survey"]()
    _, ambiguous, pay, receive = OBS["decode"](b,stock,roster)
    assert not ambiguous
    nest(b["books"],pay,receive,(52,3,5,Q),(56,1,3,P))
    _,book,pay,receive = next(row for row in W["preparations"]() if row[0] == (92,))
    nest(book,pay,receive,(56,23,25,Z),(52,37,39,X))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    original_controls()
    data = json.loads(gzip.decompress((HERE/"books.json.gz").read_bytes()))
    assert data.keys() == EXPECTED.keys()
    for name, books in data.items():
        donor, n, buyer = map(int,name.split("/"))
        stock, hand, roster, sink, _ = OBS["PREP"]["survey"]()
        assert len(books) == n+1
        for home, b in zip([donor]*n+[buyer],books):
            rec = {"books":b, "grants":{str(home):[[0,1]]}}
            jobs, ambiguous, pay, receive = OBS["decode"](rec,stock,roster)
            assert set(jobs)=={home} and not ambiguous
            route = OBS["route"](home,jobs[home])
            predicted = OBS["PREP"]["BASE"]["local_route"](home,roster,sink,stock,hand)
            assert route == predicted
            for u in route[:-1]:
                hand[u] = (hand[u]+1)%3
            assert not stock[route[-1]]
            stock[route[-1]] = 1
        assert (len(route)-1,route[-1]) == EXPECTED[name]
        if name == "145/7/83":
            nest(b,pay,receive,(56,7,9,P),(52,1,3,Q),(5,(2,3)))
        elif name == "110/1/52":
            nest(b,pay,receive,(52,4,6,X),(56,1,3,P),(5,Z))
        else:
            quiet = 52 if donor==145 else 56
            assert str(quiet) not in b
        print(name,len(route)-1,"signed payments, landing",route[-1])
    print("The same two local words P and Q have opposite strict containment on two"
          " single-source-budget preparations. The second word pair X and Z independently reverses.")


if __name__ == "__main__":
    main()
