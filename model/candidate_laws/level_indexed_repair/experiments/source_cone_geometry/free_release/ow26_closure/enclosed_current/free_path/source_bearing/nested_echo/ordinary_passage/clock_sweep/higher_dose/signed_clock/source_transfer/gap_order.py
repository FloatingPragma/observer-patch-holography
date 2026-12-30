"""Infer the order of two elapsed intervals from one old and one transferred preparation."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRANSFER = run_path(str(HERE / "read.py"))
PRIOR = run_path(str(HERE.parent / "ranges.py"))
MODEL = PRIOR["MODEL"]


def all_trials():
    for (dose, name), book, pay, receive in PRIOR["all_trials"]():
        yield (96, f"{name}/{dose}"), book, pay, receive
    for source, _, _, trials in TRANSFER["verified"]():
        for name, book, pay, receive in trials:
            yield (source, name), book, pay, receive


def main():
    # Coordinates: the two one-way times, then six local opcode weights at
    # 35, then six at 18. These are homogeneous strict inequalities.
    witness = {
        (96, "35/1/2"): ((0,0, -1,-1,0,-1,0,-1, 1,1,0,0,1,1),
                        (((35,11),(35,12)), ((35,6),(35,7)))),
        (95, "18/2/4"): ((0,0, 1,0,1,2,0,0, -1,-1,-1,0,-1,-1),
                        (((18,3),(18,6)), ((18,11),(18,12)))),
    }
    inequalities = set()
    seen = set()
    n = 0
    for label, book, pay, receive in all_trials():
        rows = MODEL["constraints"](book, pay, receive)
        inequalities.update(rows)
        n += 1
        if label in witness:
            row, orders = witness[label]
            assert rows[row] == orders
            seen.add(label)
        if label == (96, "35/2/1"):
            word = bytes.fromhex(book["35"])
            credits = [i for i, op in enumerate(word) if op >= 3]
            gaps = [list(word[i+1:j+1]) for i, j in zip(credits, credits[1:])]
            assert gaps[-2:] == [[1, 5], [2, 3]]
    assert seen == witness.keys() and n == 372 and len(inequalities) == 33111
    # Adding the two measured comparisons gives final gap minus preceding
    # gap minus the positive local issue weight of door 2 at observer 18.
    assert tuple(map(sum, zip(*(r for r, _ in witness.values())))) == (
        0,0, 0,-1,1,1,0,-1, 0,0,-1,0,0,0)
    # A posteriori feasibility is separate from the frozen comparison. The
    # dates need only be assigned at credits; each trial has its own phase.
    feasible = (3,3, 2,1,5,6,1,1, 1,4,1,1,1,8)
    lower =    (0,1, 0,1,0,1,0,0, 0,1,0,0,0,1)
    upper =    (0,0, 0,0,1,0,0,0, 0,0,0,0,0,1)
    for vector, strict in ((feasible, True), (lower, False), (upper, False)):
        margin = min(sum(a*b for a,b in zip(row, vector, strict=True)) for row in inequalities)
        assert margin > 0 if strict else margin >= 0
    # Adding t times either vector to the witness preserves every strict
    # order. The lower direction increases both gaps equally, the upper
    # only the final gap. Continuity fills the interval between the limits.
    for vector, change in ((lower, (1, 1)), (upper, (0, 1))):
        assert (vector[3]+vector[7], vector[4]+vector[5]) == change
    print("35 counts one receipt in each interval. Under a common positive opcode clock")
    print("and stationary directed travel times, final / preceding elapsed time fills (1,infinity).")
    print("Two measured comparisons imply the strict ordering; 372 trials admit the model class.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
