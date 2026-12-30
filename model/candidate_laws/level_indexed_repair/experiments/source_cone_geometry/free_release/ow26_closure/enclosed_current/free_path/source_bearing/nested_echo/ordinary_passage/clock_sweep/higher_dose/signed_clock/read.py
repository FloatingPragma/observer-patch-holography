"""Check the preregistered receipt dates and both fixed travel times on held purchases."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MODEL = run_path(str(HERE.parent / "issue_clock.py"))
BASE = MODEL["SOURCE"]["BASE"]
CHECK = MODEL["SOURCE"]["CHECK"]


def margin(books, pay, receive):
    # Dates are (coefficient of observer 18's unknown phase, known clock reading).
    x, y, *weight = MODEL["WITNESS"]
    dates = {}
    for n, u in enumerate((35, 18)):
        value = credit = 0
        for op in bytes.fromhex(books.get(str(u), "")):
            value += weight[6*n + op]
            if op >= 3:
                credit += 1
                dates[u, credit] = value

    def value(anchor):
        home, credit, direction = anchor
        delay = x if direction == "x" else y if direction == "y" else 0
        return dates[home, credit] - delay

    low = high = fixed = None
    for first, second in MODEL["PROP"]["anchor_comparisons"](books, pay, receive):
        _, a = first
        _, b = second
        d = value(b) - value(a)
        witness = (first, second)
        if a[0] == b[0]:
            if fixed is None or d < fixed[0]:
                fixed = d, witness
        elif b[0] == 18:
            if low is None or -d > low[0]:
                low = -d, witness
        elif high is None or d < high[0]:
            high = d, witness
    problems = []
    if fixed and fixed[0] <= 0:
        problems.append(("fixed difference", fixed))
    if low and high and low[0] >= high[0]:
        problems.append(("relative origin (lower, upper)", low, high))
    return problems


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    stock, _, roster, sink, _ = CHECK["PREP"]["PREP"]["survey"]()
    cases = CHECK["PREP"]["cases"]()
    for amount in (3, 4):
        records = BASE["records"](HERE / f"books-{amount}.json.gz")
        assert records.keys() == cases.keys()
        failures = []
        paid = 0
        for name, (home, cut) in cases.items():
            rec = records[name]
            assert rec["grants"] == {"9": [[0, 1]], str(home): [[len(cut), amount]]}
            assert bytes.fromhex(rec["books"][str(home)])[:len(cut)] == bytes(cut)
            pay, receive = CHECK["tickets"](rec, stock, roster, sink)
            paid += len(pay)
            conflict = margin(rec["books"], pay, receive)
            if conflict:
                failures.append((name, conflict))
        print(f"Dose {amount}: {len(records) - len(failures)}/{len(records)} ordered books "
              f"admit the frozen dates and fixed travel times. Verified {paid} paired tickets.")
        if failures:
            print("Failed cases:", [name for name, _ in failures])
            print("First receipt comparison excluding the calibration:", failures[0])


if __name__ == "__main__":
    main()
