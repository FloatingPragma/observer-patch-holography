"""Build the observer replay only after decoding all of the bills and tickets."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def frame(label, substrate, observer, clock, reading, **values):
    return dict(label=label, substrate=substrate, observer=observer, clock=clock,
                reading=reading, values=[{"label": k.replace("_", " "), "value": str(v)}
                                        for k, v in values.items()], evidence="README.md")


def build():
    counts = run_path(str(HERE / "read.py"))["check"]()
    b = counts["bills"]
    cuts = ("arrival", "out", "return")
    close = {cut: (xp, yp) for cut, xp, yp, _ in counts["rows"]}
    savings = close["return"]
    return dict(id="two-shop-packet", title="What does the same delivery cost after a return?",
                rows=["OW-01"],
                preparation="One grant brings a prepared packet to X. It pays Y, which pays X back. Buyers on separate copies can test each stage without disturbing the original flight.",
                scope="Local paid work, tested against two proposed integer readings. Identifying an electric charge in electron units requires a separate calibration.",
                frames=[
                    frame("Price two deliveries on one copy",
                          "Give Y a grant for its next job. X can spend anything that reaches it. Buy two deliveries from X to its exterior neighbour, paying only when X refuses a job.",
                          "On the positive packet the buyer pays four grants at each of the three cuts. The two negative packet preparations have the same bills.",
                          "The cuts are X and Y's receipt counts (1,0), (1,1) and (2,1).",
                          "The combined purchase saves one grant throughout the exchange.",
                          Blank=b["ready"][0], Three_bills=" / ".join(str(b[t][0]) for t in cuts),
                          Joint_purchases=counts["joint"]),
                    frame("See where the saving is held",
                          "On separate copies buy X's first delivery to the exterior and see whether Y's first paid job reaches X.",
                          "After the real return, X saves two grants. The buyer loses the receipt from Y, giving the same one-grant total. Asking for delivery to Y changes the combined bill.",
                          "The changed contract is tested at the same three receipt cuts in the original flight.",
                          "The exterior purchase realizes one proposed integer assignment on the positive flight. The destination matters.",
                          X_saving=savings[0], Y_receipt_change=savings[1],
                          Bills_for_the_other_destination=" / ".join(str(b[t][1]) for t in cuts)),
                    frame("Match every holding and change the payer",
                          "From the middle cut give one grant directly to X, or give it to Y and let Y pay X once. The holdings at all stations agree afterward.",
                          "Every named X job has the same price on the two copies. Y can pay X immediately on the direct copy and needs two grants on the genuine return copy.",
                          "X can also distinguish its second receipt from the directly funded copy on its own clock.",
                          "The exterior bill detects the used Y door even with matched funding and holdings. The probe measures a work response.",
                          Y_to_X_direct=b["substitute"][2], Y_to_X_after_return=b["supported"][2],
                          Joint_bills=f"{b['substitute'][0]} / {b['supported'][0]}")])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Enable assertions. --write refreshes the replay.")
    out = json.dumps(build(), indent=2, ensure_ascii=False) + "\n"
    file = HERE / "replay.json"
    if sys.argv[1:]:
        file.write_text(out)
    assert file.read_text() == out
    print("All three price-comparison frames match the receipt reader.")
