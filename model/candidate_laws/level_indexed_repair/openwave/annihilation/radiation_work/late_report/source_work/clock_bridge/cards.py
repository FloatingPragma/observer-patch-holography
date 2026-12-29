"""Rebuild the clock and work replay from the six timed arrivals."""

from pathlib import Path
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "read.py"))


def deck():
    word = reader["verify"]()
    clock = runpy.run_path(str(HERE / "clock_query.py"))
    clock["verify"]()
    queried = reader["READER"]["load"](clock["PACK"])
    prompt = runpy.run_path(str(HERE / "prompt.py"))["check"]()

    probe = reader["READER"]["load"](reader["PACK"])
    sites, _, _, _, cuts = reader["source"]()
    crossings = dict((station, index) for index, station in cuts.items())
    first = crossings[0, 1933] - crossings[0, 1932]
    second = crossings[0, 1934] - crossings[0, 1933]

    def paid(stage):
        transfers = reader["bilateral"](probe["stages"][stage]["task"], sites)
        return ", ".join(
            str(sum(n for (sender, _, _), n in transfers.items() if sender == u))
            for u in (47, 13)
        )

    def value(label, result):
        return {"label": label, "value": result}

    prices = []
    for part in ("before", "received", "forwarded"):
        assay = probe["witnesses"][f"26/1966/{part}"][0]
        prices.append(sum(reader["bilateral"](assay["task"], sites).values()))
    return {
        "id": "clocked-work",
        "title": "Which work travelled on this clocked return?",
        "rows": ["OW-02", "OW-26"],
        "preparation": "On bounded Level 202, placement 1503/11, follow grant 36 through two consecutive returns to observer 0. Price its next payment at six matched arrivals on separate copies.",
        "scope": "This measures a moving work unit on the same history as two radar-clock intervals. Physical distances, an inertial mass and acceleration require independent measurements.",
        "frames": [
            {
                "label": "Price the work at the recorded crossing",
                "substrate": "One free surplus makes successive excursions from observer 0. The longer one includes the sequence 47 to 26 to 13 to 4.",
                "observer": "0 dates both returns. Each crossing station tries to pay its next neighbour before arrival, immediately after receipt, and after forwarding.",
                "clock": "0 counts credits 1932 to 1933, then 1933 to 1934. Station 26 dates its own incoming payment on credit 1966.",
                "reading": "Both excursions take one tick at 0. The ability to pay once moves through the intervening stations.",
                "values": [
                    value(
                        "Matched transfers in the two intervals", f"{first}, {second}"
                    ),
                    value(
                        "Payments available at 26 before / on / after arrival",
                        ", ".join(map(str, prices)),
                    ),
                ],
            },
            {
                "label": "Hold the traveller and substitute a payment",
                "substrate": "Leave the surplus at 47 and independently fund 13. The direct substitution pays the same task to 4.",
                "observer": "4 gets the same word on credit 1954 after the same 3,910 earlier journal words. Work assays at 47 and 13 distinguish the alternatives.",
                "clock": "47’s receipt is at credit 1908 and 13’s at 1974. The identification uses matched transfers on both clocks.",
                "reading": "The receiver's identical payment can accompany different locations of the original work.",
                "values": [
                    value("Task capacity at 47, 13 on ordinary arrival", paid("at-13")),
                    value(
                        "With original parked and 13 independently funded",
                        paid("at-47+local-13"),
                    ),
                    value("Word received by 4 in both trials", word),
                    value(
                        "47 mark delivered to 0 on its inquiry, travelling / parked",
                        ", ".join(
                            str(queried[m]["receivedAt0"][1])
                            for m in ("natural", "local")
                        ),
                    ),
                ],
            },
            {
                "label": "Ask for a prompt echo",
                "substrate": "On a matched copy supply two auxiliary units at 13. Give it three opportunities to pay immediately after 26 sends the original question.",
                "observer": "26 records the same incoming and returning tickets on credits 1966 and 1967 in the funded and ordinary experiments.",
                "clock": "13 receives on credit 1974. It answers on 1974 in the prompt arm and on 1976 in the free run.",
                "reading": "The caller's whole compact record through its answer agrees. Comparing 13’s clock exposes the delay. The physical propagation time still needs calibration.",
                "values": [
                    value(
                        "Replies with question / held / local replacement",
                        ", ".join(
                            str(prompt[k + "/2"]) for k in ("question", "held", "local")
                        ),
                    ),
                    value("Intervening responder receipts, prompt / ordinary", "0, 2"),
                ],
                "evidence": "PROMPT.md",
            },
        ],
    }


if __name__ == "__main__":
    raw = json.dumps(deck(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if sys.argv[1:] == ["--record"]:
        with path.open("x") as fp:
            fp.write(raw)
    assert path.read_text() == raw
    print("Three clock and work frames agree with the grant-36 records.")
