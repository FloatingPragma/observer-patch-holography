"""Read 45's own front, returned mark and retained page at the specified ticket."""

import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def local_reading(at45):
    """This decoder uses no receipt time or issue time read from 66's book."""
    depart = at45["previousOwnMarkReturned"]
    returned = at45["at"]
    remote_send = at45["front"]
    page = at45["page"]
    return dict(
        ownRoundTrip=returned - depart,
        ownDeparture=depart,
        ownReceipt=returned,
        peerDeparture=remote_send,
        peerReceipt=page[1] if page and page[0] == 66 else None,
    )


def check():
    data = json.loads((HERE / "stamps.json").read_bytes())
    held = json.loads((HERE.parent / "shared" / "relay.json").read_bytes())
    checked = 0
    shadowed_acks = 0
    for mode, runs in held.items():
        for setting in (2, 11):
            reference = runs["arms"][setting]["nextProbe"]
            for extra in (0, 1, 2):
                key = f"{mode}/{setting}"
                versions = [
                    data[f"{v}/{key}"][str(extra)]
                    for v in ("baseline", "relocated", "page", "guard")
                ]
                assert len({v["allHomeRoute"] for v in versions}) == 1
                assert len({v["openingRoute"] for v in versions}) == 1
                for native in versions[1:]:
                    d = native["dates"]
                    assert (
                        d["66"]["direct"]
                        == d["66"]["front"]
                        == reference["credit"]
                        == 1911
                    )
                    assert d["66"]["at"] == reference["receipt"][1] == 1946
                    assert (
                        d["45"]["front"]
                        == d["45"]["direct"]
                        == d["45"]["writerCredit"]
                        == 1948 - extra
                    )
                    assert (
                        d["45"]["at"] == 1912
                        and d["45"]["previousOwnMarkReturned"] == 1911
                    )
                old, page, guard = [v["dates"] for v in versions[1:]]
                assert old["66"]["page"] != [66, 1946] and old["45"]["page"] != [
                    66,
                    1946,
                ]
                if mode != "disabled" and setting == 11:
                    assert page["66"]["page"] is None and page["45"]["page"] is None
                else:
                    assert page["66"]["page"] == [66, 1946]
                    assert page["45"]["page"] == (
                        [66, 1946] if mode != "disabled" and extra == 0 else [45, 1912]
                    )
                assert guard["66"]["page"] == guard["45"]["page"] == [66, 1946]
                assert guard["45"]["pageBeforeReceipt"] is None
                follow = guard["66"]["nextDirectReceipt"]
                assert follow["at"] == follow["acknowledgement"] == 1949
                assert (
                    follow["actualPageAt45"]
                    == follow["pageAt66"]
                    == follow["previouslyOfferedPage"]
                    == [66, 1946]
                )
                control = page["66"]["nextDirectReceipt"]
                if control["previouslyOfferedPage"] == [66, 1946] and control[
                    "actualPageAt45"
                ] == [45, 1912]:
                    assert control["acknowledgement"] == control["at"]
                    shadowed_acks += 1
                response = local_reading(guard["45"])
                assert response == dict(
                    ownRoundTrip=1,
                    ownDeparture=1911,
                    ownReceipt=1912,
                    peerDeparture=1948 - extra,
                    peerReceipt=1946,
                )
                checked += 1
    assert checked == 18 and shadowed_acks == 10
    print(
        "45 alone reads all four dates in 18 guarded exposures; sender/readers verified, including ten acknowledgments of offers shadowed by a local page."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check()
