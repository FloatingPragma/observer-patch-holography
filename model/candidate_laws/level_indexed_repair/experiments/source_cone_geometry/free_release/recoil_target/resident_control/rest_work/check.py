"""Read the registered C-to-Z job, its two local dates, and the replacement-price controls."""

import gzip
import json
from pathlib import Path

here = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def contacts(words, rosters, home):
    observed = []
    for w in bytes.fromhex(words.get(str(home), "")):
        op = w & 7
        assert op < 6
        inbound = op >= 3
        observed.append((inbound, rosters[str(home)][inbound][op % 3], w >> 3))
    return observed


def main():
    data = load(here / "books.json.gz")
    source = load(here.parent / "books.json.gz")["rows"]
    rig = load(here.parents[1] / "books.json.gz")
    assert set(data) == {
        f"{w}/{s}/{k}" for w in (3, 4) for s in (-1, 1) for k in (1, 2)
    }
    for group, trial in data.items():
        width, sense, at_a = group.split("/")
        panel = rig[width]
        j, _, b, c, _, f, z = panel["sites"]
        rosters = panel["rosters"]
        tag = 3 - int(at_a)
        assert set(trial) == {"0/0", "0/1", "0/1/joint", "1/0", "1/1"}
        for key, case in trial.items():
            occupied, bid = map(int, key.split("/")[:2])
            ref = "capture" if occupied else "direct"
            previous, _ = source[f"{width}/{sense}/{at_a}/{b}/{ref}"]
            assert all(
                case["source"][k] == previous[k]
                for k in ("fullBookSHA256", "books", "reports")
            )
            here_before = case["source"]["reports"][str(b)]
            assert here_before["credit"] == occupied
            assert here_before["copies"][tag - 1] == ([b, 1] if occupied else None)
            # Enrol the first C issue and the first new Z receipt after the final C grant.
            c_book = contacts(case["job"], rosters, c)
            z_book = contacts(case["job"], rosters, z)
            success = bool(
                c_book
                and z_book
                and c_book[0][0:2] == (False, z)
                and z_book[0] == (True, c, c_book[0][2])
            )
            assert success == case["hit"] == (bid + occupied == 1)
            assert case["cost"] == bid + 2 and case["loss"] == int(bid + occupied == 2)
            if success:
                # The probe and the late F deposit can arrive in the same local book.
                top = contacts(case["bid"], rosters, b)
                probe = contacts(case["probe"], rosters, b)
                original = [] if occupied else [(True, f, tag)]
                assert top + probe == original + [(True, j, 4), (False, j, 12 + tag)]
                assert contacts(case["probe"], rosters, j) == [
                    (False, b, 4),
                    (True, b, 12 + tag),
                    (False, c, 12 + tag),
                ]
                assert c_book[0][2] == 12 + tag
            elif not occupied:
                assert not case["job"] and contacts(case["probe"], rosters, b) == [
                    (True, j, 4)
                ]
        early, late, joint = [trial[k] for k in ("1/0", "0/1", "0/1/joint")]
        for k in ("J", "B", "C", "Z", "full", "job"):
            assert early[k] == late[k] == joint[k]
        assert early["probe"] == late["probe"]
        assert contacts(joint["probe"], rosters, b)[:2] == [
            (True, f, tag),
            (True, j, 4),
        ]
        # The excessive input mimics these terminal clock counts, but misses the enrolled job.
        assert all(early[k] == trial["1/1"][k] for k in ("B", "C", "Z"))
        assert early["full"] != trial["1/1"]["full"]
    print(
        "Eight matched groups. Z confirms the same task for total cost 2 with captured B, 3 with blank B."
    )
    print(
        "Separate and joint replacement match all winning books. An excessive bid misses the job in every group."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
