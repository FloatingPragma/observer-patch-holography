"""Score the native tickets and disposable price challenges against both chart ranks."""

from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PROFILE = runpy.run_path(str(HERE / "profile.py"))
SMALL = runpy.run_path(str(HERE.parent / "small_charge/read.py"))


def main():
    names, rows, q, coefficients = PROFILE["study"]()
    count = PROFILE["path_counts"](rows, coefficients)
    assert (count[3], count[4], count[5]) == (144, 16, 0)
    data = SMALL["FIELD"]["load"](HERE / "books.json.gz")
    answers = []
    assert len(data["runs"]) == 2
    for priority, group in enumerate(data["runs"]):
        roster = {
            str(u): [
                doors,
                sorted((v for v in doors if v in rows), reverse=bool(priority)),
            ]
            for u, doors in rows.items()
        }
        outcomes = {}
        assert len(group) == 6
        for guide in PROFILE["GUIDES"]:
            sign, prefix = q[guide[0]], None
            for setting in (-1, 0, 1):
                row = group[f"{sign}/{setting}"]
                # The shared assay indexes its local chart by home. Check the
                # register-specific coefficient at every priced door and payee.
                sites = {int(k) for k in row["base"]}
                local = {}
                collar = sites | {v for i in sites for v in rows[i]}
                assert len(sites) == 15 and len(collar) == 27
                for u in collar:
                    assert u in q and not PROFILE["LEVELS"]["drains"](
                        202, 2 * names[u // 2]
                    )
                    assert local.setdefault(u // 2, q[u]) == q[u]
                path, together = SMALL["chosen"](
                    row, list(guide), setting, roster, local
                )
                assert path[:5] == list(guide)
                if prefix is None:
                    prefix = row["frames"][:4]
                assert prefix == row["frames"][:4]
                assert together == (5 if setting == sign else 4)
                if setting == sign:
                    assert path[5] == guide[-2]
                outcomes[sign, setting] = (path, together)
        for setting in (-1, 0, 1):
            positive = outcomes[1, setting][0]
            negative = outcomes[-1, -setting][0]
            assert [u ^ 1 for u in positive] == negative
        answers.append(outcomes)
    assert answers[0] == answers[1]
    print(
        f"{len(names)} frozen homes. One-lane ranks 3182/3213 bounded and 3214/3214 with physical exterior."
    )
    print(
        "Admissible four-contact paths (up to reversal, either meter orientation):",
        count[4],
    )
    print("Admissible simple five-contact paths:", count[5])
    for (sign, setting), (path, together) in answers[0].items():
        print(
            f"Initial {sign:+}, terminal {setting:+}: {together} co-moving payments; path {path}"
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for a verified replay.")
    main()
