"""Make either local polarity depend on the launching observer's next paid issue."""

from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
A = runpy.run_path(str(HERE / "acquire.py"))
S, R, M, lab = (A[k] for k in ("S", "RING", "RIM", "lab"))

# The two routes end at vacant gates adjacent to the two ends of the field contact.
PATHS = {
    0: [
        [
            32670725,
            32676866,
            32676871,
            32676868,
            32674307,
            32674310,
            32674309,
            33360898,
            33360903,
            33360896,
        ],
        [32670723, 33358340, 33358343, 33358338, 33363973],
    ],
    3: [
        [
            33360900,
            33363971,
            33363974,
            33363973,
            33358338,
            33358343,
            33358340,
            32670723,
            32670726,
            32670721,
        ],
        [33360898, 32674309, 32674310, 32674307, 32676868],
    ],
}


def exposure(mesh, ids, i, mode, arm, roster):
    a, mid, tip = R[i : i + 3]
    switch, outer = M[i], M[i + 2]
    incoming, outgoing = PATHS[i]
    routes = [outgoing, incoming]  # order of the switch's two exterior doors
    assert set(incoming).isdisjoint(outgoing)
    assert set(incoming + outgoing).isdisjoint({a, mid, tip, outer, switch})
    aims = {
        a: switch if arm == "marker_only" else mid,
        mid: tip,
        tip: outer,
        outer: tip,
        switch: outgoing[0],
    }
    for path, end in ((incoming, tip), (outgoing, outer)):
        for u, v in zip(path, path[1:] + [end]):
            aims[u] = v
    initial = {a, mid, switch, *incoming[:-1], *outgoing[:-1]}
    bank = A["cold"](mesh, ids, initial, aims)
    sites = sorted(set(A["SITES"]) | set(incoming + outgoing) | {switch})
    names = {j: u for u, j in ids.items()}
    for u in sites:
        layout = (
            S.chart(u),
            tuple(names[int(j)] for j in mesh.priority[ids[u]] if j >= 0),
        )
        assert roster.setdefault(u, layout) == layout
    # A three-door price needs three payable neighbors; route receipts can also
    # traverse a station with a draining side. Retain its two-ended tickets.
    sites = [u for u in sites if not any(S.drain(v // 2) for v in S.chart(u))]
    assert set(A["SITES"]) | {incoming[-1], outgoing[-1], switch} <= set(sites)
    events = []

    def step(grants=(), payer=None, check=False):
        nonlocal bank
        bank = A["fund"](bank, ids, grants)
        before = lab["counts"](bank)
        code = None if payer is None else int(lab["mounted"](bank, [ids[payer]]))
        assert code in (None, 8) if check else code in (None, 0)
        frame = lab["delta"](bank, before)
        events.append(dict(grants=list(grants), payer=payer, status=code, books=frame))

    profile = {}

    def survey(name):
        profile[name] = dict(
            at=len(events), prices=A["panel"](bank, ids, sites, roster)
        )

    if arm != "marker_only":
        step([a], a)  # science launch
    if arm == "no_marker":
        step(payer=a, check=True)
        step(payer=switch, check=True)
        gate, end = (incoming[-1], tip) if mode == "+" else (outgoing[-1], outer)
        step([gate], gate, check=True)
        step([end], end, check=True)
        survey("blocked")
        return dict(events=events, panels=profile, flight=[])
    step([a], a)  # second issue for a science launch
    for j, path in enumerate(routes):
        step([switch] if j else [], switch)
        for u in path[:-1]:
            step(payer=u)
    survey("gates")
    if mode == "off":
        step([tip, outer])  # two grants with no oriented ticket
    else:
        gate, end = (incoming[-1], tip) if mode == "+" else (outgoing[-1], outer)
        step([gate], gate)
        survey("before_field")
        step([end], end)
    survey("prepared")
    flight = []
    for _ in range(2):
        flight.append(
            dict(
                books=A["next_free"](bank), prices=A["panel"](bank, ids, sites, roster)
            )
        )
    return dict(events=events, panels=profile, flight=flight)


def run(width):
    sites = set(A["SITES"]).union(
        *(set(p) for routes in PATHS.values() for p in routes)
    )
    mesh, ids = A["geometry"](width, sites)
    cases, roster = {}, {}
    for i in (0, 3):
        for mode in ("off", "+", "-"):
            for arm in (
                "science",
                "marker_only",
                *(("no_marker",) if mode != "off" else ()),
            ):
                cases[f"{i}/{mode}/{arm}"] = exposure(mesh, ids, i, mode, arm, roster)
    return dict(
        ring=R, rim=M, faces=A["FACES"], paths=PATHS, roster=roster, cases=cases
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = run(3)
    assert data == run(6)
    A["archive"](HERE / "triggered.json.gz", data)
    print(
        "16 marked-launch, field-only and missing-trigger runs agree on both collars."
    )
