"""Exercise the raw observer interface, including positive and unresolved comparisons."""

from copy import deepcopy
from fractions import Fraction as Q
import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.field_mass import audit, measure


def wide():
    return json.loads((measure.HERE/"guide.json").read_bytes())["charts"][1]


def test_archive_and_controls():
    audit.audit()
    saved = json.loads((measure.HERE/"readings.json").read_bytes())
    assert json.loads(json.dumps(measure.analyse(), default=str)) == saved


def test_positive_in_the_same_narrow_gap():
    chart = wide()
    # The six active faces have connections L-M-R-L and M-H-J-K.
    # Integrate each signed response before sending records to the detector.
    links = [(1, 2), (0, 2, 3), (0, 1), (1, 4), (3, 5), (4,)]
    a, b, mu = Q(1, 9), Q(1, 12), Q(1, 9)
    for arm in ("pilot", "forward"):
        rows = chart["traces"][arm]
        last = [Q(0)]*6
        now = [Q(v)-Q(u) for u, v in zip(rows[0]["outward"], rows[1]["outward"], strict=True)]+[0, 0]
        # Set the pilot source's pre-kick magnetic term to its initial value.
        if arm == "pilot":
            last[0] = now[0]
        for n in range(2, len(rows)):
            nxt = []
            for i, adj in enumerate(links):
                lap = sum(now[j]-now[i] for j in adj)
                nxt.append(2*now[i]-last[i]+a*lap-((6-len(adj))*b+mu)*now[i])
            last, now = now, nxt
            out = [Q(v)+x for v, x in zip(rows[n-1]["outward"], now[:4], strict=True)]
            rows[n] = {"n": n, "outward": list(map(str, out)), "peer": [str(-v) for v in out]}
    assert measure.four_receivers(chart) == (a, Q(4, 9), b, mu)


def test_indeterminate_and_damaged_copies():
    chart = wide()
    chart["traces"]["forward"] = chart["traces"]["blank"]
    with pytest.raises(ValueError, match="Unresolved"):
        measure.four_receivers(chart)
    chart = wide()
    chart["traces"]["forward"][6]["peer"][0] = "1"
    with pytest.raises(ValueError, match="Unpaired"):
        measure.four_receivers(chart)
    with pytest.raises(ValueError, match="Unresolved denominator"):
        measure.guide([wide(), wide()], Q(1))


def test_late_side_path_and_launch_sign():
    chart = wide()
    chart["traces"]["forward"] = deepcopy(chart["traces"]["reverse"])
    assert measure.four_receivers(chart) == (Q(1, 9), Q(4, 9), Q(1, 9), 0)
    row = chart["traces"]["forward"][5]
    row["outward"][3] = row["peer"][3] = "0"
    with pytest.raises(ValueError, match="appointment 6"):
        measure.four_receivers(chart)


def test_interior_geometry_and_resolution():
    from model.candidate_laws.reciprocal_seam.openwave.row_02.field_mass import interior

    interior.verify()
    arms = [a["records"] for a in interior.RAW["native"]["arms"]]
    assert interior.decode(arms, Q(1, 10**6))["mu"] == [-5.3335e-6, 5.3335e-6]
    with pytest.raises(ValueError, match="Unresolved denominator"):
        interior.decode([arms[0], arms[0], arms[2]])
    altered = deepcopy(arms)
    altered[2][7]["out"][0] = "4"
    altered[2][7]["peer"][0] = "-4"
    with pytest.raises(ValueError, match="Inconsistent return"):
        interior.decode(altered)
