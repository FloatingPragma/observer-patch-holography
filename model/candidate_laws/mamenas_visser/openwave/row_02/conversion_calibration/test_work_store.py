import numpy as np

from .work_store import SHOTS, acquire


def test_joint_work_records_and_reference_load():
    for station in acquire()["stations"]:
        cal = station["calibration"]
        for name, rate in (("optical", 0.5), ("0_to_1", 0.25), ("1_to_2", 0.25)):
            low, high = cal[name]["interval"]
            assert low < rate < high
        load = np.array(cal["known_load"]["counts_by_photons_and_store_after"])
        assert load[0, 2] + load[1, 0] == SHOTS and 0 < load[0, 2] < SHOTS
        assert set(station["ports"]) == {1, 2, 4, 10}
        for port in station["ports"].values():
            for mode, rows in port["records"].items():
                assert sum(r["count"] for r in rows) == SHOTS
                active = mode in ("one_rung", "two_rungs")
                assert {r["photons"] for r in rows} == ({0, 1} if active else {0})
                for r in rows:
                    assert r["material"] + r["photons"] == 1
                    assert r["before"] - r["after"] == r["photons"] * (2 if mode == "two_rungs" else 1)
