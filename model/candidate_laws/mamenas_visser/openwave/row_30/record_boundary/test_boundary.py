from pathlib import Path
import json


def test_original_disposition_and_held_blank_component():
    record=json.loads(Path(__file__).with_name("results.json").read_bytes())
    largest=record["boards"][-1]
    assert largest["one_sided_boundary_gates"]==6
    assert largest["ports_with_a_possible_material_or_incident_notice"]==54
    assert largest["owners_with_a_possible_material_or_incident_notice"]==9
    assert largest["gates_with_two_always_blank_endpoints"]==9951
    for lab in record["labs"]:
        for row in lab["settings"]:
            assert sum(row["counts"])==record["shots_per_bank"]
            if row["preparation"]=="matched blank":
                assert row["counts"][-1]==0
            elif row["cells"]==320:
                assert row["counts"][-1]>100000
                assert row["negative_interval_99"][0] <= row["probabilities"][-1] <= row["negative_interval_99"][1]
