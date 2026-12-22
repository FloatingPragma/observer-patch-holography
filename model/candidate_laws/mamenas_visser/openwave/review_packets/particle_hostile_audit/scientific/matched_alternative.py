"""Read-only matched source/guide compatibility audit; no fresh seeded draws."""
import json
import math
from model.candidate_laws.mamenas_visser.openwave.row_09.weak_inertia.__main__ import source
from model.candidate_laws.mamenas_visser.openwave.row_30.native_record.receiver import restriction
from model.experiments.mamenas_visser.defect_field import rest_gate


def run():
    reference_gap=source(math.sqrt(2))[1]['source_f_minus_e_gap']
    rows=[]
    settings=[('rest8',rest_gate(8)[0]),('rest16',rest_gate(16)[0]),('rest32',rest_gate(32)[0]),
              ('other_compatible_not_original_menu',1.3),('reference',math.sqrt(2))]
    for name,setting in settings:
        bank,summary=source(setting)
        restriction(setting)  # Its actual axial blank/rail/coin checks must pass.
        rows.append({'name':name,'contrast':setting,'gap':summary['source_f_minus_e_gap'],
                     'emission_probability':summary['emission_probability'],
                     'source_charge_marker_excess':summary['same_source_Coulomb_marker_excess'],
                     'source_probability_sum':float(bank.sum()),
                     'same_rod_equal_clock_curvature_ratio':math.tan(summary['source_f_minus_e_gap'])/math.tan(reference_gap)})
    return {'scope':'Exact source/guide matched-alternative calculation, no new categorical draws. The setting1.3 is admitted by the same source and axial guide interface; it is not represented as a member of the original preexisting task menu. This tests whether compatibility alone fixes the menu, not whether the existential light-product conclusion holds at every native setting.','rows':rows}


if __name__=='__main__':print(json.dumps(run(),indent=2))
