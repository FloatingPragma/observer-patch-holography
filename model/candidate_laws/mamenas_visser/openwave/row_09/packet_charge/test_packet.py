import json

import numpy as np

from .__main__ import (ARMS, CHARTS, HERE, PHI, SHOTS, Service, detector,
                      echo, observed_charge, source, two_state_step)


def original_returns():
    return source.source_words(json.loads(source.PRIOR.read_bytes()))


def test_order_qubit_counts_from_actual_noncommuting_source_products():
    for chart in CHARTS:
        z = original_returns()[chart]
        menu, _ = detector.mode_menu(z,source.source.OMEGA,True)
        rate = detector.G/np.sqrt(len(menu)-1)
        step, _ = two_state_step(z,menu[259],rate)
        transfer = np.linalg.matrix_power(step,192*detector.MESH)
        donor_p = abs(transfer[1,0])**2
        service = Service(z,menu)
        for arm,(low,middle,removed) in ARMS.items():
            if removed:
                continue
            for sign in (1,-1):
                field = np.diag(np.exp(1j*sign*PHI*np.array([middle,low])))
                after, before = (field@transfer)[0,1],(transfer@field)[0,1]
                for y in (False,True):
                    factor = 1j if y else 1.
                    computed = echo(service,ARMS[arm],sign<0,y)
                    for pointer_sign, label in ((1,"+"),(-1,"-")):
                        by_paths = donor_p*abs(after+pointer_sign*factor*before)**2/4
                        np.testing.assert_allclose(computed["K1 K2 0 "+label],by_paths,rtol=0,atol=5e-11)


def test_raw_flux_records_conservation_and_packet_charge_counterexample():
    d=json.loads((HERE/"results.json").read_bytes())
    for chart in d["charts"].values():
        for lab in chart["labs"]:
            for arm,rec in lab["arms"].items():
                tables=rec["raw_order_banks"]
                for table in tables.values():
                    assert sum(table["draws"].values())==SHOTS
                if arm=="removed":
                    assert rec["computed_recapture_p"]==0
                    continue
                lo,hi=observed_charge(tables)["interval_99"]
                target=ARMS[arm][1]-ARMS[arm][0]
                assert lo < target < hi and (target==0)==(lo<0<hi)
        models=chart["single_packet_completions"]
        assert {(v["one_packet_charge"],v["one_packet_mass"]==0) for v in models.values()}=={
            (0,False),(0,True),(1,False),(1,True)}
        for m in models.values():
            assert max(m["residuals"].values())<2e-10
            assert np.isclose(m["packet_only_flux_Y_if_directly_coupled"],
                              np.sin(PHI*m["one_packet_charge"]))
            if m["one_packet_charge"]:
                assert m["charge_commutator_if_support_omitted"]>1e-5


def test_independent_moving_scale_bounds_the_entire_packet():
    receipt=json.loads((HERE/"results.json").read_bytes())
    prior=json.loads(source.PRIOR.read_bytes())
    for chart in CHARTS:
        for i,lab in enumerate(receipt["charts"][chart]["labs"]):
            standard=prior["runs"]["L12"]["meshes"]["64"]["labs"][i]["spectra"][2]["moving"][0]
            bounds=lab["mass_bound"]
            hi=bounds["calorimeter_energy"][1]
            assert np.isclose(bounds["mass_upper_MeV_c2_at_central_anchor"],
                              105.6583755*hi/standard["interval"][0],rtol=1e-10)
            assert .995 < bounds["energy_over_same_chart_charged_mass"]["middle"][0]
            assert bounds["energy_over_same_chart_charged_mass"]["lowest"][0]>200
            assert bounds["energy_over_same_chart_charged_mass"]["highest"][1]<.06
