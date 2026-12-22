import numpy as np

from .__main__ import actual_source,contact_audit,propagation,enroll,configuration_propagation,CONFIGS


def test_actual_sources_have_same_marker_but_distinct_material():
    from model.candidate_laws.mamenas_visser import candidate as law
    emitted=actual_source('emitted')[2];host=actual_source('host')[2]
    assert abs(np.trace(emitted@host))<1e-12
    assert abs(law.probability(emitted,law.SECTORS[1]))<1e-12
    assert abs(law.probability(host,law.SECTORS[1]))<1e-12
    assert abs(law.probability(actual_source('standard')[2],law.SECTORS[1])-1)<1e-12


def test_native_contact_current_block_identity():
    audit=contact_audit()
    assert float(audit['all_tag_block_effect_residual'])<3e-12


def test_retained_current_differs_from_ordinary_delivery():
    p,_=propagation();ordinary,_=propagation(False)
    assert np.max(abs(p-ordinary))>.8
    assert abs(p.sum()-1)<2e-12


def test_source_refusals_survive_field_enrollment():
    for arm in ('emitted','host','standard'):
        p=enroll([.25,.75],arm)
        assert abs(p.sum()-1)<2e-12
        assert np.all(p>=-1e-14)


def test_actual_cooled_donor_stays_in_the_field_and_cancels_in_excess():
    emitted,_=configuration_propagation('emitted')
    host,_=configuration_propagation('host')
    standard,_=configuration_propagation('standard')
    assert np.max(abs(emitted-host))<1e-13
    assert abs(sum(len(c)*p for c,p in zip(CONFIGS,host))-2)<1e-12
    assert abs(sum(len(c)*p for c,p in zip(CONFIGS,standard))-1)<1e-12
    unit,_=propagation()
    difference=np.array([sum((v in c)*(p-q) for c,p,q in zip(CONFIGS,host,standard)) for v in range(12)])
    assert np.max(abs(difference-unit))<1e-12
