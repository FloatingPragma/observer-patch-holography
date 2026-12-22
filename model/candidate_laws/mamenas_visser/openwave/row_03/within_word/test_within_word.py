import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_03.within_word import __main__ as meter


def test_joint_condition_and_booked_aliases_in_a_different_frame():
    rng = np.random.default_rng(73)
    frame = np.linalg.qr(rng.normal(size=(3,3)) + 1j*rng.normal(size=(3,3)))[0]
    turn = np.linalg.qr(rng.normal(size=(3,3)))[0]
    a = np.array([.5,1j,-.7j]); a /= np.linalg.norm(a)
    raw = frame @ a
    for k in (1,21,42,84):
        plain = meter.paired_law(raw,frame,turn,k,84,(0,0),1)
        alias = meter.paired_law(raw,frame,turn,k,84,(0,84),1)
        np.testing.assert_allclose(plain,alias,atol=1e-12)
        rows = [meter.paired_law(raw,frame,turn,k,84,(0,1),q) for q in (1,1j)]
        signed = [v[0]-v[1] for v in rows]
        z = signed[0] + 1j*signed[1]
        expected = 2*np.conj(a[2])*a[0]*abs(a)**2
        expected[:2] *= np.exp(-2j*np.pi*k/84)
        np.testing.assert_allclose(z,expected,atol=1e-12)


def test_prefix_follows_actual_touched_offers():
    tape = [(0,1,(0,1),1),(7,1,(7,1),-1),(1,0,(1,0),-1)]
    frames = meter.prefix_turns(tape, 0,1,.5)
    np.testing.assert_allclose(frames[0], np.eye(3))
    np.testing.assert_allclose(frames[2], np.eye(3))
    np.testing.assert_allclose(frames[-1], meter.rest.turn((1,0),.5,1))

