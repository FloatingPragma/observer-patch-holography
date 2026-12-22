"""Explicit full-register tests of sign frames, negative branches and product delivery."""
import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from .receiver import restriction

SWAP = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
PROJECTORS = [(np.eye(36) + sign*SWAP)/2 for sign in (1,-1)]


def sign_checks(setting):
    unlike = np.eye(36)[:, [6*a+b for a in range(3) for b in range(3,6)]]
    same_tags, exchanged = (np.kron(law.SECTORS[a],law.SECTORS[b]) for a,b in ((0,1),(1,0)))
    frame = []
    for sign, meter in zip((1,-1), PROJECTORS):
        stay = same_tags @ meter @ unlike
        move = exchanged @ meter @ unlike
        frame.append([np.linalg.norm(stay-unlike/2, ord=2),
                      np.linalg.norm(move-sign*SWAP@unlike/2, ord=2)])
    blank, rails, coin = restriction(setting)
    r,l = rails.T
    p = lambda k: np.outer(k, k.conj())
    bra_blank = p(blank)
    demux = np.kron(bra_blank+p(l), bra_blank+p(r)) @ PROJECTORS[0]
    gather = np.kron(np.eye(6), bra_blank) @ PROJECTORS[0]
    vacuum = np.kron(blank, blank)
    entry = np.column_stack((np.kron(r,blank),np.kron(l,blank)))
    split = np.column_stack((np.kron(blank,r),np.kron(l,blank)))
    # Unitary if the sign-based service is moved onto the same retained
    # specimens. For the minus sign both pure self comparison signs were +.
    active = sum(law.seam_kraus((0,1), 2**.5))
    moved = SWAP@unlike
    landed = np.kron(active,active)@moved
    sensor_overlap = abs(np.trace(moved.conj().T@landed))/9
    # Terminal opposite-tag position after a complete unread sign.
    ordered = unlike[:,0]
    unresolved_exchange = sum(np.linalg.norm(exchanged@meter@ordered)**2 for meter in PROJECTORS)
    return {"full_unknown_qutrit_wire_operator_residuals": frame,
            "targeted_local_demux_residual": np.linalg.norm(demux@entry-split/2),
            "targeted_local_gather_residual": np.linalg.norm(gather@split-entry/2),
            "both_vacuum_gates_residual": np.linalg.norm(gather@demux@vacuum-vacuum),
            "changed_same_stock_active_best_scalar_gate_fidelity": sensor_overlap**2,
            "unread_tag_single_visit_exchange": unresolved_exchange,
            "native_coin_unitarity_residual": np.linalg.norm(coin.conj().T@coin-np.eye(2))}
