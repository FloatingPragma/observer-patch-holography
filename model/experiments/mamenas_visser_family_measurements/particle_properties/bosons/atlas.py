"""Summaries derived from the held receiver counts and the archived pole measurements."""
import numpy as np


def assemble(data):
    labs = data["labs"]
    err = data["mean_error"]
    n = data["shots"]
    def matter(label, out, before, quadrature=0):
        return np.mean([lab["routed"][label]["matter"]["matrix"][out][before]["mean"][quadrature] for lab in labs])
    def local(label):
        return np.mean([lab["native_angular"]["0"]["counts"][label] for lab in labs], axis=0) / n
    def pole(label):
        rows = [r["channels"][label] for r in data["archived_field_gaps"]["readers"]]
        hz = [r["routed_held_rest_rad_per_tick"][0] for r in rows]
        energy = [r["routed_held_rest_Z_scale_GeV"][0] for r in rows]
        if hz[0] == 0:
            return "Routed branch below 0.000108 rad/tick at rest, or 0.02094 GeV with the physical Z anchor. Native mass undetermined."
        if label == "Z":
            return f"Routed rest gap {hz[0]:.5f}/{hz[1]:.5f} rad/tick. The imposed Z standard is 91.1879 ± 0.0020 GeV."
        return f"Routed rest gap {hz[0]:.5f}/{hz[1]:.5f} rad/tick. The single-endpoint Z calibration gives {np.mean(energy):.3f} GeV."
    bounded = "Both helicity assignments have m = ±1 modulo 5 on the installed vector polarimeter. Reversing momentum reverses both signs."
    common_colour = "The supplied weak fields preserve the colour-reference slots. Native colour-singlet attachment is open."
    weak_remaining = "Measure charged-current conversion at the same pole on independently tagged native donor and daughter, together with its longitudinal member."
    glu_remaining = "Resolve a native current joining the real 3+5 split, then follow its non-Abelian vertex into a colour-singlet receiver."
    photon = local("photon_0")
    entries = {
        "photon": {
            "charge": f"The routed reference vertex gives ΔQ=0 and neutral/charged left-probe amplitudes {matter('photon+',0,0):+.4f}/{matter('photon+',1,1):+.4f} (±{err:.5f} per quadrature). The electromagnetic reference is supplied.",
            "spin": f"{bounded} The native local positive-circular seam tag distributes {100*photon[1]:.1f}% and {100*photon[3]:.1f}% into m=−1 and +1 about port 0, with remaining weight is axial.",
            "colour": common_colour,
            "mass": pole("photon+"),
            "remaining": "Identify the same native propagating transverse pole, emission/absorption and a charge reference that responds to its source."
        },
        "W": {
            "charge": "On a supplied weak doublet, the independently measured W+ and W− absorption matrices have only steps +1 and −1. Both vanish on the charged singlet.",
            "spin": bounded + " The previous field enrolled two polarizations. A separately added m=0 control carries the same transverse pole.",
            "colour": common_colour, "mass": "The two routed gaps agree at about 0.43828 rad/tick. Their size depends on the supplied mass form.",
            "remaining": weak_remaining, "components": []
        },
        "Z": {
            "charge": f"Reference current ΔQ=0. Routed signed amplitudes are {matter('Z',0,0):+.4f} on neutral-L, {matter('Z',1,1):+.4f} on charged-L and {matter('Z',2,2):+.4f} on charged-R, each ±{err:.5f}.",
            "spin": bounded + " Reattaching m=2 or m=0 to the same field leaves its pole and site probability unchanged.",
            "colour": common_colour, "mass": pole("Z"),
            "remaining": "Establish this neutral-current pattern on native matter and a native longitudinal polarization on the same standard."
        },
        "gluon": {
            "charge": "All eight routed absorption matrices give ΔQ=0 on the supplied electrically neutral reference triplet. Its common charge is an input.",
            "spin": bounded + " Native local two-triplet labels have different geometric angular content for the same colour name.",
            "colour": f"All eight traceless currents on the supplied triplet are independent (smallest singular value above {min(lab['colour_current_rank']['smallest_singular_lower'] for lab in labs):.3f}). The g1/g4 commutator is nonzero along g7. The native rotation retains a 3 and a 5.",
            "mass": pole("g1"), "remaining": glu_remaining, "components": []
        },
        "H": {
            "charge": "The native mismatch is invariant under simultaneous unitary rotations of both endpoints, including the supplied diagonal charge plate. This scalar effect and the gap-bearing Interval Echo packet are different preparations. Their shared electric-charge assignment remains open.",
            "spin": "The protected order +1 scalar returned the trivial representation of all 24 proper cubic rotations at rest on all 33,554,432 trials per lab. In motion it had m=0 under a quarter-turn about its momentum. A circular control had m=+1. The native mismatch itself is a rotation scalar.",
            "colour": "A common complex colour plate preserves the measured scalar mismatch. The group representation of the emitted gap-bearing excitation needs a colour-coupled source.",
            "mass": "Native M–V scalar records are constant or ring at 0.44962/0.44947 and 0.89930/0.89878 rad/tick at identical effort. These are local transitions without a native rest-mass determination. A separate supplied Interval Echo order +1 propagates at a rest frequency of 3.14308/3.14491 per chart time. Assigning 125.13 GeV calibrates that mode.",
            "remaining": "Measure one propagating radial scalar, its neutral charge and colour response, and its modulation of W and Z vertices on their same source and clock."
        }
    }
    for label, out, before, unit in (("W+", 0, 1, "+1"), ("W-", 1, 0, "−1")):
        entries["W"]["components"].append({
            "label": label, "charge": f"Reference doublet {unit} charge step with signed absorption {matter(label,out,before):.5f}.",
            "spin": "Attached ±1 modulo 5 with opposite momentum signs. A native massive spin triplet remains open.",
            "colour": common_colour, "mass": pole(label),
        })
    chosen = [(3,4,0,"real r↔g"), (3,4,1,"imaginary r↔g"), (3,3,0,"opposed r/g diagonal"),
              (3,5,0,"real r↔b"), (3,5,1,"imaginary r↔b"), (4,5,0,"real g↔b"),
              (4,5,1,"imaginary g↔b"), (5,5,0,"r/g versus b diagonal")]
    for i, (out, before, quadrature, channel) in enumerate(chosen, 1):
        label = f"g{i}"
        f = local(f"{label}_0")
        fraction = f[0] + f[4]
        space = "antisymmetric 3" if i in (2, 5, 7) else "symmetric traceless 5"
        entries["gluon"]["components"].append({
            "label": label, "charge": "ΔQ=0 in the supplied equally charged colour triplet.",
            "spin": f"Native local tag measured {100*fraction:.2f}% in |m|=2 about port 0. The separately attached transverse field gave ±1 modulo 5.",
            "colour": f"Supplied triplet {channel} with representative signed quadrature {matter(label,out,before,quadrature):+.4f}. Native proper-rotation filter returned the {space} on every trial.",
            "mass": pole(label),
        })
    return entries
