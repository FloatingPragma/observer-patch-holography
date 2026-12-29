# Can observers weigh both participants from two outgoing directions?

**Four pairs of directions can establish that one participant has zero mass and weigh a resting target relative to the incident energy. The observers need neither a calorimeter nor a label identifying which exit was the target.** This is a finite implication for isolated elastic encounters in one inertial frame. At the Level 202 target that gave the signed work reading, a new two-exit comparison rules out assigning the first contacts those momentum directions, for every choice of chart. [Native experiment](#what-32676884-and-its-three-neighbours-measured) · [Exact four-event control](bearings.py)

The [joint clock, distance and recoil measurement](recoil_ruler/README.md) follows a marked signal through U in all six spoke-to-spoke directions and gives a two-shot mass-ratio test for independently labeled coasts.

## The two tracks after a free collision

[A second pulse at C](target_at_c/README.md) reads occupancy in both the struck-target and copying controls. A listener beside the original target distinguishes them by a fresh paid response.

With two different targets and the same beam, the observers can also recover a common unknown transverse scale and test zero projectile mass together. [Two-target comparison and finite-error bound](TWO_TARGETS.md)

Prepare a common incident momentum magnitude \(p>0\), projectile mass \(\mu\ge0\), and target mass \(M>0\) at rest. Work in units \(c=1\). Both bodies retain their masses. Measure two freely coasting tracks from the same vertex in a calibrated spatial frame. Use events with both tracks strictly forward and on opposite sides of the beam in its plane. Check angular acceptance, losses, deflections and momentum absorbed by the supports. Control target motion, beam spread and class selection across events. The event may turn through a different azimuth each time. [Relativistic kinematics](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf)

Momentum conservation determines both outgoing vectors in units of \(p\) from their directions. If their unsigned angles to the beam are \(\alpha,\beta\), their longitudinal fractions \(t,1-t\) and common transverse magnitude \(Y\) satisfy \(t\tan\alpha=(1-t)\tan\beta=Y\). The observers obtain \(Y\) and the unordered pair \(\{t,1-t\}\). No energy, speed, or particle label enters that calculation.

For the true target fraction \(t\), conservation of four-momentum gives its energy gain \(K=p^2t/(E+M)\), where \(E=\sqrt{\mu^2+p^2}\). Indeed the momentum transfer has invariant square \(-2MK\) from the target and \(2(EK-p^2t)\) from the projectile. The target mass shell then gives
\[
Y^2=Ht-Ft^2,\qquad H=\frac{2M}{E+M},\quad F=1-\frac{p^2}{(E+M)^2}.
\]
Consequently \(E/M=(2-H)/H\) and \(\mu^2/M^2=((2-H)^2-4(1-F))/H^2\). A massless result still needs transverse electromagnetic and number readings to identify a photon, and the target needs an independent charged-lepton and spin assignment. An energy standard sets the absolute mass unit.

**Why four unlabeled pairs suffice.** Enroll four *distinct unordered* longitudinal pairs. A rival curve \(h t-f t^2\) must match the true curve at either the true share or its complement for each event. Two direct matches at distinct positive shares fix \(h=H,f=F\). Otherwise at least three matches use the complement. The difference of the true curve and \(h(1-t)-f(1-t)^2\) is quadratic, so it then vanishes identically. Its constant, quadratic and linear coefficients give \(h=f=F=H\). This settles the parameters even for equal masses, where exchanging the exits can remain unobservable. [Finite proof](Prongs.lean)

Three genuinely distinct direction pairs can agree for a massless projectile at \(E/M=3\) and a massive one at \(E/M=2,\ \mu^2/M^2=7/4\). The exact examples use true target shares \(2/5,2/3,8/15\). At the fourth, \(t=1/4\), the massless preparation predicts \(Y^2=25/256\); the massive alternative requires \(23/192\) or \(5/64\) depending on the assignment. At finite resolution keep all assignments and parameter intervals consistent with the angular errors. A mass interval containing zero supplies an upper bound. Repeating four measurements on an unresolved mixture need not yield a common curve.

## What 32676884 and its three neighbours measured

At U=32676884, retain two units originally captured from F=32676979. Obtain the three next doors by capturing two, three or four such units and making zero, one or two real advance payments. Each preparation prices at one immediate task; an 85-station challenge reads the door. With no further grant to U, one of its three neighbours pays it once. U then pays **two distinct neighbours on that receipt credit**, and its next attempt is refused. At least one of the two payments has to carry an original unit under any assignment of the three available units. Reducing the retained cohort to one gives one outgoing payment. Parking the probe gives one or zero respectively. All 24 branches per priority agree on both physical collars. [Preparation](PLAN.md) · [Paid journals](books.json.gz) · [Independent reader](read.py)

In three of the two-exit cases the probe came from door \(i\), one payment returned to \(i\), and the other reached the next door \(i+1\) cyclically. Suppose each contact has a fixed outward unit direction \(n_i\) and traversal reverses its direction. At a resting target, isolated momentum conservation with positive magnitudes would require \((p+r)n_i+s n_{i+1}=0\). Thus each consecutive pair would have to be opposite, which is impossible on three doors. This test allows arbitrary masses, unequal momenta and an arbitrary angle between contacts.

**Size of the discrepancy.** Since \(|n_0+n_1+n_2|^2\ge0\), one consecutive dot product is at least \(-1/2\). In that case, putting \(a=p+r\), the squared momentum discrepancy is at least \(a^2+s^2-as\ge(a+s)^2/4\). At least one preparation therefore needs an unaccounted momentum of at least **half the sum of the three momentum magnitudes** under this assignment. Direction errors bounded by \(\delta\) in unit-vector norm reduce the fractional lower bound by at most \(\delta\). This is a bound on an attempted interpretation, not a measured guide force. A single pair by itself can describe an ordinary backscatter, and the parked controls show that U can pay one exit without a probe. The next comparison needs track directions on released coasts beyond the apparatus.

Run `python3 -IBS read.py`, `python3 -IBS bearings.py` and `python3 -IB acquire.py` here. From the repository’s `Lean/` directory run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/particle_identification/joint/prong_bearings/Prongs.lean`.
