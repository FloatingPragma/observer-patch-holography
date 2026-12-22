# Can the moving clocks pay for a measured field change?

**On this experiment they cannot.** At one orientation the two
travellers change their clock readings in opposite directions.
At another orientation the clocks keep their energies throughout
the transfer. Reversing the field changes the work in both cases.

In the strongest comparison, 96 pairs of settled spheres have
identical **active signs, appointments and load transfers** at
all 20 homes. The work differs across the entire second write.
The analogue meters distinguish the preparations. An energy
account using those meters or a physical apparatus is open.

[Paired records and finite implication](MEMORY.md) ·
[Phase experiment and replication](PHASE.md) ·
[Clock and work calculations in Lean](Recoil.lean)

## 1 · A controlled source

Keep [Unison Knot](../law.py) fixed. Use the 202612593 opening.
The two hands meeting at 6–15 end up at 12 and 3. At the second
2–3 contact, the traveller bound for 3 exchanges with the
one from 8, which continues to 9. The lower home reports gain
zero on write one and +1 on write two. Each origin counts
$\pi/(6\ln3)$ per active write. The comparison is available to
observer 0 on receiving the completed journals.

The laboratory sets one opening contrast on a loop sharing
the crossing. A turn of angle $-z$ along the loop can be
prepared using port 1 on 3–4 or port 5 on 0–4. All other
opening comparisons are full turns. Biasing some first
closing errors holds the path fixed. The [plan](PLAN.md)
specifies the settings and earlier route checks. The
[paired comparison](MEMORY_PLAN.md) includes one additional
appointment adjustment. This is a deliberately controlled
test on a selected path. It gives no frequency of the
response under ordinary openings.

In the [field action](../../unison_loom/ACTION.md), each
five-edge loop contributes a factor $6/5$. At the crossing
the first loop therefore contributes $(6/5)(-\sin z)iH_p$
to the gradient. The other loop contributes zero. The
negative kick of step $1/3$ gives the central level
$e=(2/5)\sin z$. The transfer carries the two columns
through $U=\exp(i e H_p/3)$ in one direction and its adjoint
in the other. The [reader](read.py) checks this calculation
independently on the delivered contacts and turns.

## 2a · Read the generators on both paths

The [clock generator](../../unison_spindle/law.py) has value
zero on the axial component along port 1, one on its two
transverse directions and $(3+\sqrt5)/2$ on the doublet.
The doublet weight stays one half on both hands before the
read. A sharp axial projector therefore measures the only
population needed for their mean clock energy. If its plus
probability is $a$, the mean in units of an unknown common
scale is

$$
\frac12-a+\frac{3+\sqrt5}{4}.
$$

These readings are separate from the phase experiment.
The laboratory bisects the detector uniforms in 17 complete
settlements per setting. The signs at 3 and 9 come before
the partner read at 12. All trials contribute. This calibration
needs access to draws unavailable to a passive observer.
A single hand delivers one sign.

| Port | Incident level | Plus at 3 | Plus at 9 |
|---|---:|---:|---:|
| 1 | 0, ±0.2 or ±0.4 | 0.138191 to 0.138199 | 0.138191 to 0.138199 |
| 5 | −0.4 | 0.138977 to 0.138985 | 0.137947 to 0.137955 |
| 5 | −0.2 | 0.138519 to 0.138527 | 0.138000 to 0.138009 |
| 5 | +0.2 | 0.138000 to 0.138009 | 0.138519 to 0.138527 |
| 5 | +0.4 | 0.137947 to 0.137955 | 0.138977 to 0.138985 |

Both incoming triplet columns are the same after two free turns.
Write T for that unit column and n for the clock axis. The
probabilities are $|\langle n,UT\rangle|^2/2$ and
$|\langle n,U^\dagger T\rangle|^2/2$. Reversing the drive
exchanges them. At port 1 the rotation preserves the axial
projection. Port 5 mixes it with the other triplet directions,
including directions outside the [earlier four-mode test](../PAYMENT.md).

## 2b · The sum and the measured cost

With allowance $10^{-9}$ on each probability the half difference
of the **sum** on reversal lies within ±0.000007632 at both
ports. At full drive on port 5 the individual half difference
at 3 lies between −0.000519 and −0.000511. An allowance of
0.001 instead obscures that individual change. The [results](read.json)
give all brackets.

The [independent field measurements](PHASE.md) resolve a positive
work contrast on reversal. In the ideal calculation the net clock
energy loss is even in the drive at **every** common energy scale.
At full drive it is zero at port 1 and 0.00053623 times that scale
at port 5, for either polarity. No scale turns these equal amounts
into the required signed difference. The mathematical conclusion
uses reciprocity and the calibrated equal input columns. Finite
brackets alone cannot reject unbounded scale factors.

The axial measurement commutes with the clock generator, so its
nonselective projection preserves mean clock energy. Reset to the
balanced initial hand restores the incoming mean. The detector,
preparation and storage devices could exchange energy independently.
Nothing here measures their energy or establishes gravitational
redshift. The missing comparison for a gravity source is an
independent change in a calibrated energy account on the same
events, including reset.

## Reproduction

From the repository root run each module under
**model.candidate_laws.unison_knot.recoil**. The three readers
use saved deliveries. The corresponding acquisition modules
take the local Collider checkout path as their sole argument
and check existing receipts on a repeat.

| Full settlements | Acquisition | Reports | Recorded data |
|---|---|---|---|
| 1,753 | [acquire](acquire.py) | [read](read.py) · [results](read.json) | [Deliveries](deliveries.npz) · [receipts](receipts.json.gz) |
| 880 | [repeat](repeat.py) | [audit](audit.py) · [results](audit.json) | [Deliveries](repeat.npz) · [receipts](repeat_receipts.json.gz) |
| 384 | [paired](paired.py) | [memory](memory.py) · [results](memory.json) | [Deliveries](matched.npz) · [receipts](matched_receipts.json.gz) |

All 3,017 runs start at initialization and settle after two active
writes. Every write uses the registered Collider service.
A second legal order must reproduce the full digest. Every run
requires all twenty sealed deliveries to agree on the active
record. The comparisons use those records. Neither order is a
physical clock. This checks two legal orders on these trials.

~~~sh
python -B -m model.candidate_laws.unison_knot.recoil.read
python -B -m model.candidate_laws.unison_knot.recoil.audit
python -B -m model.candidate_laws.unison_knot.recoil.memory
python -B -m pytest -q --noconftest -o consider_namespace_packages=true model/candidate_laws/unison_knot/recoil
cd Lean
lake env lean -DautoImplicit=false ../model/candidate_laws/unison_knot/recoil/Recoil.lean
~~~
