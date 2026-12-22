# Same-arrival clock readings and work

Both simulated stations keep the full comparison-sign word and read the
marked line and both clear lines at the final stop. On the first archive
path admitted by the geometry screen, the terminal marked line rises at
the last port on **4.78%** of original starts at zero plate phase. Parking
every endpoint turn leaves a rise on **4.84%** of starts. That control
retains the comparison projectors. Separate stopped copies account for
the change of the three calibrated dials through comparison and turn
contributions. [Counts and source bindings](energy.json) · [Acquisition](energy.py)

The source is the first of the 13 geometry-admitted routes from the
48-sweep pilot. The booked pairs are $(10,8)$ and $(3,8)$, both capped
at four negative signs. Replaying the source stock verifies every
original donor click before a fresh three-outcome line reading. The
original outcome frequencies of all three line preparations enter every
arm. The clear preparations start at the lowest line of either local
clock. Separate Ramsey banks calibrate the six gaps in both sectors and
all three slots. Each new bank contains $2^{32}$ simulated starts. The
added clear readings preserve the earlier charge and line marginal.
[Archive preparation and selection](../recoil_search/DESIGN.md)

## What the work readings account for

Let $H$ sum the three local dials using the center of each measured
positive gap interval and a zero at each calibrated ground. On a contact,
the two comparison projectors are $S_\pm=(I\pm F)/2$, with $F$ the
exchange of the two booked registers. Summing the two comparison outcomes
sends $H$ to $(H+FHF)/2$ in the Heisenberg picture. The comparison
contribution is therefore $(FHF-H)/2$. On the minus branch the two-port
turn $W$ contributes $W^\dagger H W-H$. The plus branch contributes
zero turn work. The plate commutes with the local dials. At each stop a
fresh simulated cohort reads the corresponding signed spectral effect.
The actual comparison and turn continue on separate copies to generate
the terminal records. These measured effects give a telescoping
**ensemble** balance for the declared material dials. [Independent stopped-copy method](../../../row_02/balanced_work/README.md)

| At zero plate phase | Terminal dial gain | Stopped comparison gain | Stopped rotation gain |
|---|---:|---:|---:|
| Station 1, booked turns | 0.684443 | 0.638040 | 0.046429 |
| Station 2, booked turns | 0.684431 | 0.638028 | 0.046435 |
| Station 1, parked turns | 0.628577 | 0.628572 | 0 |
| Station 2, parked turns | 0.628514 | 0.628542 | 0 |

The full terminal gain and the two independently sampled contributions
agree on all twenty station, plate and arm combinations. The largest
residual is $3.19\times10^{-5}$ in the commanded clock's phase units.
All simultaneous 99% count radii of that residual are at most
$4.67\times10^{-4}$. On a terminal event with a positive marked-line
increment the two clear excitations are nonnegative under the stated
ground references. The measured interval for the marked increment then
lower-bounds the complete terminal material gain on that event. The
minimum lower bound across both stations is **0.187405 radians** in
commanded clock units. The mechanical work implication additionally
assumes that these dials belong to the common physical energy ledger.

## Effect on the recoil inference

Pooling just the first comparison sign prepares the same mixture for all
five phase plates. The initial marked and clear rays are eigenrays of the
same first endpoint turn. On the two exchanged configurations its tensor
square acts by a common phase. The sum of the plus and minus projectors
then leaves equal weights on the two configurations and removes their
mutual coherence. Later operations never consult that first sign. Hence
every later joint output, including all three terminal clock lines and
the remaining signs, has the same law when the first sign is pooled.
This proof applies to the archive protocol's complete family of prepared
line pairs. The executable checks the full pooled line law and its
mark-only marginal on the enrolled path.

The three clock readers identify local phase lines on the same arrival.
The stopped comparisons account for how the native bookings change their
summed expectation. The work observable here belongs to distinct stopped
copies, and the experiment still needs simultaneous accounting of the
source, switch and receiver drives to identify a free material-energy
increment. The [released-energy receiver control](../../../row_02/released_energy_receiver/README.md)
measured a hot line paid for by a switching store in its own apparatus.
The [finite mass implication](../../../row_02/charged_recoil/ChargedRecoil.lean)
requires that energy gap and a physical momentum on an independently
established Lorentz shell.

From the repository root, use the frozen [pilot inputs](../lepton_search/README.md).

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.same_arrival_recoil.energy \
  "$WORK/pilot.records.npz" "$WORK/pilot.topology.npz"
```
