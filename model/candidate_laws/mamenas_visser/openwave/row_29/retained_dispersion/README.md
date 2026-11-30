# Retained winding and clock records on level 202

**The native quiet comparisons transported a localized mark and attenuated every nonzero winding. Both polarization preparations gave zero resolved clock phase.** A genuine negative comparison turned the admitted polarization on the shortest loop. Its two windings gave different admission rates and the same conditional receiver law. These are records for the stated loop schedules and stock preparations. [Design](DESIGN.md) · [Observer counts](records.json.gz) · [Executable](measure.py)

## Winding and quiet propagation

The loops used 24, 72, 128 and 336 verified ports across 6, 18, 32 and 84 owners. The program takes the center address from the wide level-202 trajectory, verifies both ends of every gateway and follows native edges inside each owner. Each loop has a supplied uniform first-sector host, a coherent mark and a fixed two-layer comparison schedule. One detector bank reads phase between adjacent dimer modes to estimate winding in radians per dimer. Separate banks interfere the returned mark with a fixed host reference after 1, 4, 16 and 32 complete comparison words. The record retains both signs of the analyzer, accepted arrivals outside the reference mode, and refusals at the first negative comparison's word. Each bank uses \(2^{26}\) starts at each of two independently seeded simulated stations. The simultaneous 99% radius per raw signed mean is 0.000728. [Certified input trajectory](../../row_11/long_slice/wide_trajectory.npz) · [Bank implementation](measure.py)

| Native ports | Independently read first winding, radians per dimer | Native real return after 32 words |
| ---: | ---: | ---: |
| 24 | 0.52347–0.52371 | 0.10870–0.10887 |
| 72 | 0.17435–0.17455 | 0.78340–0.78347 |
| 128 | 0.09810–0.09818 | 0.92574–0.92579 |
| 336 | 0.03749–0.03760 | 0.98887–0.98889 |

The table gives the spread across stations and polarization launches. On the longest loop, both axes at the first winding gave native imaginary means between 0.000083 and 0.000156 at word 32. Supplying a unitary dimer translation to the same instrument gave imaginary means between 0.93084 and 0.93092 and real means near 0.3655. The zero winding returned with unit real gain within resolution. From a localized dimer launch, the two stations registered 0.125041 and 0.125048 of all starts outside the original dimer after one word, and both recorded quiet arrivals at 58 addressed ports after 32 words. [All stops and controls](records.json.gz)

Each native positive booking here retains the symmetric average on its two ports. The two matchings send the dimer amplitude \(a_j\) to \((a_{j-1}+2a_j+a_{j+1})/4\) on either enrolled polarization. For a winding \(q\), the exact return after \(t\) words is \(A(t,q)=[(1+\cos q)/2]^t\). The low-winding attenuation rate in booked-word units is \(q^2/4+O(q^4)\) and the phase rate is zero. At a calibrated unit-amplitude undamped return, \(X(32)-2X(16)^2+1\) would vanish for a single real frequency, including balanced opposite traveling phases. Every enrolled nonzero winding gave a positive lower endpoint for this residual. The minimum simultaneous 99% lower endpoint was 0.00747. This constrains a coherent oscillation in the measured quiet return. [Exact update and independent portwise check](measure.py)

## An active negative comparison

On the 24-port loop, the two stations used the first internal between-dimer contact as the first active comparison. The supplied host is aligned with that contact's fixed axis. The native negative booking turns the first-sector mark by 0.880437 radians. The signed polarization read after admission at the right endpoint has exact mean +0.981990 for each of the first two windings. The four observed means span +0.98166 to +0.98234, with conditional 99% radii from 0.00712 to 0.01379. First-negative probabilities are 0.0055823 and 0.0208333 for the respective windings. The complete normalized negative branch gives the same detector law for both windings. On this contact it retains only the common rotated antisymmetric pair, multiplied by the difference in the incoming dimer amplitudes. The host reference gives zero negative clicks. The negative sign therefore admits a local polarization record and removes the reference needed for the host-versus-mark phase reading. [Native rotation and all endpoint counts](records.json.gz)

## Finite implication and scope

The winding clock is calibrated to the enrolled loop, in radians per dimer and per booked word. The two launch axes are those of the supplied host's polarization plane. The Maxwell composition theorem takes a matched transverse mode and its identified frequency readout as premises. These loop records establish attenuation with zero phase in the quiet arm, and resolve a separate local active turn. Identifying the Maxwell mode would require physical momentum and a clock calibrated in the same emitted and absorbed channel, including two transverse receiver components and the theorem's frequency identification. [Finite modal implication](../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean) · [Earlier separately booked delivery comparison](../wide_dispersion/README.md)

From the repository root, replay the count banks against the deposited protocol.

```sh
protocol='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_29.retained_dispersion.measure "$protocol"
```
