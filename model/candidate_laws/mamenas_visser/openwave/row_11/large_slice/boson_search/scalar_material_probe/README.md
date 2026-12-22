# Independent material clocks on two scalar-responsive gateways

Observers can resolve a donor-dependent change in a local marked material clock at both gateways where they previously measured a rotational scalar. A same-scalar control spans the material probe’s full calibrated response, and averaging its three independently oriented reads removes the donor contrast. These records exclude the tested one-port rotation as a scalar-only coupling on the enrolled preparations. [Design](design.json) · [Counts and numerical receipt](receipt.json)

## Compared appointments

The two marked routes are row 6,396,870 port 8 to row 6,396,871 port 10, and row 7,961,447 port 10 to row 7,961,450 port 8. The prior captures and topology fix the ports, archived local contacts, and active shared turns. The observer starts from the original preparation before each of 16 source sweeps and omits one donor-side internal turn in one arm. Other comparisons are rebooked by the native rule with the same draws. Both blocked arms suppress the receiving side of the active gateway turn. Their receiving scalar words and conditional probabilities agree throughout. The replay matches 6,344 original comparison bits and 720 original terminal bits on the two routes. [First gateway capture and topology check](../../lepton_search/shared_spectators.py) · [Second gateway capture](../photon_routes_records.json) · [Second gateway topology](../photon_routes_census.json)

Each receiver reads the same internal contact in both arms before the local turn, through the next 12 sweeps. It accepts a comparison only when both clocks count the same histogram of nonzero visits since the end of their own source sweep. One occurrence of clipped negative count $k$ adds $\sqrt{k(k+8)/48}$ model reference visits. The fixed dates and settings are independent of the new readouts. The two gateways and the choice of source operation came from earlier experiments. These are paired interventions within a single run. [Prior first gateway experiment](../vertex_or_transient/README.md) · [Prior second gateway experiment](../equal_clock_scalar/README.md)

## Independent material and scalar reads

From each eligible appointment, first compare the native eight-shot instrument on independently delivered real marked triplets $u,v$. The finite identity gives the trace scalar $P_0=(u^\mathsf Tv)^2/3=(1-2p_-)/3$, where $p_-$ is the ordinary comparison's minus probability. On separate prepared copies, an independent Ramsey reference controls a supplied $\pi$ phase on the unit trace line $I_3/\sqrt3$. Its minus probability equals $P_0$, since the phase reverses only that projection. This control tests sensitivity to a collective scalar effect. The original formation supplies the ordinary comparison. [Finite trace identity](../NativeScalar.lean)

The material read places only the receiving orbital $v$ in a second Ramsey instrument. It compares the identity arm with a controlled use of that gateway’s actual marked rotation $R$ at a separately fixed count of four. The calibration launches the fixed axis $n$ and an independent transverse direction, giving minus probabilities 0 and 0.057630232286 at both gateways. The Ramsey minus probability is $(1-v^\mathsf TRv)/2$. After division by the calibrated axial-to-transverse span the ideal reading is $1-(n^\mathsf Tv)^2$ for these real unit triplets. The controlled use, phase plate and calibrations are added measurements on replayed preparations. The receipt reports reference probabilities and two independent simulated comparison-count banks. Each bank has 262,144 shots per arm and setting.

| Receiving contact | Matched clock appointments | Scalar changes resolved by both trace-phase labs | Material changes resolved by both Ramsey labs | Both labs resolve the cyclic mean |
| --- | ---: | ---: | ---: | ---: |
| (2,10) at 6,396,871 | 162 of 192 | 52 | 4 | 0 |
| (3,8) at 7,961,450 | 103 of 192 | 31 | 5 | 0 |

The largest exact material differences are 0.02713411 and 0.02613791 in Ramsey minus probability. Both labs must independently give the same nonzero direction under the simultaneous 99% difference bound of ±0.0102080 across instruments, arms, appointments, labs and the calibration controls. The bound is conditional on the replayed preparations and ideal meters. Both meters resolve changes on the same appointments in three cases at the first gateway and five at the second. The complete replays also resolve ordinary comparison changes on 61 and 36 appointments through their separate fresh simulated count banks.

## What the calibration establishes

A common rotation of $u,v$ preserves their overlap and the entire ordinary sign law. For each gateway, an independently prepared pair at the first eligible scalar setting reproduces its overlap with $v$ on the fixed axis or in the transverse plane. These preparations give ideal normalized material readings of zero and one at the same scalar value. The two scalar values are 0.012989183063 and 0.016026235001. A scalar-only response would give the same reading on both preparations. Both stations count a material probability difference of at least **0.04635** on both gateways within the simultaneous bound. The ordinary comparison and trace-phase read remain within their counting bounds around equality.

The experiment also cycles both orbitals through three axes of the material clock’s own frame on separately prepared copies. The scalar phase instrument gives the same probability for each orientation. On the material meter the average of the three normalized probabilities is exactly two thirds, because the three squared axial projections sum to one. This delimits the one-port coupling for every measured preparation, including cases with resolved changes in the original unaveraged material read. An independent collective scalar coupling and its attachment to the electroweak representation are the next premises for importing the finite Higgs consequences. [Finite electroweak composition](../../../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean)

Replay from the research repository root.

```sh
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.scalar_material_probe
```
