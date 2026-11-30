# A neutral clock quantum crosses three held level-202 gateways

Two simulated observers resolved a positive transfer of one calibrated clock quantum on three actual level-202 gateways. The two ports have the same protected sector throughout. The recorded source falls by one rung and the receiver rises by one on **2,096,137** of 4,191,927 admitted launches. From the 50,331,648 original starts, the remaining records include both enrollment refusals and excitations staying at the source. A ground-source control and ordinary separate delivery record **zero** such transfers. [Enrollment and controls](DESIGN.md) · [Joint count and clock records](results.json)

The frozen geometry reads the first qualifying active, same-sector gateway on each of four rings of the 409-owner, 48-sweep trajectory. The center has no qualifying contact. At each of the three admitted gates the code reconstructs each endpoint polarization from all 48 signed booking banks. Both of the independently addressed final detector bits agree at every endpoint. Both endpoints also record identical eight-shot words for the selected gateway at every sweep. The excitation preparation consists of heralding the recovered source at rung one and the receiver at rung zero on independent copies. [Audited formation tape](../long_slice/README.md)

| Source distance from center | Held book \((p,q,n_-)\) | One-rung clock phase in radians per booked tick | Joined transfers | Admitted starts |
| ---: | --- | ---: | ---: | ---: |
| 0 | No qualifying contact | — | — | — |
| 4 | (10, 8, 1) | 0.255925 | 27,543 | 55,209 |
| 8 | (8, 10, 6) | 0.675116 | 9,776 | 19,286 |
| 12 | (10, 8, 3) | 0.541653 | 2,058,818 | 4,117,432 |

The table joins the separate seeds. Both observers' separate Ramsey banks enclose the listed positive gaps. Each of the six admitted hot banks has a simultaneous 99% lower bound above 47.8% on the transfer rate conditional on enrollment. The radius-eight herald is rare enough that the per-start bound from the fixed absolute resolution is zero. The full start counts and refusals are retained.

## What this control establishes

On an admitted hot launch the two stocks are orthogonal clock rays \(e,g\) with the same sector. The recorded comparison sign \(\sigma\) gives the unnormalized pair \((e\otimes g+\sigma g\otimes e)/2\). Both terms have the same joint clock phase under the held common turn, so each keeps probability \(1/4\). Summing the two signs gives one-half for the joint lower-source and higher-receiver record. A cold input \(g\otimes g\) gives only two ground readings. The ordinary separate-delivery channel only turns the delivered stocks locally and leaves their clock readings at the original addresses. The replay checks full six-level amplitudes and count bins, including the outside-sector outcomes. [Existing same-sector finite channel](../../row_09/phase_transport/README.md)

This finite positive control detects a moving, same-sector excitation with a source loss and receiver gain on the same record. It uses supplied local rung heralds and the joint retained comparison. Physical neutrality, a rest mass, a free-flight dispersion and an autonomous production rate require separate observable identifications.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.particle_control.measure \
  '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
```
