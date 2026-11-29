# Where will the defect be recorded after release?

Prepare one vacancy or excess on the same 15-port guide used by the rest-energy and recoil meters. A half exchange beginning on the left or right gives the same chance, one half, of finding the exception at either launch port. A fair mixture of the two sharp positions gives the same reads again. Another half exchange on an independent copy distinguishes the three currents. An isolated two-port exchange clock measures the release duration. Two observers independently record all fifteen terminal positions on fresh copies of each preparation. Their charts put zero at different physical ports and run in opposite directions. Relabeling their records by the shared ports lets them compare displacements. [Protocol](PROTOCOL.md) · [All clocks, source readings and terminal position counts](records.json)

| Source | Predicted transport, guide steps per exchange time | Smallest to largest measured mean velocity across both observers |
|---|---:|---:|
| Half exchange from the left | \(+1/2\) | \(+0.499847\) to \(+0.500175\) |
| Half exchange from the right | \(-1/2\) | \(-0.500217\) to \(-0.499788\) |
| Fair mixture of sharp positions | \(0\) | \(-0.000232\) to \(+0.000389\) |

The last column reports point estimates. The simultaneous 99% intervals for chart velocity all lie within [0.4952, 0.5048] on the right-moving sources, [−0.5048, −0.4952] on the left-moving sources and [−0.0045, 0.0047] on the control. The trials include both signed loads, two launch sites, waits of one and one and a half exchange times, and the native and halved free mismatch costs. Each count bank represents \(2^{26}\) simulated starts under the declared finite law. Each recorded position belongs to one terminal detection. The velocity describes the motion of the ensemble mean.

The prediction uses a continuity equation for what the receivers count. Write \(T\) for a one-port translation. On this prepared guide the native one-exception law is \(H=(2\kappa+1)I-(T+T^\dagger)/2\). It gives rightward current \(j_x=\operatorname{Im}(\bar\psi_x\psi_{x+1})\) and \(\dot P_x=j_{x-1}-j_x\). The total current \(J=\sum_x j_x\) is constant because its operator commutes with \(T\) and \(H\). Initially only one bond can carry current. Its second half exchange measures \(J=(P_{\rm right}-P_{\rm left})/2\) directly. Changing \(\kappa\) on this guide shifts all frequencies and preserves this current.

Place the chart cut between coordinates \(+7\) and \(-7\). Then \(d\langle x\rangle/dt=J-15j_{\rm cut}\) exactly. The cut endpoints are at least six and seven steps from the initial support. After removing the common phase from \(H\), the generator has norm at most one. Its powers of order below the graph distance give zero amplitude at the endpoint. The remaining series there is bounded by \(B_d(t)=t^d/[d!(1-t/(d+1))]\). Hence the maximum correction to the predicted mean displacement is \(15tB_6(t)B_7(t)\), below 0.00191 guide steps over every measured clock interval. The forecast uses only the launch-position bank, the current bank and the timer. Each held spatial count is independent of all three inputs. [Native propagation and interval calculation](__main__.py) · [Independent rest-cost and recoil records](../../interval_echo_lepton_register/pole_meter/README.md#measuring-the-same-mobile-excitation-at-two-locations)

From the research root run

    OPENBLAS_NUM_THREADS=1 python -m model.experiments.interval_echo_defect_catalogue.motion
