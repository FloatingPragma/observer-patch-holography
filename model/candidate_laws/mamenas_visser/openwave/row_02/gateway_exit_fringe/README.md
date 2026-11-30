# Internal clock energy predicts where the arriving gateway charge is read

Both simulated stations resolved a launch-phase-dependent endpoint difference on **190 of 197 eligible exits**. They used the actual retained gateway arrival and its archived clear neighbour at levels 12 and 13. A separate local clock reading predicted the signed location contrast. On **111 routes** the earlier cold-store receipt used the same port pair and independently predicted the new trace of the charge. The supplied coherent exit converts an orbital difference into a location record on this apparatus. [Design](DESIGN.md) · [Complete position and calibration records](records.json.gz) · [Gateway source](../charged_gateway_phase/README.md)

The fixed detector uses the smallest-labelled adjacent port whose archived sector is clear. Keep all 39 donors with no eligible gateway and four with a gateway but no clear local exit. The arriving material continues without an intervening orbital measurement. The same readout records the actual departure and receiver sectors at the exit. The maximum phase contrast with the first sign retained is **10.8082 percentage points per far arrival**, while the largest observed contrast on pooling the first signs is **0.0571 percentage points**, within the counting intervals. The opposite quadrature reverses the signed result. The zero phase, parked turn and intermediate location record remove the phase contrast. In the registered fresh comparison the mark stays at the departure address. [Earlier clock-store records](../gateway_clock_store/README.md)

| Independent forecast for the quadrature position contrast | Result across both stations |
| --- | --- |
| Local clock lines before the exit, all 197 eligible routes | Largest point residual 0.0810 percentage points |
| Existing cold-store records, 111 routes on the same seam | Largest point residual 0.0834 percentage points |

All forecasts overlap the independent exit-count intervals. Each setting, launch phase, donor and station uses $2^{28}$ seeded original starts. Every earlier retreat and route refusal remains explicit. The quoted contrasts use the realised far arrival counts and the public first sign. The phase plate and local clock have separate calibration banks. The common principal clock gap and the prescribed quadratures are apparatus settings. The quoted intervals propagate the conditional counts and the independent clock calibration.

## The finite record relation

Let $p_0,p_1,p_2$ be the measured populations of the three local orbital clock lines, and let $g$ be the common adjacent gap. The supplied exchange is $(I-iS)/\sqrt{2}$, with $S$ exchanging the full two registers. Of the two branches it creates, the one with the mark on the receiving side receives the registered real orbital turn $R$ and relative path phase $\phi$. The second exchange gives the receiving side probability $(1+\operatorname{Re}[e^{i\phi}\langle \psi,R\psi\rangle])/2$. Here $\psi$ denotes the actual normalized orbital entering that history for the finite detector calculation. The full stock and endpoint implementation verifies the formula and retains the other location's counts.

The clock lines give phases $e^{ig},1,e^{-ig}$ under $R$. At the positive quadrature the receiving probability is $(1+\sin g(p_2-p_0))/2$. Completeness gives $p_2-p_0=(p_1+2p_2)-1$. The latter uses only a mean local rung count. Weight the early first signs and compare the two launch phases. Their admitted sign weights agree, so the constant term cancels. The exit contrast then equals $\sin(g)/2$ times the independent incoming clock contrast. The finite cold-store implication puts half of the latter in the earlier store. Its measured contrast on the matching seam thus predicts the exit difference multiplied by $\sin g$. [Clock-line identities in Lean](ClockExit.lean)

The position conclusion is earned on the supplied coherent exit without changing the previous gateway route. In that earlier route the complete travel tape agrees under launch-phase reversal. An independent reciprocal linear impulse and a rest-to-moving energy increment of a freely evolving charge remain open. [Exact position and clock acquisition](measure.py)

Read-only replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.gateway_exit_fringe.measure
~~~
