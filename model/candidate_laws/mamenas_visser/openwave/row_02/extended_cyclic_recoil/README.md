# The same optical recoil on a separate native cycle

Both My Passport releases recover their standing and moving clock lines on a separately assembled twenty-port countershift. The original mark reaches a different owner in each direction with its measured orbital contrasts preserved. At the two held signed impulses, the optical winding ledgers and separate material clocks agree with the ten-port staggered reference in the measured common units. [Design](DESIGN.md) · [USB route excerpts](routes.json.gz) · [Detector records](records.json.gz) · [Independent decoder](verify.py)

The preparations are the same level-12 and level-13 source donors as before, retaining the coherent exit, both launch phases and 46 original gateway histories. Each new route starts at the original exit pair, traverses twenty distinct ports across six owners and uses six reciprocal gateways. The archive check reads both gateway bytes and both stored endpoint histories. The supplied alternating clear bench replaces six archived occupied ports at level 12 and eleven at level 13. The code applies and independently checks the native endpoint rotations and their frame compensation even at the nontrivial gateway turns. It keeps the cap of 16 per booking and counts 40 protected bookings per common full period. [USB verification](route.py) · [Full native contact and filter check](extended.py)

The two supplied optical fixtures register the shared exit pair at different calibrated lengths. Its measured flights take two quarter ticks on the staggered fixture and one on the extended fixture. Both use the same external optical period and 5,120-rod loop. The independent half-to-full photon clock ratio is **[0.499959, 0.500041]**. At each new logical aperture the measured phase for either held wavelength agrees with the half-rod forecast. The native keyed tests return 5,119 correct challenges and no wrong keys or cut returns. The separate zero-coin counts identify the actual native charge arrival ports at one and two half periods. [Fixture, spacing and pulse banks](measure.py) · [Staggered reference](../cyclic_recoil_refinement/README.md)

| Compared observer records | Simultaneous 99% result |
| --- | ---: |
| Original versus received orbital contrast at each first foreign owner, pooled over gateway arrival histories | Absolute difference below 0.01415 |
| Extended versus staggered independent moving phase, both impulses | Absolute difference below 0.000637 per common period |
| Extended versus staggered independent material gain, both impulses | Absolute difference below 0.001197 |
| Extended versus staggered optical loss with both pulse allowances | Absolute difference below 0.01194 |
| Common standing phase, level 12 | [0.33612, 0.33648] |
| Common standing phase, level 13 | [0.33609, 0.33649] |

The staggered and extended runs both resolve the photon and material winding triples $(903,-121,1)$ and $(1915,-133,2)$, with every sign reversed under the opposite illumination. The finite inverse of the extended optical readings also intersects the staggered finite inverse and the independent standing clock on each release. In a grating-only control, a literal three-winding impulse is read as $+3$ by the ten-cell material analyzer and $-2$ by the five-cell analyzer. The distinct higher winding is a spatial record. The clock comparison uses the two held lower windings. [Full count decoding](verify.py)

## Finite consequence on the measured fixtures

The extended half period shifts the two rails by one independently measured half rod in opposite directions using its two native matchings. Its independently measured clock is one half of the same external period. With the common standing phase $g$ and held phase per rod $p$, its normalized half trace is $\cos(g/2)\cos(p/2)$. The staggered reference has the same measured half trace. On the selected principal branch the finite implication fixes the same half phase and therefore the same signed clock returns under repetition. The source quadratures, range tests and controls identify the line and units to which that equality applies. [Checked phase and alias identities](RouteTransfer.lean)

This establishes transfer of the measured source line and common phase calibration between two prepared assemblies of native contacts. The supplied routing, frame corrections and coins act during these schedules. To use the measured gain as the free energy of the isolated matter, the next comparison must account for the drive and reference work in the same recoil ledger. **OW-02 remains Partial.** [Earlier measured native work balance](../balanced_work/README.md) · [Common-shell condition](../charged_recoil/ChargedRecoil.lean)

Replay from the research repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.extended_cyclic_recoil.measure --archive '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_02.extended_cyclic_recoil.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/extended_cyclic_recoil/RouteTransfer.lean)
~~~
