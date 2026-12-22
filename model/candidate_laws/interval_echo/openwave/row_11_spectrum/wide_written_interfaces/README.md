# A receiver can respond across two written level-202 seams

On the strict level-202 Interval Echo carrier, a change in the source vacancy position changes a distant observer’s vacancy read even though each of the three prepared material windows keeps its own vacancy. Across the two written gateways at the LSS center address, the receiver’s far-port probability is **1.403429%** for the near launch and **18.577640%** for the far launch at 32 native exchange units. Independent simulated stations record **235,556 and 3,114,007** and **234,650 and 3,115,662**, respectively, from $2^{24}$ starts per setting. The same apparatus measures a change in the receiver’s local dimer energy read at exchange time 16. [Preparations, controls and raw count banks](results.json)

## Native written contacts

The strict replay reconstructs the signed write time and reciprocal endpoints at 110 and 155 decimal digits. Four sites use the frozen blank-vacancy enrollment. A fifth uses the decimal LSS center address as a selector. Its links, schedule and writes come entirely from Interval Echo. Each site has two written outward gateways. In the central cell the shortest live internal path joins their local endpoints. The source and receiver each use a separate live dimer in their own cell. The replay checks every incident reciprocal contact and the original signed differences at the two written interfaces. [Strict level-202 geometry](../wide_vacancy/PROTOCOL.md) · [Source and physical addresses](results.json)

Each dimer and the central path carry one vacancy in independently supplied unit-filled material. The two written interfaces are prepared by the native unequal echo in their recorded contrast orientations. Equal-load writes park exterior seams, any path chords and the private degree contacts. These interventions define the bench. Their integer kernel was checked on every native load column. During flight all terms remain fixed. The exchange clock uses the native contact unit. The original scheduler’s write tick only identifies a contact in the strict record.

On each written interface let $P_a,P_b$ select unit occupancy at its endpoints. The integer 99-state check gives two reversal parities of the coin-even magnitude-two memory. In each parity the local term is exactly $\lambda(I-P_aP_b)$, with $\lambda=32$ or $33$. It is diagonal in the endpoint loads, so there is no charge transfer across either written interface. The native signed write gives probability one half for each parity. Tracing the two distinct, conserved parity registers gives equal contributions from the four parity words in a terminal load or local-energy read. An independent calculation evolves the coherent sign registers directly using the original local matrices. Every terminal probability in the five native benches agrees to within $3\times 10^{-13}$.

## What two observers distinguish

The receiver reads the vacancy location on one set of independent runs and prepares the isolated-dimer energy analyzer on another. The latter measures the antisymmetric component, which is the upper of the two local lines at 8 and 9 native units. A relative quarter phase followed by a balanced native exchange maps that component to a material read at one port. The energy projector concerns the isolated receiver dimer, after closing the flight apparatus at the appointed time. Energy stored in the flight interfaces belongs to the joint energy balance.

| Middle path | Change in far vacancy probability | Change in local upper-line read | First nonzero power of the position probability difference |
| --- | ---: | ---: | ---: |
| Two ports, frozen site in root face 1 | 54.886 percentage points at 16 | 7.677 percentage points at 32 | 8 |
| Three ports, LSS center address | 17.174 percentage points at 32 | 0.332 percentage points at 16 | 10 |

The three other frozen sites have the same three-port path and give the same two probabilities with independent count banks. The simultaneous 99% radius for one measured bin is 0.061 percentage points, rounded up. The source contrast is bounded to 0.122 percentage points uncertainty by combining two bin bounds. Parking the first interface factors the source flight from the other two windows exactly and gives zero far contrast for either detector. The exchange-only law keeps the same geometry and sign preparation and still allows a smaller position response. [Every time, detector outcome, and law control](results.json)

The written interfaces can carry an indirect response in the prepared material. The third window already contains its vacancy before the source operation. A photon identification requires a neutral emitted and absorbed excitation, a measured transverse polarization plane and a common gapless dispersion. This readout supplies a control for the inference from a remote signal to independent neutral transport. [Neutral repair emission and material controls](../../photon_identity/native_emission/README.md)

## Which charged drops can supply a neutral material pair?

On a separately prepared unit-filled host, keep every live link and the ordinary private degree reference. Choose any strict write matching and replace its recorded signed writes by the corresponding native coin-even contrast states. The local calculation bounds every joint parity word. With physical degree $d$, a write indicator $m$ and $o=d-m$ live material links, the vacancy’s host-relative potential is

$$
V_-(d,m,\lambda)=8(2d-6)+(\lambda-8)m.
$$

The live swaps add a positive graph Laplacian divided by two. Its row bound contributes at most $o$ to the upper energy estimate. The excess potential is $V_+=8(18-2d)+(\lambda-8)m$. Away from one another the pair potential is $V_-+V_+$. On the same blank edge it gains 16 and has one fewer different-load swap than $o_a+o_b$. On the same written edge it loses the double-counted $\lambda$. A complete integer enumeration of these local possibilities on degree five or six gives

| Case | Host-relative energy in native units |
| --- | ---: |
| All one-vacancy lines on all written parity words | 32–78 |
| All vacancy–excess pair lines on all written parity words | 80–186 |
| Maximum possible vacancy line drop | 46 |
| Minimum deficit for a charged drop and one independent neutral pair | 34 |
| Minimum deficit for a charged drop and two independent neutral pairs | 114 |

The written matching is the premise $m\le 1$. The energy intervals hold on arbitrary carrier sizes with these degrees, including level 202. Every parity word can occur in the coherent sharp-write preparation, and the free law preserves each parity. The vacancy line ratio is at most $39/16$ on the same host reference. A time-translation intertwiner into one of these independent output channels must preserve the measured energy. For these nonoverlapping intervals it vanishes. An independently formed material pair also has a positive threshold above this host at every slice size. These implications cover the stated single-vacancy and single-pair preparations and the fixed exchange clock. Dressed parents, nonuniform backgrounds, time-dependent services and a field encoding require their own energy and product experiments. [Finite energy-transfer theorem](../daughter_shell/EnergyShell.lean) · [Prior conditioned chamber comparison](../settled_pair_search/README.md)

A separate control prepares coin-odd magnitude-two collars. Their local energy stays at 32 or 33 for all nine endpoint loads, including the filled host. Subtracting the filled reference with the same collar therefore makes each such write contribute zero to the defect potential. The local check covers all 36 load columns across both coin parities and both reversal parities. Allowing arbitrary mixtures of these local parities throughout the matching broadens the vacancy interval to 24–78 and the pair interval to 64–186. The largest vacancy line ratio becomes $13/4$. The independent output deficits remain at least 10 and 74 for one and two neutral pairs. The extra stored energy of a prepared coin-odd collar cancels in a same-host charge read.

## Replay

From the RER root, using the sibling simulator environment.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 \
  PYTHONPATH=../oph-model-sim:. ../oph-model-sim/.venv/bin/python -B -W error \
  -m model.candidate_laws.interval_echo.openwave.row_11_spectrum.wide_written_interfaces.measure
```
