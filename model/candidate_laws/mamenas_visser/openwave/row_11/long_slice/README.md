# Audited 24-sweep dynamics on a level-202 slice

The level-202 run records 24 sweeps on **235 cells** in a radius-12 core, using **1,999 cells** at the start of its dependency region. The two observers independently record the orthogonal-polarization bit at every core port after each sweep. They also share the eight-shot sign word for every booked contact. [Simulator](../../../../../experiments/mamenas_visser_formation/dynamic_slice.py) · [Full core trajectory](trajectory.npz) · [Audit receipt](audit.json)

A second run records **48 sweeps on 409 cells**, starting with **6,241 cells**. Every record in the overlapping 24-sweep core matches. All 576 reciprocal core gateways agree at each sweep, and 18,843 oriented seams in and around the wider layout pass the independent vertex-ID check. The independent density solver covers the complete 24-sweep trajectory. [Wider trajectory and run metadata](wide_trajectory.npz)

## Which contacts can affect a record?

One sweep visits all 30 internal seams in canonical order on odd-numbered sweeps and reverse order on even-numbered sweeps. Each external seam gets one bank of eight fresh comparisons. The three gateways at a cell use distinct ports, so a signal can cross at most one owner link in the external sweep. With output radius \(R\) and \(T\) sweeps, the initial response region extends through radius \(R+T\). After every external sweep the outer ring has served every possible contact that can affect the remaining records. The implementation drops it from the next sweep. Gateway scoring can consult centers one hop farther out. [Archived aligned eight-shot schedule](../../../../../experiments/mamenas_visser_formation/deep.py) · [Outward-rounded geometry](../../gravity_geometry/row28_level/level202_gateway/README.md)

At level 202 the initial sector labels use the same full-address draw rule as the first slice pilot. The longer booking and detector draws use `oph/mamenas-visser/aligned-eight-shot/v1`. Each SHAKE-256 key contains the domain and a zero byte, the eight-byte seed `2026112900 + 100 + level`, a four-byte zero-based sweep, single-byte record family and slot, and the complete 52-byte owner. Big-endian eight-byte digest blocks give uniform variates from their top 53 bits. Internal slots use the canonical seam index. An external bank uses the smaller owner's slot, so its two endpoint records agree. Detector variates are ordered by station and port. This named wide-address preparation defines the reproducible level-202 run. The initial two-sweep pilot uses four repeated one-shot gateway visits and has its own record convention.

## Sanity checks and independent audit

| Check | Verified result |
| --- | --- |
| My Passport level 0 and level 2 | All six aligned sixteen-sweep archives match, in the native, pinched and blank arms. That is 514,080 eight-shot banks counting each external bank once, and 391,680 detector bits. Four-sweep cropped runs also match their held archive records. |
| Level-202 density-matrix solver | It evolves the entire fixed halo, visits the external contacts in reverse order, and builds each sector rotation with a rotation-vector formula. All 186,120 core endpoint bank bytes and 135,360 detector bits match the production pure-stock replay. |
| Larger halo | Two extra rings preserve every reported record. |
| Boundary mutation | Cutting off every halo ring changes 61 core detector words in the first four sweeps. Cutting only the outermost required ring gives no resolved difference in this seed. |
| Geometry and addressing | 6,792 oriented level-202 seams match an independent nested triangle-vertex construction. The audit includes both extreme descendants of each root and the largest 409-bit owner address. |
| Matched pinching control | All observer clicks vanish with the turns parked. The sector labels agree with the native arm. |
| Numerical diagnostics | The smallest draw-to-threshold distance in the native run is \(5.17\times10^{-8}\). Final core norm and sector-weight errors are below \(8\times10^{-15}\). |

The dependency region follows from the contact schedule. The audit checks binary64 evolution on the declared preparations with independent arithmetic and boundaries. It uses the same addressed draws for the two level-202 solvers. An unresolved angular assignment is a refusal with an address and candidate ports. [Audit source](audit.py)

## What the observers read

The same 2,820 core ports have 719, 1,361 and 1,555 dual clicks after the first three sweeps. In the last sweep both readers click on 1,401 ports, or 49.68%. Of the 1,481 dual clicks in the preceding sweep, 822 recur on the same port in the last sweep, or 55.50%. The fixed core and separate A/B banks make this an observation of short-run persistence under the registered bookings. A different formation, longer time or larger core can be measured with the same fields. A stationary ensemble, free Hamiltonian flight and a shared charged-lepton spectrum each require their own measurement protocol.

## Reproduce or change the region

Run from the RER root. The audit compares the output to the deposited `audit.json` and compressed trajectories. The separate simulator command can change the core radius, sweep count, owner or control arm.

```sh
DATA='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
DIR=model/candidate_laws/mamenas_visser/openwave/row_11/long_slice
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.long_slice.audit "$DATA"
OWNER=$(jq -r '.level202.center' "$DIR/audit.json")
.venv/bin/python -B -W error -m model.experiments.mamenas_visser_formation.dynamic_slice \
  "$DATA/protocol.json" 202 "$OWNER" --radius 12 --sweeps 24 --output /tmp/mv-level202.npz
.venv/bin/python -B -W error -m model.experiments.mamenas_visser_formation.dynamic_slice \
  "$DATA/protocol.json" 202 "$OWNER" --radius 16 --sweeps 48 --output /tmp/mv-level202-wide.npz
```

Open the NPZ with `numpy.load(path, allow_pickle=False)`. `owners` is the sorted list of full decimal addresses, `words` gives their initial 12-bit sector readings, and `click_words` is indexed by sweep, owner and station. `sign_banks` is indexed by sweep, owner and contact. The first 30 entries hold canonical internal seams and the last three hold oriented gateway slots. Within either word, the lowest bit records shot or port zero. Model time is counted in sweeps of the declared schedule.
