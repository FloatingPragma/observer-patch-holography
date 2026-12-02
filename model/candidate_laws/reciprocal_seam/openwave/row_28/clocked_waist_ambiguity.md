# Can a central observer's timed relay returns identify its horizon?

Two static de Sitter geometries with a fourfold difference in horizon area give the same observations on the certified Level 202 core. The test grants the central observer a common proper-time normalization in both geometries. It replays 344 archived first receipts, 84 direct conditional returns and all 46 ordered transverse returns on the 1,951 events in the causal past of its sixteenth productive comparison. Both geometries reproduce the origins, loads, ingress slots, versions and return appointments, including the six-pulse trip whose reverse took eight. The conditional transponder returns come from the added experiment on the original productive dependencies. The 344 sharp records come directly from the released journal. [Replay and digests](clocked-waist-ambiguity.json) · [Transponder and clock protocol](waist_test/README.md)

## What the two readings would distinguish

Take light speed to be one and use the same central proper-time unit for both comparisons. The horizon radii 2 and 4 are chosen to make the experiment discriminating. They are hypothetical values. For central diamond duration \(T\), the independent proper area of its round waist would be \(A(T)=4\pi R^2\tanh^2(T/(2R))\). [OPH diamond inference](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L270) · [Causal-diamond geometry](https://arxiv.org/abs/1812.01596)

| Hypothetical horizon area | Waist at 2 pulses, divided by π | Waist at 4 pulses, divided by π | Ratio of waist areas | Held waist at 8 pulses, divided by π |
|---|---:|---:|---:|---:|
| 16π | 3.416836 | 9.280411 | 2.716083 | 14.869587 |
| 64π | 3.839050 | 13.667345 | 3.560086 | 37.121642 |

The dimensionless ratio differs even with a common unknown area conversion. A central observer who measures the two waist areas independently can recover the horizon area and predict the third by the double-duration theorem. The recorded echo contents and appointments admit both values. Whole-screen identification and the vacuum Einstein branch are further premises of the acceleration implication. [Horizon and acceleration theorem](../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L409)

## Why both geometries reproduce the relay

In each comparison the central station sits at the origin. Place every other finite station at a distinct direction on the shell \(r/R=1/32\). Use the same directions in both geometries. These positions are hypothetical assignments, with no use of the simulator's spatial coordinates. Identical shell fractions give identical static clock-rate ratios. Assign successive local comparison appointments unit central-time separation and align their phases across stations. These timing assumptions exhibit a possible observer description. The v3 repair still uses versioned dependencies and its asynchronous scheduling rule. [Static-patch metric](https://arxiv.org/abs/1109.4942)

Each supplying station transmits its recorded snapshot at its appointment. Each recipient reads available snapshots at its next appointment. The static optical time from the centre to the shell is \(R\operatorname{artanh}(1/32)\). A route through the centre bounds every station-to-station optical flight by twice this value. Since \(\operatorname{artanh}(x)\le x/(1-x^2)\) for \(0\le x<1\), every flight takes at most \(256/1023<1\) at either tested radius. Every eligible snapshot is already present at the same next appointment. This bound holds for arbitrary placements of the distinct directions. No route-specific latency is fitted.

Induction on local version preserves every sharp record and its ingress tie rule. Projecting challenges onto the original productive comparisons then preserves every return word in this finite experiment. The replay computes each optical link time independently, verifies the inequalities, checks the central sharp records against the original release and hashes both complete sets of readings. The original dependencies and appointment rule determine the echo order. The metric determines only the hypothetical flight time before each service appointment. Their agreement demonstrates an ambiguity in these instruments through version 16. A claim about dynamical geometry or an actual cosmological horizon requires an independent measurement. [Replay source](clocked_waist_ambiguity.py) · [Previous prompt-ranging test](waist_test/README.md)

There is a second concrete discriminator on the same two reference geometries. On the static branch, a prompt, freely propagating radial radar pulse sent from the centre has return duration \(D=2R\operatorname{artanh}(r/R)\) when \(c=1\). A stationary beacon whose calibrated proper period is compared with that of the *same crests* received at the centre gives \(q=\sqrt{1-r^2/R^2}\). These two observations at the same beacon yield \(R=D/[2\operatorname{arcosh}(1/q)]\). In the two comparison geometries the proper-clock ratio is identical, but the prompt radar durations are 0.12504 and 0.25008 central-time units. The values come from the two comparison metrics. A v3 experiment would require a signal whose outward and return propagation and reflection delays the observers can separately certify, and a stationary source of identifiable recurring crests. [OPH static-beacon premise](../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L430) · [Numerical sensitivity control](clocked-waist-ambiguity.json)

From the RER root, supply the four registered Level 202 radius-3,000 material files in one directory and run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.clocked_waist_ambiguity /path/to/level202/material --verify
~~~
