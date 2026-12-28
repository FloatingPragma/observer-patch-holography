# What a released unit can pay for at capture

On a prepared **complete Level 202 graph**, six independent donors send freely advancing units through a passive guide into observer 1841, physical home 920, lane 1. In a detector with a fixed one-unit preload after capture, **one received unit pays for one new, independently witnessed transfer**. Two units pay for two. The empty control pays for none. These counts hold across all three incoming directions, both guide lengths, and all three schedules of the two donors. They establish a quantity of transferable repair work in the specified detector. Conversion to physical energy, proper velocity and a rest-mass scale remain open.

### The work reading

Start the receiver empty. Stop on its first credit for a single release or its second for a pair. At that cut the receiver has made zero payments. Fork the bank and give the receiver either zero or one fixed additional unit, then allow ordinary service. Count its first batch of payments and match the payee receipts. When no one can pay, the native bank clears. Direct deposits at the same empty receiver calibrate the threshold.

| Units followed into 1841 | New payments, no preload | New payments, one-unit preload |
|---|---:|---:|
| 0 | 0 | 0 |
| 1 | 0 | 1 |
| 2 | 1 | 2 |

For example, on a joint release from inlets 0 and 2, receiver 1841 has two credits from independent incoming tickets. With the preload, its first new batch gives witness 328 its credit 1 and witness 1846 its credit 2. With a release through inlet 4, witness 328 can already have one credit from the inbound flight. Its output ticket then arrives at credit 2. The reader checks the actual local dates in each fork. It matches **228 extraction tickets in 172 forks** of the 86 acquisitions. The eight direct-deposit standards produce six witnessed tickets. A single arrival plus a preload and a pair of arrivals both share one receiver balance. The meter measures the extra task enabled by each arrival. It cannot identify which deposited unit funded a particular outgoing payment.

### One receiver identifies three incident modes

The apparatus extends the [passive free-flight experiment](../recoil/README.md). Inlets 0, 2 and 4 name positions on its six-station ring. Each has two possible physical donors. Numbers below are doubled register IDs, equal to twice the home number plus the lane. Hand directions and the initial vacancy are supplied preparation choices. All exercised bonds use physical adjacency of the complete sphere. At the stopping cut no payment has crossed into a truncated bond or collector. The background outside the finite set of paid contacts is parked.

| Inlet | Donors | Fork observer | Payer at 1841 | Short lead | Long setting |
|---|---|---:|---:|---:|---:|
| 0 | 2027, 2011 | 2000 | 1846 | 7 | 7 |
| 2 | 1835, 1913 | 1896 | 1888 | 7 | 31 |
| 4 | 1875, 1977 | 1960 | 328 | 21 | 21 |

Lead lengths count tickets from the old exit to 1841. Each donor is funded at version zero of its own book. In every solo shot the last payer issues ticket ordinal 1 at its own credit 1. The same holds for every last payer in a paired shot. The local books identify a unique source for each incident ticket. When two different inlets release together they exchange their respective solo destinations. Releasing them one at a time preserves each solo destination, in either order. The independent reader matched **3,728 bilateral flight tickets**. It uses the local books and the funding, with no simulator trajectory or particle tags.

| Inlet pair | Joint arrival order, short | Joint arrival order, long | Tickets per paired run, short / long |
|---|---|---|---:|
| 0, 2 | 2 then 0 | 0 then 2 | 30 / 54 |
| 0, 4 | 0 then 4 | 0 then 4 | 44 / 44 |
| 2, 4 | 2 then 4 | 4 then 2 | 44 / 68 |

Changing the length of lead 2 reverses the two predicted orders and preserves the third. Each setting has one empty control, six singles and 36 pair schedules. This is a held prediction for the order of the receiver's first two credits. Proper elapsed times and velocities require further clocks and range measurements.

### Which guide reactions can account for an apparent mass difference?

For each pair, compare the joint run to the serial run with **the same entire receiving book**. Every local compact book on the apparatus, including the release sites, then agrees except the book at the later-funded inlet's ring fork. Every payer ticket, including its ordinal and credit at issue, agrees. At each fork there is exactly one pair of differing histories across both lead settings, all partners and all donor choices.

| Fork | Joint book, hex | Later-funded serial book, hex |
|---:|---|---|
| 2000 | 04000301 | 03000401 |
| 1896 | 03000501 | 05000301 |
| 1960 | 04000501 | 05000401 |

Consider a momentum balance with the following physical premises.

1. Each donor has a schedule-independent incident momentum. At detection its momentum in a common frame is $m_s u_i$, where $m_s$ belongs to the donor and $u_i$ is the proper-velocity vector for incoming mode $i$, common to all donors, schedules and lead settings.
2. All changes in guide or detector momentum entering the balance are sums of local responses. Each station can use an arbitrary function of its own complete compact history and fixed local preparation. The function for a given station and local preparation is the same across exposures. It can retain the earlier incoming payer. The momenta and responses obey additive balance across this apparatus.

Let $D_{ij}$ be the change in outgoing momentum of the two incidents, joint minus serial. Let $\alpha_i$ be the guide impulse on the incidents associated to the one changed book at fork $i$, with the same sign convention. Equality of the remaining books gives the following identities. They include arbitrary history-dependent responses at the common receiver.

| Inlet pair | Witnessed equalities |
|---|---|
| 0, 2 | $D_{02}=\alpha_0=\alpha_2$ |
| 2, 4 | $D_{24}=\alpha_2=\alpha_4$ |
| 0, 4 | $D_{04}=\alpha_4$ |

Choose one donor per inlet. Since the destinations swap, $D_{ij}=(m_i-m_j)(u_j-u_i)$. The table makes all three products equal to a common $K$. For any scalar component put $A=m_0-m_2, B=m_2-m_4, X=u_2-u_0, Y=u_4-u_2$. Then $AX=BY=(A+B)(X+Y)=K$. Multiplying the last equality by $AB$ gives $ABK=(A+B)^2 K$, hence $K(A^2+AB+B^2)=0$. The quadratic vanishes only when both mass differences vanish, which itself implies $K=0$. When at least two terminal proper velocities differ, the three zero products identify all three masses. This holds for every choice of one donor per inlet, hence **all six donor coefficients coincide** under the two premises and velocity separation. [Finite theorem](GuideBalance.lean)

The result allows any common mass scale. An equal proper velocity on all three doors is compatible with arbitrary masses. A reaction depending jointly on the pair of funded inlets and their relative arrival sequence can also reproduce unequal masses. For example, assign $m=(1,2,4)$ and $u=(-1,0,1)$. The required joint guide contributions on pairs 02, 24 and 04 are respectively −1, −2 and −6, with zero in serial controls. The checker verifies this countermodel. The three observed contact directions, the paid lead lengths and the local work measurement supply no independent values for these physical velocities or impulses. A discriminating comparison would establish nonparallel terminal motion in a common physical frame and independently test the coupled two-fork recoil. Two resolved velocity directions would suffice for the separation premise even if their speed magnitudes were imprecise.

The same conditional equality of mass coefficients holds when a guide reaction can depend on both ends of any single physical bond. Two forks two contacts apart already record enough to account for unequal coefficients in all 86 acquisitions. An independent recoil reading would distinguish the physical premises. [Which guide reactions do the books permit?](reactions/README.md)

### Replay

From this directory, `python3 measure.py` repeats both geometries, 86 releases, the work measurements and the direct standards through the native backend. It also checks each paid station's physical neighbours and priority slots against the loaded native contact table and the separate [aperture calibration](aperture.json). The original raw books contain the detector outcomes. `python3 -I -S -B check.py` uses only the standard library, the aperture calibration and those books to reconstruct clocks, ticket matches, incident sources and work payments independently. From the repository's `Lean/` directory, run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/particle_identification/energy/guide_balance/GuideBalance.lean`.

[Prediction and crossover](PLAN.md) · [Raw books and work witnesses](books.json.gz) · [Native acquisition](measure.py) · [Independent reader and countermodel](check.py)
