# Which inlets give the same joint survey in every release?

**2a and 2b · [Period and frequency proof](inlets.py) · [Separation proof](feeder.py) · [New books](inlets.gz) · [Acquisition](inlet_books.py) · [Clearance check](native_cuts.py) · [A prediction three entrances ahead](FREE.md)**

On the twelve-worker tree, eight observers can predict their whole joint distribution before seeing the first entrance. They need the numbered contacts and the inlet. They can leave the starting doors unknown. The result holds for **exactly five of the twelve possible inlets** when they compare one complete circuit, giving every entrance equal weight.

The eight are at positions **0, 1, 2, 3, 6, 7, 8 and 9**. They include X, Y and all their neighbours. For names use the [two charts](README.md). Each station reports the numbered door of its last payment, keeping different doors to collection distinct. Compare the reports immediately before each entrance as counted by the receiving station. Use one resident per worker, rooted last doors and one extra unit per separated trip. The theorem covers every cyclic door order on this tree. An actual feeder needs a suitable contact. The mathematical inlet can also admit a grant directly.

| Inlet position | Entrances to first return | Joint table equal to uniform rooted openings |
|---|---:|---|
| 0, 1 | 865 | Fails |
| 2, 3 | 6,055 | Fails |
| 4, 5 | 18,165 | Fails |
| 6, 7, 9 | 12,110 | All eight reports |
| 8 | 1,730 | Fails |
| 10, 11 | 36,330 | All eight plus 10 and 11 |

**The prediction.** Count all 108,990 rooted last-door lists once each, and divide every joint count by nine for the eight-observer test at 6, 7 or 9, or by three for the ten-observer test at 10 or 11. Keep the whole joint table. These are integer predictions for a single release. The agreement follows for every opening on a complete circuit. It needs no assumption that the preparation chooses the lists uniformly.

## What was measured

The [original position 7 releases](../../../experiments/tidal_shape/reply_area/three/README.md) use seed 1477. For a check on new openings take Level 2 at seed 1492 with the same twelve workers, each with one resident. Add a path of four workers and fund its far end once at opening. There are no later grants. Compare after the first 512 entrances. We chose the two new paths using the contact chart and used a short feasibility check at 6 before the full runs.

| Inlet and receiver | Path from the twelve outwards | Extra units | Entrances recorded | Joint cells checked per priority |
|---|---|---:|---:|---:|
| 6, observer 0 | 65, 70, 67, 88 | 900,000 | 19,791 | 2,448 |
| 10, observer 64 | 1, 32, 97, 128 | 2,000,000 | 42,738 | 16,398 |

All cells agree on both priorities. Opposite traversals give identical signed books on each preparation. The first return of all twelve reports is at the predicted period. Observer 0 sees the [two balances](../../../experiments/tidal_shape/reply_area/three/closure/README.md) exactly, including when its own station is the inlet. The unweighted comparison gives every contact frequency in the work survey. For example, the shared 3–8 contact is marked when either last paid the other. It is marked **7,237 times** in the first case and **21,711 times** in the second.

The inlet-1 [control](FREE.md) fails. Its [final circuit can be dated](REGISTRATION.md) from a feeder word and two exterior reports. None of the seven failing positions can even reproduce this one contact frequency in a single cycle. The fraction $7237/12110$ is reduced and its denominator divides none of those periods. Repeating the identical cycle leaves its frequency unchanged.

## Why a whole circuit samples the table

**Period.** Let $L$ have diagonal three and off-diagonal $-1$ along the worker edges, zero elsewhere. If all doors return after $n$ entrances at $j$, worker $i$ issued $3t_i$ payments for integers $t_i$. Conservation gives $Lt=ne_j$. The least common denominator of column $j$ of $L^{-1}$ is therefore a lower bound. The replay computes all twelve by rational elimination.

This bound is attained on every rooted opening. Take $n$ equal to that denominator, so the planned issue counts $3t_i$ are nonnegative integers and balance exactly. Route the $n$ trips. A moving unit reaches collection because any station visited infinitely often would send infinitely often to all its neighbours, eventually including a collector. No station can exceed its plan first. By then its neighbours have sent at most their planned counts to it, and at most $n$ grants have arrived. If any issues were missing at the end, their unused suffixes would form a balanced flow with no loss to collection. Every station with a nonempty suffix would have its planned final payee among such stations. Those final doors are the opening doors, which all lead to collection. This contradiction proves exact return.

**Two differences the leaves can measure.** At the forks $(p,a,b)=(2,4,5)$ and $(9,10,11)$, write $d_i$ for the last numbered door at $i$. Number in cyclic order modulo three. Choose $\phi_p(k)$ so its increment from $k-1$ to $k$ is $+1$ if door $k$ pays $a$, $-1$ if it pays $b$ and zero otherwise. The increments sum to zero. Compare

$$ I_p=d_a-d_b-\phi_p(d_p)\pmod 3. $$

Every payment from the parent to either leaf causes exactly one issue at that leaf before clearance. Thus an entrance changes $I_p$ by $+1$ at inlet $a$, $-1$ at inlet $b$ and zero elsewhere. At 6, 7 or 9 both differences are conserved. At 10 or 11 only the first is conserved.

**Counting reports.** A rooted list is precisely one without a mutual pair, since the worker graph is a tree. Each trip preserves this condition. A cycle of last payments involving a visited worker would require successively later departures around a closed path. A cycle on untouched workers was absent initially. Counting the admissible lists by starting at the leaves, or enumerating them as in [the original proof](../../../experiments/tidal_shape/reply_area/three/orbits.py), gives 108,990. Permuting numbered doors preserves this total.

Fix any admissible eight reports. At each fork choose a leaf the parent did not pay, breaking ties by the lower position, then fix the other leaf’s report. All three numbers of the chosen leaf remain possible and give each difference once. The choices at the two forks are independent. Hence **every** eight-report cell splits equally among the nine pairs of differences. Each class has 12,110 lists in total, exactly the return period at 6, 7 and 9. A circuit cannot leave its class, so it fills the class. For inlets 10 and 11 fix ten reports, keeping only the first fork free. The three classes each have 36,330 lists. This proves the stronger ten-observer prediction.

The boundary is sharp when keeping these observers. At a conserved fork try adding either leaf. Fix the parent paying the other leaf. As the reported leaf varies, one value would force the unreported leaf to point back at its paying parent to keep the observed difference. This value is absent on the circuit, yet possible in the full list by changing the difference. The test needs numbered leaf doors, including the distinction between their two outlets.

## Why the trips are separate

A sequence of books can be consistent with a serial replay even during overlap. Here the rule and a four-worker feeder establish actual clearance. Assume initially no excess among the twelve or the three nearest feeder workers. Each worker issues up to three excess units on its active lane. Adjacent workers are on opposite lanes.

* A single trip among the twelve lasts at most 23 lane services after it enters. Orient the tree away from the inlet. Each worker can pay each child at most once before paying its parent or an outlet. Apply the same argument within each child excursion. Each of the eleven internal edges is traversed at most twice, followed by one exit.
* Number the feeder workers 1 through 4 locally, nearest first. Up to a first overlap, each of 1, 2 and 3 receives at most two units between services. Each can send at most one per door. Allow the funded tip to send either zero or one on every service. Allow a trip to return one unit at any eligible service through the 23rd or disappear without a return.
* The [finite check](feeder.py) starts with every choice of the three next doors, both possible initial tip sends and both cyclic orientations at each of the three workers. At a service of 1 and 3 keep their incoming counts and the age of any trip, measured in pairs of lane services since launch. Worker 2 consumes the issues to it on the intervening service. At age eleven the next two services cover steps 22 and 23, so a pending trip must finish. The check closes the list of reachable records for all eight orientations. In no case can 1 pay into the twelve while a trip is pending. This rules out the first overlap.

The lane count bounds the service procedure. The observer clock here is the ordinal of the entrance. The [native check](native_cuts.py) records outstanding excess just before every entrance on the four original long releases and the four new ones. All are zero. Reducing the original feeder to three workers admits one outstanding unit at entrances 597 and 1,113 on bounded 202, at both priorities.

## Reproduction and scope

Run from this directory. The first three commands require only the standard library. The last two use the model dependencies and C compiler.

```sh
python3 -IBS feeder.py
python3 -IBS inlets.py
python3 -IBS free.py
python3 -IB inlet_books.py
python3 -IB native_cuts.py
```

The two archived experiments and the [new records](inlets.gz) use the same local law. The inlet, initial funding, contact graph and complete-cycle observation protocol are supplied. The result discharges the frequency premise for [work surface and entropy](../../../experiments/tidal_shape/reply_area/three/SURFACE.md) on the successful cycles. It does not select a physical inlet, identify work area with proper area or predict gravitational motion.
