# What W can cancel on its two optical coasts

**All eight relays give the same signed receipt-to-issue histories on the direct and X-reflected coasts.** If each relay assigns the same elapsed interval to identical local histories on restored trials, its waiting time cancels from the comparison. A change in the one-way timing of W’s command to V can still imitate a change in flight speed. [Original marked clock](../../README.md) · [Work ruler on these coasts](../README.md)

### A held test at the optical target

After the original optical capture, the direct preparation puts both source marks at J. The reflected preparation puts one at J and one at X. Only the latter records an actual J→X→J exchange. The two runs have byte-identical books at **every** station on the V-to-W coast, including the launch at V, the eight intermediate receipts and issues, and W’s detection on its thirteenth S clock payment. On the held test X keeps its actual reflection and gives up its source mark. Every coast book now matches the original direct preparation with the single J mark. Only J and X distinguish the detour in the recorded operating books. The coast homes had no earlier optical ticket. Both circulation senses and Level 202 collars 8 and 9 give these results with the original fixed inlet order and purchases. [Plan](PLAN.md) · [Ordinary acquisition](acquire.py) · [New signed books](books.json.gz)

### Which part of the time remains?

Write $F$ for the sum of the nine science issue-to-receipt times and $D$ for the sum of the eight intervening receive-to-issue times. At W measure the intervals $K$ from sending the release command to science detection and $A$ from that same command to V’s acknowledgement. At V measure $u$ from receiving the command to issuing the science, and $p$ from issuing the science to issuing the acknowledgement. Write $a$ and $b$ for the respective outbound and inbound W–V command and acknowledgement transits. In a common time unit, adding successive intervals gives

$$
F=K-u-a-D
 = K-\tfrac12 A +\tfrac12(p-u)-D-\tfrac12(a-b).
$$

The records establish identical endpoints in the local books. Equating their **elapsed durations** on restored copies is a calibration assumption. Each site may have its own rate, provided its intervals have a consistent conversion into the common unit. Under that calibration $K,A,u,p,D$ agree. With $\Delta$ denoting reflected minus direct, this leaves $\Delta F=-\Delta a=-\tfrac12\Delta(a-b)$. Thus a repeatable W–V directional asymmetry suffices for equal $F$, even with long relay waits and unequal outbound and inbound times. Without repeatability, positivity still gives $|\Delta F|<A-u-p<A$, and W brackets its actual command and acknowledgement inside a single S-clock interval. There is no positive lower bound in W periods on $F$ from these records.

### Two speeds compatible with the whole comparison

The [reader](read.py) gives each ordered local entry and each matched issue/receipt a date. In each matched pair, identical full local prefixes initially share dates. It places W’s S ticks at integers, H ticks one eighth earlier, and V’s launch at $8.5$ for this witness. The exact inequalities admit a limiting assignment with all nine science transfers instantaneous, and a different one with all eight relay waits zero. Every other uncontracted event edge has a slack of at least $1/8192$ W periods. Interpolation with a strictly timed assignment gives positive times with either fraction of the total arbitrarily small. These are alternative elapsed-time assignments to agreed records. No dispatch step serves as a clock.

Both limits also fit a single chart for all eight programmes per sense, with 415 date variables including the origin. These include the four original final-payer challenges with W’s question before or after the last science intake. The independent last-payer mark still registers on W’s thirteenth tick in each completed challenge.

There are strictly positive alternatives even with **all local elapsed intervals unchanged**, including W’s entire clock. Take the first limit and use the individual 192-grant work lengths $\ell_i$ on each registered edge, which agree across the openings within each collar. Shift the dates of every event at coast site $i$ by minus $k$ times the remaining routed work length to W. Keep every other site's dates fixed. Each science transfer now takes $k\ell_i$. With $k=2^{-24}$, even doubling all shifts leaves the other transfers strictly ordered since $18k<1/8192$ and each $\ell_i<1$. Use the same $k$ on both arms for equal speeds, or multiply it by $\sqrt{15/7}$ on the reflected arm. Both choices retain W’s actual launch bracket, the eight identical local waits and all signed record orders. They differ in the epoch assigned to V relative to W on the two records. Immersing the two openings in a common synchronized chart would supply that extra constraint. The [three-clock gravity experiment](../../../../../../../../../../source_cone_geometry/free_release/source_motion/live_ruler/motors/optical/README.md) measures a distinct route.

### A discriminating comparison and the mass implication

Keep the W and V clocks running through both source choices and match each W command to its V receipt. V’s inter-receipt interval minus W’s inter-issue interval then measures $\Delta a$ without a shared epoch, given their relative rate. Independently powered graduations and comparable original coast and detector records would be needed for this test. The [continuous two-clock comparison](continuous/README.md) executes this test with an independently paid V clock. The existing [final-payer control](../../final_contact/README.md) bounds the last registration on separate exposures.

With errors at most $e$ on the difference of $K-A/2+(p-u)/2-D$ and $z$ on the change of $a-b$ around zero, $|\Delta F|\le e+z/2$. If $F_d\ge g>0$ is independently established and the coast work lengths describe free travel, equal route lengths then give $v_d/v_r\le 1+(e+z/2)/g$. Only the **upper** error on $\Delta F$ matters for an upper exclusion. For example, an upper error below $(\sqrt{15/7}-1)g$ excludes the illustrative incident rest energy $E/4$ at returned energy $E/3$ on the relativistic mass shell.

At exactly equal free speeds, the same shell for one particle at two different positive total energies forces zero rest mass. [Mass-shell and recoil implications](../../repeated_return/RecoilCycle.lean) Using that implication here needs an independent energy change, continuity of the incident projectile through X and V, a timing calibration across the two openings and free propagation on the measured ruler. S can pay the first marked detection with its motor budget. A receipt identifying the light source alone supplies no measurement of the projectile’s outgoing energy.

Run `python3 -IBS read.py` for the finite comparisons and `python3 -IB acquire.py` for the native replay of both new optical returns on both collars.
