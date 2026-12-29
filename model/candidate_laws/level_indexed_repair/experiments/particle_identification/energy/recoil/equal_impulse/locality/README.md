# How far apart are the two records that could change the recoil balance?

**A guide reaction that depends on arbitrary local histories cancels between the one- and two-unit targets throughout a 39-contact radius in both matched-donor controls.** On the original complete Level 202 preparation, the target starts at 2027, its optional companion at 2026. The incident donor is 1835 or 1875. In the two controls the same target and driver are released in either order and the first release clears before the second. The comparison uses the actual ordered books, bilateral payments and local admissions at each station. [Collision and independent arrival pilot](../README.md) · [Serial controls](../support/README.md)

### 2a, 2b · A sharp locality bound

Take the difference between hit and control with a companion, then subtract the same difference without it. The table gives the **first** radius at which an arbitrary function of the records in one ball can have a nonzero four-flight difference. Radius counts available ordinary working contacts on the complete Level 202 register graph, including unused doors. It supplies no clock or mechanical length.

| Driver | Driver absent | Driver absent, arrival pilot present throughout | Target released first | Driver released first |
|---|---:|---:|---:|---:|
| 1835 | 38 | 38 | 40 | 40 |
| 1875 | 41 | 39 | 41 | 40 |

For each comparison the actual books split the affected stations into two disjoint sets. In one set only the collision setting changes a reading. In the other only the companion changes a reading. Everywhere else the four readings agree. Any ball missing either set has exactly zero four-flight difference for **every** function of its books, including nonlinear functions of all their past events. The same holds for sums of such functions with arbitrary station-dependent gains.

The [checker](read.py) searches outward from the entire first set through all working doors to find the nearest member of the second. The minimum radius equals half that distance rounded up. At a midpoint, the indicator for the two actual double-hit pages together gives the four readings (1,0,0,0). For instance, with driver 1835 and the target-first control, the nearest pair is fork 1896 and catcher 2003, **79 contacts** apart. The two registers at the collision home itself are 81 contacts apart through working doors on this arm and 85 on the other. The midpoint witness is a possible pooled report. No such report was exchanged during the flights.

There is also a cutoff independent of radius. Joining every paid issue to its receiving page gives two disconnected components on the double exposures and one on the single exposures. The signed histogram of **entire labelled components** is exactly zero in all eight comparisons. Thus any account additive between disconnected paid histories cancels, however far its response reaches within one such history.

### What this buys for impulse

If the guide's mechanical reaction is additive on these disconnected histories, identical calibrated driver recoil and total momentum balance imply equal **net target impulses** for the single and double shots. The books establish the cancellation for that class. They leave the directional gain of the driver's recoil and any mechanical interaction joining the two histories open. The two separated target catches already explain the double's half-sized mean exit shift. This does not measure an elementary rest mass. [Live guide impulse alternatives](../support/during/SPLIT.md) · [Calibrated velocities and impulse on a separate mounted packet](../../../rest_pair/isotope/spatial/differential_recoil/free_coast/two_packets/README.md)

Run `python -IB read.py` in the project environment to verify the eight comparisons from their archived books.
