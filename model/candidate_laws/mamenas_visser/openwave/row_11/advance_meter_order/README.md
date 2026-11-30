# A recorded material advance and a helicity-sensitive daughter

Both simulated stations at USB levels 12 and 13 record an informative intermediate material advance and a helicity-sensitive charged daughter in the same face events. With the partial meter, the two opposite neutral helicities still give opposite circular daughter orders. A sharp advance read removes both orders. These records establish the allowed joint read on the supplied face instrument. All three target masses remained held out. [Design](DESIGN.md) · [Count records](records.json.gz) · [Finite meter implication](AdvanceMeter.lean)

The stations reused all 240 held donor excerpts. They independently requested each circular parent line and retained all preparation outcomes and refusals. Separate calibration banks compare the advance meter's positive indications on known clear and marked ports. In each face event the future terminal port starts clear. A meter indication after the first two contacts describes whether its occupancy has increased by one material mark. Each shot keeps the actual neutral herald, three contact signs, the intermediate indication, the terminal site and its charged orbital. [Helicity input and signed site calibration](../neutral_helicity_order/README.md) · [USB donor excerpts](../held_daughter_order/sources.json.gz)

| Shared records | Coin control | Partial advance meter | Sharp advance meter |
| --- | --- | --- | --- |
| Calibrated gain, nominal | 0 | 0.6 | 1 |
| Finite remaining visibility | 1 | 0.8 | 0 |
| Order with upper neutral | 2 → 1 → 0 | 2 → 1 → 0 | None resolved |
| Order with lower neutral | 0 → 1 → 2 | 0 → 1 → 2 | None resolved |

For the partial setting, the simultaneous 99% gain interval across both levels and stations is [0.59960, 0.60037]. Fix the axial parent, the `--+` comparison word and the same terminal charge arrival. The frequency gap between the helicities for the lower circular daughter exceeds **3.43 percentage points** among positive meter indications and **2.00 percentage points** among negative indications. Each comparison divides by its own observed arrivals. The sharp control puts both gaps below 0.03 percentage points at the same coverage. On the all-sign daughter totals the two adjacent directions survive at partial gain, so the finite direction implication gives each corresponding ranking on this bench. [Direction theorem](../../observer_metrology/electron_roles/DaughterOrder.lean)

## How the measured advance sets the surviving contrast

Let $p$ be the calibrated probability that the pointer correctly reports a prepared sector. The two indications multiply the advanced and unadvanced route components by $\sqrt{p}$ and $\sqrt{1-p}$ in opposite order. The gain is $D=2p-1$. Summing the two recorded indications preserves each separate route probability and scales their shared interference by $V=2\sqrt p\sqrt{1-p}=\sqrt{1-D^2}$. The last contact does not move the middle-port mark. Consequently the unread binary meter interpolates the fully deferred and fully flagged final outcome laws with weights $V$ and $1-V$. This reproduces every terminal outcome in the replay. Propagating the partial gain interval through the finite identity gives a visibility interval of [0.79972, 0.80030]. The separate axial-parent witness counts place the partial-to-coin contrast ratio in [0.6977, 0.9167]. The finite identity explains the exact value and gives zero at sharp gain. The square-root instrument is a specified part of this comparison. [Finite probability identities](AdvanceMeter.lean) · [Exact instrument replay](measure.py)

The intermediate observable is a signed material occupancy change on this supplied face. Identifying physical charged species still requires an independently calibrated species-sensitive current that links parent and daughter identities.

Read-only replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.advance_meter_order.measure
~~~
