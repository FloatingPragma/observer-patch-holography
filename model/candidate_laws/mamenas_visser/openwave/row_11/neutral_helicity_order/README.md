# Reversing the neutral helicity reverses the orbital daughter order

Both simulated stations at both USB levels read **2 → 1 → 0** with the upper circular neutral emission and **0 → 1 → 2** with the lower circular control. These directions survive selecting the same far charge arrival and giving all eight sign words equal weight. Recording the incoming route before the last contact removes the observed directions. Two strict adjacent inequalities fix each measured orbital order by the finite direction theorem. An identification that uses this order alone would assign opposite ranks when the incident neutral preparation changes. All three target masses were held out. [Design](DESIGN.md) · [Count records](records.json.gz) · [Finite direction implication](../../observer_metrology/electron_roles/DaughterOrder.lean)

The stations independently heralded each circular parent line on the same 240 sphere donors, with 70.7–93.5 billion admitted simulated parents per station, level, line and setting. The upper admission reproduces the actual retained neutral emitter. The lower circular control uses the same two-port instrument with the independently calibrated conjugate neutral line. Both source gates admit one half of starts. A separate fresh detector bank reads only the sector word and comparison signs. An independent daughter bank reads the last orbital as well. The replay checks that their exact site probabilities agree. The final mark word minus the starting word gives the signed material transfer in mark units. [Held archive and refusals](../held_daughter_order/README.md) · [Circular standards and transfer calibration](../../row_09/native_energy_transfer/README.md)

| Compared records | Simultaneous 99% bound across the stations and levels |
| --- | --- |
| Smallest of the four adjacent arrow margins on coherent arrival, per admitted parent including neutral refusals | Above 0.0102 percentage points |
| Smallest adjacent margin on coherent arrival after equalizing the sign-word frequencies, conditional on the same far mark | Above 0.1417 percentage points |
| Fixed axial parent, lower daughter on the two-minus then plus word at the far mark | Difference above 0.0334 percentage points per admitted parent |
| Fixed axial parent, complete signed sector census | Differences below 0.00243 percentage points per admitted parent |
| Fixed circular parent 0, far mark on the plus, minus, plus word | Difference above 0.0862 percentage points per admitted parent |
| Far mark with all signs summed, any held parent or arm | Differences below 0.00255 percentage points per admitted parent |

The two-sided Hoeffding budget uses the admitted parent denominators for joint frequencies and the actual far arrivals within each sign for the equal-weight comparison. Each equal-weight interval is the average of the eight within-sign intervals. Both the original and equal-weight flagged comparisons leave every daughter ranking possible. The finite all-sign far rate is $3/16$ on either arm, including the one-half source admission. Thus the endpoint count alone cannot report the helicity effect. Signed routes can distinguish the two neutral preparations for the circular parents, while the axial parent requires a daughter read. Equal sign weighting shows that reweighting the measured transfer histories alone cannot explain the orbital order. [Exact instruments and analysis](measure.py)

The full replay checks conjugate covariance of every face outcome. Complex conjugation exchanges neutral lines 2 and 0 and charged labels 2 and 0, fixes the axial line, and commutes with the real booked operations. Hence the lower neutral's joint law is the upper law with parent and daughter labels exchanged, keeping each contact sign and sector location. The axial parent is fixed by this permutation. Marginalizing the daughter gives exactly equal axial-parent signed sector laws, although the joint daughter laws differ. The recorded-route control makes the complete joint laws agree for these two neutral inputs. These results apply to the supplied orbital and sector readers. A physical species assignment still needs a signed current that identifies the independently measured parents and daughters after these controls. [Real-instrument conjugation theorem](../../row_02/charged_recoil/ChargedRecoil.lean) · [Earlier helicity-sensitive receiver](../arriving_tags/README.md) · [Signed current and orbit controls](../../row_24/current_coincidence/README.md)

Read-only replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.neutral_helicity_order.measure
~~~
