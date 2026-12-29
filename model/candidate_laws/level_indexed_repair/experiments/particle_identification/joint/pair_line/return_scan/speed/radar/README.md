# One observer times the launch at J and the science return

Receiver W (32670726) can tell that a prior return from the weighed X delays the round trip. W sends a timing pulse through one door and a pilot through another in the same issuing visit. The pilot reaches J in four payments. J sends it down the previously measured twelve-contact science guide to W, either directly or after the ordinary J→X→J return. W reads the first returning inlet on its own book. Previously, a laboratory grant at J had started the race. Here every payment from W's departure to W's return is on an ordinary local ticket. [Previous race](../README.md) · [Optical weighing](../../../../../energy/rest_pair/optical_x/README.md)

| Preparation | W's first receipt visit with the 16-contact timer | With the 18-contact timer |
| --- | --- | --- |
| Direct | Science and timer | Science |
| Prior return at X | Timer | Science and timer |
| Two extra pilot payments before J | Timer | Science and timer |

Changing only W’s inlet priority exchanges the order of its two receipts at each tie. It leaves the single-inlet outcomes intact. The two extra bilateral payments at X predicted the held tie on the 18-contact reference. With no timer the science-only books reproduce all twelve original issued and received words in both preparations. The acquisition stops at W’s first receipt visit, before W can pay any arriving unit outward. Both circulation senses gave the same result on Level 202 collars 8 and 9. [42 preparations and controls](books.json.gz) · [Native acquisition](acquire.py) · [Independent reader](read.py)

**Two checks on the source of the delay.** Empty the pilot relay K or divert the optical deposit away from X. Without a timer, neither trial produces a receipt at W. With both outputs funded, just the timer returns. In a further control K pays a side neighbour and receives the unit back **before J is reached**, then J releases directly. W makes precisely the same timing comparison as after reflection from X. The local books at K, J and X identify which preparation ran.

**Why stop at the first receipt visit?** Let W continue after the 16-contact timer arrives first. W pays the science-inlet neighbour, which returns a unit to W. The **entire W page through receipt two agrees** on the reflected and blocked-pilot shots. Only the reflected trial also delivers an independent science payment to that neighbour. The second receipt at W alone would wrongly identify science on the blocked arm. [Four continued preparations on both collars](continued.json.gz) · [Independent reader](continued.py)

### Which intervals the observers share (2a and 2b)

W’s pilot issue and its science receipt enclose the actual J→B launch, including on the science-only arm. Within that interval, B's issue to J and B’s following receipt from J bound the turnaround at the source. W, B and J can match the boundary tickets. On the direct trial B→J→B makes two payments. On the reflected trial B→J→X→J→B makes four. Moving the detour to K restores B’s two-payment itinerary while W still sees the later tie. Both elapsed times can therefore be sought on a single observer at their respective endpoints. The number of entries in B’s notebook between those endpoints is zero in all three cases.

Under the gravity team's common stationary flat reconstruction with signal speed bounded by c, the pilot itinerary and science return imply 2 d(W,J) ≤ c ΔW for the direct trial. The return through X implies 2[d(W,J) + d(J,X)] ≤ c ΔW for that preparation. Here ΔW is the elapsed time on **this** W’s clock from pilot issue to science receipt. [Gravity team's range construction](../../../../../../source_cone_geometry/free_release/ow26_closure/retained_source/shell_balance/marker_flights/README.md)

**How this helps the speed measurement.** For each of the direct and reflected trials let w be W's pilot-to-science duration, b the turnaround duration measured at B, and k the conversion from B's elapsed times to W's in one stationary frame. Let a be the pilot duration from W's issue to B's issue to J, and s the remaining science duration from the receipt at B to the receipt at W. These are consecutive parts of the same causal route. If the common pilot and its local response have equal duration on the two trials, then

$$ s_{\rm reflected}-s_{\rm direct} = (w_{\rm reflected}-w_{\rm direct})-k(b_{\rm reflected}-b_{\rm direct}). $$

The turnaround at X cancels. Only a conversion of durations is needed, so the observers can choose independent clock zeros. If a calibrated upper bound on this residual is ε and the direct science duration is at least t > 0 in the same units, the reflected/direct ratio is at most 1 + ε/t. For a measured energy fraction f = 1/3 the competing projectile of rest energy E/4 needs a ratio √(15/7). It fails if ε/t < √(15/7)−1 on a common free coast with receiver delays controlled. [Checked duration implication](RadarCalibration.lean) · [Mass-shell proof](../ReturnSpeed.lean)

**Present evidence.** W has a tested local ordering standard for two nearby radar durations on this optical preparation. B's enclosed interval identifies exactly which part a second clock must time. Sixteen and eighteen label the number of paid contacts on the two independent timer loops. Their physical duration ratio, the W/B rate conversion, preparation-independent pilot latency, the free-carrier assignment and the energy fraction remain to be measured. The equal delay from the upstream detour shows why the W interval alone cannot price X's recoil or supply a one-way speed.

Run `python3 -IBS read.py` for the paid books. Run `python3 -IBS continued.py` for the second-receipt control. In the candidate's native Python environment `python -B acquire.py` reproduces both collars. [Prepared prediction](PLAN.md) · [Timer and pilot routes](guides.py)
