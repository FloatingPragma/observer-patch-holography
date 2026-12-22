# Two product readings certify the polarization after free release

Two endpoint observers can establish the entire contact premise of the OW-04 stability theorem with two comparisons. They check that returned labels agree with independently chosen launch labels. On fresh material they check that a superposition of those labels returns to both launchers. Both joint success probabilities are **1 on all 120 native settings**. Consequently, on every common sequence of bookings of the registered cell, the terminal SWAP-plus probabilities are **1 at the launch address and 2/3 at each of the eleven host addresses**. The compared copies can undergo arbitrarily many bookings when the contact probabilities are exactly one. [Outcome tables](results.json) · [Signed source and previous release theorem](../independent_release/README.md)

Each setting uses nine equally likely pairs of ordinary local labels and one additional product preparation. Each observer uses two detector settings. The compared records contain the launch labels, the returned labels and the two yes/no superposition clicks. Sector loss and orthogonal returns count as failures. The data file gives conditional probabilities from the executable law evaluated to twelve decimal places. The exact unit returns also follow algebraically from the occupied local turn and its independent Rodrigues decoder. The result concerns a shared booking history, the first triplet at all twelve ports, independent copies of the material and a service whose response at a setting repeats across bookings. [Protocol](DESIGN.md) · [Native channels and independent decoder](../independent_release/channel.py) · [Acquisition](measure.py)

## The two comparisons force the contact

Let \(d=9\) be the dimension of the joint occupied input. Let \(J\) be the calibrated isometric embedding that applies the known turn at both ports, and write \(|j'\rangle=J|j\rangle\). Allow the actual pair service to be any trace-preserving quantum operation, including leakage and interaction with an environment. Its isometry \(V\) maps each input into the output and an environment. Let \(F_Z\) be the joint label-return rate and \(p\) the joint superposition return. Set \(|s\rangle=d^{-1/2}\sum_j |j\rangle\); both launchers make this state from local superpositions.

1. For each input label form the environment component \(v_j=(\langle j'|\otimes I)V|j\rangle\) of a successful return. Define \(V_0|j\rangle=|j'\rangle v_j\). The sum of squared lengths of the discarded columns is exactly \(d(1-F_Z)\), including leakage. Hence \(\|V-V_0\|_{\mathrm{op}}\le b=\sqrt{d(1-F_Z)}\).
2. The projection of \(V|s\rangle\) onto the correct output \(J|s\rangle\) has norm \(\sqrt p\). Normalizing its environment component gives a unit vector \(\eta\) for which \(\|V|s\rangle-J|s\rangle\eta\|=r=\sqrt{2(1-\sqrt p)}\). When \(p=0\), any unit \(\eta\) works.
3. Orthogonality of the \(|j'\rangle\) gives \(d^{-1}\sum_j\|v_j-\eta\|^2=\|V_0|s\rangle-J|s\rangle\eta\|^2\le(b+r)^2\). The largest column difference of \(V_0-J\otimes\eta\) bounds its operator norm with equality because the output columns have orthogonal system labels. Adding back the discarded columns bounds \(\|V-J\otimes\eta\|\) by \(b+\sqrt d(b+r)\).

Tensoring with a spectator leaves this operator norm unchanged. For any purified input, the trace distance between the two output density matrices is bounded by the norm difference of the corresponding purified vectors. Discarding the environment can only reduce that distance. The single-contact half diamond distance is thus bounded by

\[
 \delta=\min\left\{1,\;(1+\sqrt d)\sqrt{d(1-F_Z)}
                  +\sqrt{2d(1-\sqrt p)}\right\}.
\]

If both readings are one, \(\delta=0\). This fixes what **every** later observer can read on the occupied input, even when the two ports are correlated with the rest of the board. The finite OPH contact telescope bounds any terminal two-copy probability shift by \(2n\delta\) after \(n\) bookings on the given tape. In its hybrid comparison insert each imperfect contact on the ideal previous input, which remains in the measured domain. Subsequent actual contacts contract trace distance even if the imperfect output leaked. The signed source is initially pure, every host is tracial and the ideal turns preserve these two purities. The local two-copy SWAP reads \((1+\operatorname{tr}\rho^2)/2\), yielding the stated terminal readings and the unique \(5/6\) address threshold. [Machine-checked telescope and terminal inequalities](../independent_release/ReleaseBound.lean) · [Launch and terminal readouts](../independent_release/flight.py)

## What each detector resolves

| Contact at the same active seam | Joint label return | Joint superposition return |
| --- | ---: | ---: |
| Native paired service | 1 | 1 |
| Always exchange addresses | 1/3 | 1 |
| Exchange with probability 1/4 | 5/6 | 1 |
| Coherent half exchange | 2/3 | 1 |
| Reverse the phase of one joint label | 1 | 49/81 |
| Transfer the left output to the other triplet | 0 | 0 |
| Erase to independent tracial material | 1/9 | 1/9 |

An address exchange passes the superposition test with certainty. A joint phase change passes every label test with certainty. The two readings discriminate both alternatives. The first triplet and independently calibrated detector axes are common to all arms. The numerical regression also checks dilations with leakage, correlated noise and a reference retained by a third observer. [Complete control table](results.json) · [Independent probability and dilation checks](test_readings.py)

These tests certify the nominated contact. Other local rotations can also preserve the pure-versus-tracial terminal readings. Conversely, exchanging or erasing material can change the reported address, as the terminal controls show. [Address and erasure controls](../independent_release/README.md) · [Persistence of moving material](../mobile_witness/README.md)

## Counting uncertainty and release scope

With \(2^{33}\) independent trials per reading per setting and zero failures, a one-sided exact binomial limit with a Bonferroni allocation of \(0.01/240\) gives a simultaneous 99% upper failure rate of \(1.17415\times10^{-9}\) in each bank, rounded up. The contact bound is **0.0005140** and the two-copy drift through 150 bookings is **0.15420**, both rounded up. For the ideal enrolled source this gives a home probability above **0.84580** and every host probability below **0.82087**, on opposite sides of \(5/6\). These are sampling forecasts. No counts from this proposed instrument or the sealed future flight were acquired. A real application adds bounds on preparation and reader bias to the two failure-rate limits, propagates the launch intervals and allocates joint confidence to those calibrations too. The archived source-sector and initial-scan measurements show that propagation for the existing release. [Forecast calculation](measure.py) · [Archived launch uncertainty](../independent_release/flight.py)

The separate two-laboratory forecast uses the **actual archived simulated launch counts** for all 120 source lots. The allocation for simultaneous 99% coverage is 0.005 for the scans, 0.001 for the input sector and 0.004 for 480 hypothetical contact banks. A zero-miss bank of \(2^{33}\) per reading gives bounds of 0.82268 at home and 0.84978 at the hosts after 150 bookings, permitting an unresolved address. With \(2^{34}\) per bank, the home lower bound is **0.87131** and every host upper bound is **0.80115**, rounded outward. The smallest equal-sized zero-miss bank that crosses the threshold for this particular bound and allocation is **10,581,617,748** trials. This is a design cost for repeating the certificate with product stocks. The previously archived entangled calibration already certifies the original finite release. [Archived launch counts](../independent_release/records.json) · [Forecast and adjacent bank sizes](results.json)

This calibration closes the operational endpoint premise on the selected native implementation. It uses the two-port law from the nominated source and the earlier single-register decoder. The origin of the original endpoint choice and the upstream timing of the historical experiment have separate documentary tests. [Source history](../source_history/README.md) · [Full-credit release checklist](../../release/row_04/CHECKLIST.md)

Run from the repository root.

~~~sh
.venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_04.two_readings.measure --check
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_04/two_readings
~~~
