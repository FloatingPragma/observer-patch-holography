# Can the same observers date a collision, measure distances and weigh the two bodies?

At U = 32676884 on a bounded Level 202 opening we have the date of a hit on U's own clock, the measuring stations it can reach, and two recorded exits. **We can measure a mass ratio from two labeled elastic recoils if their straight tracks pass the range tests below. Applying the tests to the actual paid contacts rules out that identification at U.** The ambiguity here has an experimental resolution. Changing an assumed mass cannot rescue this detector.

### U's notebook and the three flight directions

F = 32676979, W = 32676887 and P = 32676891 are U's neighbours. On matched copies of the [two-deposit experiment](../README.md), select every shot in which the two exits both lead away from the inlet. The local credit counts incoming receipts. The other parties record the corresponding transfers. Both receiving priorities give the following table. The native acquisition also reproduced the books on both physical collars.

| Incoming payment | U's credit before → after | U's two outgoing payments | Additional receipts at U between the two issues |
|---|---|---|---:|
| P → U | 2 → 3 | F, W | 0 |
| F → U | 3 → 4 | W, P | 0 |
| W → U | 4 → 5 | P, F | 0 |

These are separate preparations. Zero additional receipts dates the issues on the same local credit. A finer clock could resolve an interval between them. The OPH physical clock belongs to U's modular flow. Its rate relative to this receipt counter is a calibration. [Clock specification](../../../../../SPEC.md) · [Bilateral records](../books.json.gz) · [Reader](read.py)

**One distance the observers can measure today.** On the four-station network the shortest paid relay from U to each spoke takes one contact. Between any pair of spokes it takes two through U. Both directions of all six pairs occur in the books, and no two spokes share a direct contact. A fresh marker on a paid input to each inlet tests whether those routes can carry information. With the marker present, both other spokes read its bit after the inlet paid U. Erasing the bit preserves both receiving doors. Blocking the inlet after it received the bit leaves U's first exit payable, yet neither outlet receives the bit. Thus the two-contact range is attainable for distinguishable signals in this apparatus. The outside marker supplies the initial alphabet and the gates select the transfers. [36 source-on, erased and blocked exposures](bit-books.json.gz) · [Native replay](transmit.py) Treating those lengths as straight ranges in a local inertial laboratory gives an independently testable prediction. For any three vectors from U,

$$
\sum_{i<j}\lVert v_i-v_j\rVert^2
=3\sum_i\lVert v_i\rVert^2-\lVert v_1+v_2+v_3\rVert^2.
$$

The proposed ranges give 12 on the left and at most 9 on the right. In any dimension, even allowing each of the six ranges the same fractional tolerance, the tolerance must be at least $(2-\sqrt3)/(2+\sqrt3)$, about **7.18%**, before this contradiction can disappear. The bound is sharp for this metric, using an equilateral triangle centered on U. Curved routes, distinct effective stations or a different optical ruler are possible. [Independent longer-route survey](../catchers/README.md)

In matched copies of this same target preparation, caller and mirror also exchanged a timed question in both directions. The caller recorded one further receipt whether its mirror took zero or four intervening receipts. Nine alternating rounds with independently designated pilot payers constrain their period ratio to $8/9<r<9/8$ if both periods are steady and transfer between directions. Equal periods fit. One echo fits within a single caller pilot period, giving an upper bound on travel plus handling. The timing supplies no positive lower bound on a physical length. [Reciprocal pilot measurements](../clock_range/README.md)

### Weighing two freely recoiling bodies from range ratios

Use a repeating beam and prepare the same target at rest for two isolated elastic collisions in one local inertial laboratory. Identify the scattered projectile P and the recoiling target T independently. For each event measure six straight ranges between the collision vertex V, an upstream beam marker S, and a marker on each outgoing coast. All four positions must be reconstructed in the same laboratory rest frame. Include turnaround and clock-rate calibration in the range errors. Station labels, or extra measurements to compensate changing stations, are required to match a crossing to its marker. An independently measured beam energy or an absolute metre is unnecessary. The two shots do require the same incident energy and particle species.

Let $\theta$ be the projectile's angle to the incoming beam and $\phi$ the target's recoil angle. Their transverse directions must be opposite and nonzero, and $0<\phi<\pi/2$. For each shot compute $x=\cot^2\phi$ and $y=2\cot\phi\cot\theta$. The reader computes these quantities from the six **squared** ranges by dot products and checks the track plane and the opposite sides. All common length units cancel. Select two different $x$ values. Write the unique line through the two readings as $y=A+B x$. In units with $c=1$ the projectile-to-target mass ratio is

$$
\frac{m}{M}=\sqrt{1+AB}.
$$

To derive it, work in the center-of-momentum frame. Write $\rho=E_m^*/E_M^*$ and let $\gamma$ be that frame's boost relative to the laboratory. The target initially rests in the laboratory, so $p^*=\beta E_M^*$. For a projectile scattering angle $\chi$ in the center-of-momentum frame, boosting the two outgoing momenta gives $\cot\phi=\gamma\tan(\chi/2)$ and $\cot\theta=\gamma(\cos\chi+\rho)/\sin\chi$. Thus $A=(1+\rho)\gamma^2$, $B=\rho-1$, and the two mass shells give $1+AB=m^2/M^2$. Require $B>-1$, $A>B+2$ and $1+AB\ge0$. Each further independent pair has a predicted $y$ at its observed $x$. Carry range errors and ambiguous labels through every fit. Unresolved differences in $x$ cannot fix the slope. One mass or energy standard sets the common absolute scale. [Particle Data Group kinematics](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf) · [Lean checks of the line and mass identities](Angles.lean) · [Four-shot method with unlabeled exits](../README.md)

**Positive control.** The range reader recovers $m/M=1/2$ from the first two synthetic shots and predicts both a forward and a backward projectile angle. Changing the third track fails. An independent generator boosts four scattering directions for each of six different projectile rest masses, including zero. Each two-shot fit predicts its remaining angles exactly. These are instrument checks. All Level 202 readings in the table above come from separate native receipts.

### Could a better angle calibration rescue these particular exits?

Even discarding the contact lengths entirely, the three measured inlet/outlet combinations test every assignment of fixed reciprocal unit bearings to the doors. Assume a target initially at rest, two bodies retaining their rest masses, no unrecorded impulse or energy, nonzero outgoing momenta, and straight tracks following the door bearings. Allow the beam energy to change across these three preparations. The following exclusion does not require identifying which exit was the target.

* For noncollinear bearings, momentum conservation requires $w_F n_F+w_W n_W+w_P n_P=0$ with all weights positive. If there is no such relation, conservation already fails. Otherwise the bearings span a plane and the weights are unique up to scale. Choose the shot entering by the smallest weight. Its two outgoing magnitudes must each be at least the incident magnitude. Whichever body is the projectile, it could not have lost energy, yet the initially resting target has acquired positive kinetic energy. [Energy inequality](Angles.lean)
* If the bearings are collinear, all three pointing the same way fails momentum conservation. Otherwise two bearings point one way and the third the other. Entering by the lone door requires both outgoing momenta to go forward. Entering by either of the paired doors requires one to go backward. In a nontrivial one-dimensional elastic collision the target goes forward, and the sign of the outgoing projectile momentum is the sign of $m^2-M^2$ at every incident energy. At equal masses it stops. Consequently no fixed pair of masses passes both shots. [Signed one-link kinematics](../../pair_line/return_scan/MASSES.md)

The contact reader resolves every door exactly. Applying the bearing argument to independent measurements with finite angular resolution requires propagating their errors and checking any unresolved collinear or zero-momentum branch. The positive measurement still needed for a native inertial mass is a **freely coasting recoil of the same target**, with straight ranges that pass the common-frame checks. The mass-ratio method permits this test without a calorimeter. Relating such an inertial mass to a source of gravitational acceleration is a further implication.

Run `python3 -IBS read.py` and `python3 -IB transmit.py` here, or run `lake env lean /path/to/Angles.lean` in the RER Lean project.
