# Which coasting speeds would the lepton interpretation predict?

The [two-order experiment](README.md) pairs the same four calibrated *task* readings in all four combinations. Suppose an independent physical calibration maps the two reported task levels to two positive stopping energies $L<H$, identically on the two sides. Suppose each pair has balanced momentum in the measuring frame and the reference has one rest energy $R$. If the three candidate masses actually were the electron, muon and tau, a timing experiment could test the assignment without choosing a conversion from grants to joules or from credits to seconds.

Write $e,m,t$ for the three terrestrial **rest energies** in increasing order. Either matched pair would have candidate mass equal to the reference mass, so $R=m$. This identifies the required mass value of the reference. A different species of the same mass would give the same kinematics. For the crossed pairs the mass shells fix both calibrated work levels relative to $R$:

$$
k=\frac{t-m}{m-e}=\frac{H}{L},\qquad
\frac{L}{R}=\frac{2(t/m-k)}{k^2-1},\qquad
\frac{H}{R}=k\frac{L}{R}.
$$

Indeed the heavy candidate at $X=L,Y=H$ obeys $t/R=k+(k^2-1)L/(2R)$. Substitution reproduces the light mass at $X=H,Y=L$. The required levels are $L/R\simeq0.007337$ and $H/R\simeq0.116618$. This comparison allows a nonlinear calibration of the task readings. The nominal linear one fails the gap test. [Terrestrial inputs, PDG 2026](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

For any body with translational kinetic work $K$ and rest energy $M$, put $u=K/M$. Its predicted coasting speed is $v/c=\sqrt{u(2+u)}/(1+u)$.

| Release | Candidate catcher | Candidate speed / $c$ | Reference catcher | Reference speed / $c$ |
|---|---:|---:|---:|---:|
| A first, equal high works | 33360903 | 0.44494 | 33363974 | 0.44494 |
| B second, equal low works | 32674310 | 0.12047 | 33358343 | 0.12047 |
| B first, low candidate and high reference works | 32674310 | **0.02953** | 33363974 | **0.44494** |
| A second, high candidate and low reference works | 33360903 | **0.99921** | 33358343 | **0.12047** |

The speeds describe the free incoming bodies before stopping, in their pair's centre-of-momentum frame. Each entry is a **forecast from the terrestrial hypothesis**. Neither the number of paid contacts nor a ratio of the raw receipt credits measures these speeds. Allowing each terrestrial mass its quoted one-error range, the heavy candidate's speed lies in (0.02949, 0.02957) and the light candidate's in (0.99920, 0.99922). The [exact interval check](speeds.py) includes the reference ranges as well. These bounds cover input-mass uncertainty alone.

One independent instrument would range the same released body at two identified points of a free coast, using calibrated distances and elapsed intervals in that frame. A dimensionless Doppler comparison is another option if a target promptly reflects light while receding radially at constant speed relative to an inertial pilot. Two reflected pulses then return with interval divided by the emitted interval equal to $(1+v/c)/(1-v/c)$ on that pilot's own clock. The two legs add the same change in range between reflections. Both interval readings must use the same stable local duration standard, with the turnaround controlled and any acceleration or propagation delay accounted for. The existing [two-pulse experiment](../../ranging/doppler/README.md) shows how a change in handling delay can alter this ratio on a different mounting. It supplies no speed measurement for these four products.

**A local timing test at the same contact.** A pays its candidate catcher 33360903 directly in both orders. B likewise pays 32674310 directly. Before each such emission, neither emitter nor its direct catcher has received or issued any earlier science payment. In both orders and with its emitter operating alone, the first cut has identical complete issue and receipt words on that release. The direct catcher's cost of reaching each of its three doors falls from (2,3,4) to (1,2,3), with the same payees, ordinals and local credits in each order. The affordable task detects arrival. These early books and prices cannot distinguish the two proposed speeds of the arriving body at either catcher. The distant branch changes the pairing used to infer them.

If an independent measurement establishes the **same physical flight length** on the same direct link in the two orders, with free coasting in a common measuring frame, the unknown length cancels. At A the matched flight must then take **2.246 times as long** as its crossed counterpart. At B the crossed flight must take **4.080 times as long** as its matched counterpart. These are ratios of physical travel durations, not receipt counts. A comparison that measures these two ratios with the endpoint handling delays controlled could test the lepton interpretation without setting either an absolute link length or an absolute length of a clock tick. [Replay of the early local measurements and speed ratios](speeds.py)

The [paid direct echo](echo/README.md) tests these same two contacts. It changes the time of a handling payment while preserving the emitter’s entire reply book. If the proper path length in one common frame is independently at least $d$ and the coasting speed is at most $c$, the shorter flight lasts at least $d/c$. In the notation of the echo test, $(k-1)d/c>e+b$ would then exclude the forecast ratio $k$.
