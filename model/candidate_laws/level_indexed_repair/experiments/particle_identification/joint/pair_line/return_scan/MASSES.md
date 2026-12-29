# Weigh the pulse and the target on one returning link

An observer can infer the rest masses of both participants without preparing the projectile at rest or assuming it is light. Send two incident energies into the same free target preparation at rest. In each trial measure the incident and returned **total energies** of the projectile. A backward scatter on that single link suffices. The [paid return experiment](README.md) establishes the ordered contacts. Applying this inverse requires identifying the same projectile, isolating the elastic encounter from the guide, calibrating backward direction in one local inertial frame, and measuring the energies on a common scale. The target can recoil. [Kinematics conventions](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf) · [Lean proof](ReturnMass.lean) · [Exact replay and sensitivity](inverse.py)

### Two incident energies on B

Use units with $c=1$. Write $\mu$ for the projectile rest mass, $M$ for the target rest mass, $b=\mu^2$ and $k=(M^2+b)/(2M)$. For incident energy $x$ and returned energy $z$, the mass shells give

$$xz=b+k(x-z),\qquad z=f_k(x)=\frac{kx+b}{x+k}.$$

To derive this, let $p>0$ and $q<0$ be the signed incident and outgoing momenta. The target gains energy $x-z$ and momentum $p-q$. The two mass shells yield $(x+M)(x-z)=p(p-q)$ and $p^2-q^2=x^2-z^2$. Eliminating $q$ gives the displayed relation. The signed outgoing momentum is $p(b-M^2)/(2Mx+M^2+b)$, so a genuine backward return selects $M>\mu$.

On a fresh target let the first trial be $x\to z$ and the second $v\to w$, with $x>v>\mu$. Each energy refers to the beam at that target. The difference in losses $D=(x-z)-(v-w)$ is positive since $0<f'_k(E)=(k^2-b)/(E+k)^2<1$. Then

$$ b=\frac{vw(x-z)-xz(v-w)}{D},\qquad k=\frac{xz-vw}{D},\qquad M=k+\sqrt{k^2-b}.$$

The same loss contrast $D$ is the difference between B’s two recoil kinetic energies. A lower incident energy must give B less recoil. On the example below its direct recoil would be $x/2$, and its recoil after A would be $x/12$. A target detector giving the same reading in both arms, with any single-valued conversion to recoil energy, must miss at least one of these two example energies by $5x/24$. A separate measurement of the released target’s motion could resolve the difference.

Two energy measurements on each trial can therefore determine the mass of the incident excitation and that of B. A prior reflection from A can provide the lower input. Measure $v$ again where it enters B if the intervening guide can give or take energy. A comparison over the two incoming beams must establish a common projectile mass and a reproducible target class. Averages from unmatched populations cannot be entered as though all four energies belonged to a single class.

**A held prediction.** Suppose A and B separately return energies $y=x/3$ and $z=x/2$ from one common input. On the serial A-then-B arm also establish $v=y$. A massless projectile predicts **$w=x/4$**, because its reciprocal-energy increments add. Conversely this exact reading forces $\mu=0$, $M_A=x$ and $M_B=2x$. A projectile with $\mu=x/4$ can fit both individual readings on other target masses and predicts **$w=17x/58$**. Equality of the final energy on reversing the order of A and B alone cannot choose between these alternatives. The maps $f_k$ commute even for a massive projectile.

For finite precision, normalize $x=1$. For a scatter with outgoing energy $r$ and cosine within $\delta$ of $-1$, its exact backward energy lies in $[r(1-\delta),r]$ on this branch. In fact $(E+M)r-ME-b+p\sqrt{r^2-b}=p\sqrt{r^2-b}(1+\cos\theta)$, and the left side rises with slope at least $E+M$. If the measured $v,z,w$ are each within 0.001 of $1/3,1/2,1/4$ and both B cosine errors are at most 0.001, outward bounds give **$\mu/x<0.056$ and $1.971<M_B/x<2.024$**. These are example instrument resolutions. Uncertainties from target motion, guide work and energy calibration would also enter the intervals.

### A common energy zero can be measured

Suppose a calorimeter’s reading is $X=c+gE$ with one positive gain $g$ and an unknown common offset $c$. Its output on a backward return obeys

$$ Y=\frac{uX+\beta}{X+t},\qquad u=gk+c,\quad t=gk-c,\quad \beta=g^2\mu^2-c^2.$$

Use three equally spaced input readings $X_0<X_1<X_2$. Write $d_1=Y_1-Y_0$ and $d_2=Y_2-Y_1$. The decreasing positive slope requires $d_1>d_2>0$. Then $t=(X_2d_2-X_0d_1)/(d_1-d_2)$, and differencing $(X+t)Y=uX+\beta$ gives $u$ and $\beta$. The observer has recovered the energy zero $c=(u-t)/2$, the squared projectile mass in detector units $\beta+c^2$, and the target parameter $(u+t)/2$. Absolute energy units require a gain. Ratios do not. A fourth input tests the same fitted response. This use of three inputs requires an independently established affine transfer and a resolved change in slope.

Monotonicity alone cannot suffice, even with every possible sequence of perfect returns. In a massless account index incident energies by $E_n=1/n$ and let a target of mass $2/a$ advance the index from $n$ to $n+a$. An alternative assigns projectile mass 1, energy $(2^n+1)/(2^n-1)$ and target mass $(2^{a/2}+1)/(2^{a/2}-1)$. Substitution gives exactly the same index change for every $n,a>0$. The two scales have the same ordering. For $a=2,4$, the two target mass ratios are 2 and $9/5$. Thus even an unlimited catalogue of these returns leaves different particle spectra compatible with a freely chosen nonlinear energy calibration. An independently calibrated comparison of deposited energies supplies information a count of routes cannot.

### A held test for the charged leptons

Once the radiation and charged target assignments have been tested, tune the common line until the candidate muon returns half the incident energy. Under the massless elastic law this sets $2E=M_\mu$ in the target frame. On the terrestrial spectrum the same input should return energy fractions **0.004813, 0.500000 and 0.943876** on the candidate electron, muon and tau respectively. These forecasts use the measured terrestrial masses as external design inputs. The Level 202 records do not yet yield those fractions. Charge, spin and the electromagnetic field assignment are independent parts of identifying these species. [Measured lepton masses](https://pdg.lbl.gov/2025/tables/rpp2025-sum-leptons.pdf) · [Joint field and lepton test](../../weak_weights/LEPTON.md)

The [guide-work control on the weighed optical catch](GUIDE.md) identifies a return paid by a later grant even when every exterior paid book agrees after two grants.
