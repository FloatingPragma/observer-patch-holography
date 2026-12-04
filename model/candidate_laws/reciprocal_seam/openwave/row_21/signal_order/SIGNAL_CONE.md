# How far can a neutral mark change a receiver's reading?

At exposure one, the chance of any arrival five or more owner hops from a single localized release is below one percent in a bank of 1,048,576 trials. This bound holds at every screen size for the neutral one-stock material Hamiltonian with local bond strengths at most one. Two fresh releases on the 64-owner Level 202 aperture also resolve propagation nearer the source. At exposure eight, receivers at least three enrolled hops away recorded 1,331 arrivals from the disputed sender and 369 from its partner. The same source and receivers give vacuum outcomes when the tag is withheld. [Release counts and bounds](signal-cone.json) · [Aperture and measurement](signal_cone.py)

## What is the receiver distinguishing?

Prepare one electrically neutral weak upper on a declared set of source owners $S$ and vacancies elsewhere. A second preparation uses only vacancies. During flight each selected physical bond runs the common contrast and swap generator with exposure rate $0\le w_e(t)\le1$. Ordinary neutral/vacant services preserve the initial labels and flux. Time $t$ counts common material exchange exposure. A free additional sequence of instantaneous booked swaps could carry a mark outside this exposure bound. Physical full swaps realized by the bond Hamiltonian cost $\pi$. The comparison keeps this cost. The closure claim concerns this fixed one-stock sector. [Physical hand and bidirectional timing](CLOCK_SIGNAL.md)

Let $d(v)$ be the enrolled peer distance from the owner of physical port $v$ to $S$, using the union of permitted gateways during the experiment. Internal ports of the same owner have equal $d$. Project the one-stock output onto all ports with $d\ge r$. Its probability $p_r$ is the greatest possible difference in any local outcome probability between the marked and vacant runs on that entire receiving region. To see this, trace over the exterior. When the marked stock lies outside, the region reads its vacuum. The branches with the stock inside have local occupation one and are orthogonal to that vacuum. Their total weight is $p_r$, and the occupation measurement attains the resulting trace distance. The argument permits mixtures of one-stock preparations. An isolated reference on the source can remain coherent through the evolution.

## Why does the bound depend on gateways and not on the number of ports?

For $\mu>0$ weight the one-stock amplitudes by the diagonal matrix $W_{vv}=e^{\mu d(v)}$. Work on the connected part containing the prepared support. Other components cannot acquire any load. In the generator $-iWH(t)W^{-1}$ the Hermitian part has entries

$$
B_{uv}=-iH_{uv}(t)\sinh\!\big(\mu[d(u)-d(v)]\big).
$$

All diagonal contrast terms and all internal hops drop out. Each physical port has at most one external gateway, a hop with $|H_{uv}|\le1/2$ and $|d(u)-d(v)|\le1$. The nonzero entries of $B$ occur on disjoint pairs, so $\|B\|\le\sinh(\mu)/2$. The derivative of $\|W\psi(t)\|^2$ is at most $\sinh(\mu)\|W\psi(t)\|^2$. The initial weighted norm is one. On the receiving region the weight is at least $e^{\mu r}$. This gives the dimension-independent result

$$
p_r(t)\ \le\ \inf_{\mu\ge 0}\exp[-2\mu r+|t|\sinh(\mu)] .
$$

Tensoring this proof with an identity handles an isolated reference. For $r>|t|/2$ the minimizer is $\operatorname{arcosh}(2r/|t|)$. Outside any line $r=v|t|$ with $v>1/2$ the per-launch influence probability decays exponentially in $|t|$. This is an upper cone in owner hops per exchange exposure. Its tail remains finite at each nonzero exposure. An asymptotic group velocity or a physically calibrated light speed requires a separate measurement. The estimate applies to a finite set of owners independently of the size of its exterior. Those owners may have different mouth triples or missing enrollments.

The instantaneous mean-distance current also obeys $|\partial_t\langle d\rangle|\le1/2$. Apply the same disjoint-pair estimate directly to $i[H,d]$. A coherent current test on the rank-43 seam checks sharpness of this local constant. Prepare amplitudes $(1,\pm i)/\sqrt2$ at its two mouths with $d$ measured from the first owner. The receiving-mouth probability is $(1\pm\sin t)/2$. Opening the seam for $\pi/6$ gave 262,589 and 786,185 arrivals, against a half-load initial probability in both arms. At $\pi/2$ the readings are zero and 1,048,576. The initial slope can attain either sign of $1/2$. This two-owner source tests the current constant; the distant-shell probability bound assumes its own initial support $S$.

## What do the two Level 202 source releases show?

Close the aperture at the 64 physical owners in the two-cut radius-six deposit. Keep all 30 interior bonds per owner and all 70 mutually enrolled gateways inside that boundary continuously open. Each run prepares one neutral stock at the actual rank-43 mouth of one of the disputed owners. Its partner is the reverse launch. The archive supplies the reciprocal aperture and the mouth labels. These acquisitions use new stocks and a common material exposure. Direct sparse evolution on all 768 physical ports supplies the complete terminal probability on each owner. Each independently seeded shell bank asks whether the owner of the recorded terminal stock lies at least the registered distance from its source. [Authenticated boundary](ARCHIVE.md) · [Independent weighted-generator and count checks](test_signal_cone.py)

| Exposure | Held shell | Source 1597151117 | Source 1597151114 |
| ---: | ---: | ---: | ---: |
| 1 | At least one hop | 231,909 | 231,478 |
| 2 | At least two hops | 360 | 199 |
| 4 | At least two hops | 12,739 | 6,485 |
| 8 | At least three hops | 1,331 | 369 |

Each bank has $2^{20}$ launches. At exposures $1/4,1,2,4,8,16$, the first radii where the analytic ceiling bounds the chance of **any** count at one percent are respectively $4,5,7,9,12,18$. The calculation uses the union bound across launches and includes the simulated counter's half-bin error on its $2^{32}$ probability ruler. The theorem applies beyond the particular 64-owner aperture at those radii. The numerical shell banks use its actual finite boundary. The observed one-stock range and current do not supply a Lorentz-invariant action, a boosted ruler or a speed bound shared by all fields and preparations.

Run both experiments from the repository root.

~~~sh
python -B -O -m model.candidate_laws.reciprocal_seam.openwave.row_21.signal_order.clock_signal --verify
python -B -O -m model.candidate_laws.reciprocal_seam.openwave.row_21.signal_order.signal_cone --verify
~~~
