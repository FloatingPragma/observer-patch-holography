# Could the caller's modular clock explain the changing echo times?

On the ordinary bounded Level 202 opening, S twice recorded a long return with a shorter one in between. A fourth return was short again. The optical date of a receipt could change nonlinearly along S’s modular clock. Even giving that clock an arbitrary rate, origin and choice of interval leaves the four returns incompatible with one fixed optical return of the type below.

| Caller S issued during credit | T first confirmed exactly that S credit on its receipt | S first confirmed exactly that T receipt on its receipt | Elapsed interval in S’s receipt units |
| ---: | ---: | ---: | ---: |
| 21 | 48 | 257 | 235–236 |
| 450 | 97 | 552 | 101–102 |
| 460 | 99 | 572 | 111–112 |
| 564 | 106 | 643 | 78–79 |

The intervals alternate around **106.5**. Even the closest high and low intervals are nine caller ticks apart. The two incoming payers at T and S agree across these four distant trips. Payer identity fixes the final contact on each leg. The interior route and the time spent forwarding can still vary. Each interval allows S to send anywhere between acquiring the stated credit and acquiring its next credit. T's rate and its handling time are unmeasured. The reports use exact positive stamps in both directions. Their delivery can involve many payments. [Endpoint books and stamp matcher](../README.md)

### Which clock and which motion does this test?

Suppose equal increments of S’s receipt count represent equal increments $j$ of its own one-interval modular flow. In the gravity paper’s vacuum interval construction the half-line coordinate undergoes a dilation. For a bounded interval $(a,b)$ this coordinate is $(t-a)/(b-t)$, where $t$ is a reconstructed optical date. Consequently $t(j)=(A+Bz)/(C+Dz)$ with $z=\exp(\kappa j)$, including an arbitrary origin in the coefficients. The half-line clocks are included. We allow $\kappa>0$, $BC-AD>0$ and any finite branch with $C+Dz\ne0$. Reversing the exponential parameter can be absorbed by replacing $z$ with $1/z$ in the coefficients. A constant affine clock is a separate limit. The repair has yet to establish this physical optical clock for the enrolled receiver. [Interval clock and its hypotheses](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2132)

**A constant positive optical delay.** Let $F(j)=t^{-1}(t(j)+d)$ for fixed $d>0$. Write $V(j)=1/t'(j)$. It is convex, since it equals $(C^2e^{-\kappa j}+2CD+D^2e^{\kappa j})/[\kappa(BC-AD)]$. Differentiating gives $F'=V(F)/V(j)>0$ and $F''=F'[V'(F)-V'(j)]/V(j)\ge0$. The elapsed receipt duration $F(j)-j$ is therefore convex, so a middle value cannot exceed both flanks. A decrease is possible with $t=z/(1+z)$ and $d=1/10$. At $z=1/4,1,4$, the exponentials of the three durations for $\kappa=1$ are $12/7,3/2,9/4$. The middle duration is shorter. For an affine clock a constant optical delay gives a constant receipt duration.

**A more permissive fixed return.** Allow any increasing projective map from issue to return in optical dates on a single continuous branch without a pole. This includes an affine map of optical time with unknown slope and offset. Examples are a fixed path with fixed optical delay or a comoving echo with fixed proper turnaround in an ideal exponentially expanding flat chart, using conformal time. Conjugating by the clock map gives $z_{\rm ret}=(a+bz)/(c+dz)$ with $z_{\rm ret}>0$. A duration equal to any one threshold $h$ requires

$$a+(b-e^{\kappa h}c)z-e^{\kappa h}d z^2=0.$$

Four ordered duration windows strictly alternating above and below $h$ require at least three crossings. A quadratic allows at most two distinct roots unless it vanishes identically, in which case every duration equals $h$. The [finite certificate](FourReturns.lean) proves the equivalent alternating-sign obstruction directly. With an affine clock the fixed-duration equation is likewise at most quadratic in its issue date. All cases require a single return map throughout. Erasing the transmitted source bit leaves both entire sets of endpoint stamps intact, including each violation.

### How often do the books resolve it?

The [reader](read.py) compares every eligible group with the same two incoming payers, using explicit error intervals. “Peak” gives the largest excess of a middle interval’s lower end above both neighbouring selected intervals’ upper ends. “Alternation” gives the widest gap between two high and two low intervals in alternating order. All values use each panel’s own caller. Zero means the test lacks a positive witness.

| Panel | Exact returns | Peak | Alternation |
| --- | ---: | ---: | ---: |
| Bounded Level 202, depth 95 | 27 | 9 | 9 |
| Bounded Level 202, depth 5 | 102 | 3 | 3 |
| Whole Level 0, depth 5 | 3 | 0 | 0 |
| Whole Level 1, depths 5 / 11 | 153 / 22 | 3 / 1 | 3 / 1 |
| Whole Level 2, depths 5 / 23 | 293 / 78 | 7 / 2 | 7 / 2 |
| Whole Level 3, depths 5 / 47 | 175 / 206 | 2 / 5 | 2 / 5 |

The previous study fixed the endpoint choices and acquired these panels. We selected this clock test and its strongest examples after examining the archives. On Level 0 even four unmatched returns are unavailable. Calibration drift outside one modular interval, changing transit or changing service can account for the other records. The next comparison would independently bound the relay variation on the same route. The current readings establish no gravitational delay, cosmological contraction or failure of modular evolution. Run `python3 -ISB read.py` here and `lake env lean /path/to/FourReturns.lean` from the RER Lean project. [Whole-sphere acquisition](../whole.py)
