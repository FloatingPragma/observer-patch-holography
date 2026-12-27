# Can the same interval reach three contacts?

Experimental Janus Balance, OPH-04 and OPH-09. Janus is the reference candidate and the final law is unknown. Use the [two-home calibration](RING.md) and ask for an endpoint change on a path of four homes. The [pairing bound](SUPPORT.md) rules out copying the two eigenvalues of the earlier path. Require a generator with adjacent interactions only. A distant response by itself is insufficient.

## 1 · Substrate

Use disjoint shortest paths of length three. Visit the endpoints in increasing address order and take the first free shortest path in lexicographic order, reversing the roles on 80 homes. Continue every home through settlement. Open on both outside contacts and then on the middle contact with a fresh shared orientation on each. Let $l,m,r$ be the three products of published masks.

Work backwards from the shortest complete exchange of a transverse component in the reflection-symmetric three-term family. In order, use outer terms $A=l Z_1 X_2$, $C=r X_3 Z_4$ and middle term $B=mY_2 Y_3$ on orthogonal axes at each interior home. Take the middle log coefficient from the single contact. The target for the centred log is $h[\sqrt3(A+C)/2+B]$, where $g=1/\sqrt5$ and $h=\operatorname{atanh}g$. This specifies a design problem. Produce the reference by a mixture of native port resets. Recover its log analytically and independently from the mixture. Do not initialize any spins or matrix in the service.

Use $s=(1+g)/2$, $U=\sqrt s$, $V=\sqrt{1-s}$. At the central contact share a choice between native rectangles $(\pm V,\pm U,0)$ and $(\pm U,0,\pm V)$ with probabilities $s,1-s$. In the ordinary arm draw the first-coordinate signs independently conditional on this choice, before multiplying by the respective outer private signs. In the tied arm use one common draw instead. The last arm keeps the ordinary preparation but cuts the sender decision in the detector. Keep the four endpoint and interior roles fixed within each run.

## 2a · Observer measurements and effective fields

Read the endpoint axial signs and read both interiors along the same axis $X,Y,Z$ in separate releases. Let $P,Q$ be the axial answers multiplied by $l,r$ respectively and $x,y$ the interior replies. Score $P,x,y,Q,Px,yQ,mxy,PxyQ,mPxyQ$.

Define $D=\cosh(2h)+\cosh h$. The predicted reference coefficients for $A,C,B,AC,ACB$ are $a,a,b,d,e$ with

$$
a=\sqrt3\sinh(2h)/(2D),\quad b=(\sinh(2h)/2+\sinh h)/D,\quad
d=(\cosh(2h)-\cosh h)/D,\quad e=(\sinh(2h)/2-\sinh h)/D.
$$

Only $Px,yQ$ at X have mean $a$, $mxy$ at Y has mean $b$, $PxyQ$ at X has mean $d$, and $mPxyQ$ at Z has mean $-e$. All other listed means vanish. In the tied arm only $d$ changes, to $2s(1-s)$. Exclude equality of the ordinary and tied X product on 80 homes. Check whether the tied preparation really has only adjacent log terms.

## 2b · Shared readings on 80 homes

At one and two calibrated changes, run a fresh sequence from sender to receiver. Send sufficient reports afterwards for each interior home to score the path independently. The larger sphere has enough replies for both settings. The smaller sphere tests only the reference.

Set $\alpha=2\pi/5$, $c=\cos(k\alpha/2)$ and $z=\sin(k\alpha/2)$ at $k=1,2$. Use $c_0=c^3,c_1=\sqrt3 c^2z,c_2=\sqrt3 cz^2,c_3=z^3$, $f=\sqrt{c_2^2+c_3^2}$ and $j=\sqrt{c_1^2+f^2}$. Verify the full endpoint observable on every parity sector by matrix conjugation independent of the switch construction.

Use the four preceding mask signs $\tau,\gamma,\delta,\sigma$ at their respective homes on inputs 1, 11, 11, 7. Call the answers $\lambda,\beta,\chi,w$. Read the sender on 0, the far interior on $(c_2Y+r\lambda c_3Z)/f$, the near interior on $(c_1X-m\beta fZ)/j$ and the receiver on the changed question derived from the generator. Cut substitutes $+1$ for $r\lambda$ in the far question alone. Tied keeps the ordinary probe. Use $F=(1-g^2)\sin\alpha$.

| Score | Ordinary and tied | Cut |
| --- | ---: | ---: |
| $\tau\lambda$ | $g$ | Same |
| $\gamma\beta$ | $V c_2/f$ | $(V c_2+U c_3)/f$ |
| $\gamma r\lambda\beta$ | $U c_3/f$ | 0 |
| $\delta\chi$ | 0 | Same |
| $\delta m\beta\chi$ | $-U f/j$ | Same |
| $\sigma w$ | $g^2+(1-g^2)c_0\cos\alpha$ | Same |
| $\sigma l\chi w$ | $F j$ | Same |
| $T=\mathbb E[lmr\sigma\delta\gamma\lambda w]$ | $-F U^2 c_3$ | 0 |
| $W=\mathbb E[lmr\sigma\delta\gamma\tau w]$ | $gT$ | 0 |

Require separated ordinary and cut $T$ intervals at two changes, a negative upper bound on $T-gW$ there in the ordinary arm and an interval including zero in cut. At one change retain the results whatever the resolution. Check both versions of each score, all local decisions and every delivery. Verify agreement on the opening list between the first and last homes.

Use 108 releases per arm on 20 homes (ordinary and tied), 270 per arm on 80 homes (ordinary, tied and cut). Start at $19170000+9000(3L+i)$ for level $L$ and arm index $i$ starting at zero. Cycle the order modulo three and axis by seed divided by three, rounded down, modulo three. Replay the first seed of each block in all three orders. Use simultaneous 95 percent radii $\sqrt{2\log(7560)/N}$ for the 189 means under independent ideal tickets across paths and releases. Keep any missed forecasts. This is a supplied preparation and sequence of questions. Do not attribute free propagation or physical duration to the service.
