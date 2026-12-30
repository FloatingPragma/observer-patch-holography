# Can the side payments constrain the first recoil too?

**Yes, if the three exit directions keep a common orientation across the encounters.** The extra comparison is between D and R. Their outward directions at X make an acute angle with each other, as each does with the return to J. Under a fixed physical interpretation of those directions all **12,288** encounters constrain recoil, even if the incident energies vary independently.

This is a test of the [recorded returns](lepton_comparison/README.md) on [level-indexed repair v0.1](../../../../../../../../../../RULE.md). The final law remains open. The [variable-energy argument](VARIABLE_BEAM.md) requires closed binary elastic encounters with the same free target. It uses only the longitudinal signs of the side exits. We keep its assumptions and add a comparison between bearings on different encounters. The experiment leaves the physical recoil and that comparison open.

## 2a · What the work ruler establishes

Take the [four purchased columns](bearings/README.md) at each cut. For two payees $i,j$ of X, subtract their squared separation from the sum of their squared ranges to X, then halve the result. This gives the dot product of their outward displacements. The columns give the following bounds over both preparations, two circulations, both widths and all seven cuts. The interval includes all three pairs.

| Ground radius | Finite cosine interval, rounded outward | Corrected squared length | Corrected dot product | Corrected cosine |
| --- | ---: | ---: | ---: | ---: |
| 1 | 0.39859 to 0.40094 | 5/9 | 2/9 | 2/5 |
| 2 | 0.30617 to 0.30883 | 13/21 | 4/21 | 4/13 |

Thus each corrected ruler separately admits a single rigid chart for all cuts, with J, D and R kept in correspondence. The two radii give different charts. Transporting a frame between events is an extra physical premise. The reported work prices by themselves permit a rotation on each cut.

[A fifth buyer](bearings/fifth/README.md) shows why the sign alone is insufficient. The corrected ruler forces nonnegative outward dot products, even though its ten ranges fail a joint flat three-dimensional fit.

## 2b · From the directions to a recoil limit

Use the incident axis $z$ and units $c=1$. Suppose the outgoing spatial momenta have nonpositive longitudinal projections and each has nonnegative dot product with every earlier outgoing momentum. A rigid assignment to either corrected chart suffices. At an encounter write the target momentum as $(E,\mathbf P)$ and the incoming and outgoing projectiles as $(e,p\hat z)$ and $(f,\mathbf q)$, with $p>0$ and $|\mathbf q|>0$. The projectiles have mass $m>0$ and the target has mass $M>0$.

The target started at rest. By momentum balance $\mathbf P+p\hat z$ is the sum of all incoming momenta through this encounter minus the previous outgoing ones. Thus $(\mathbf P+p\hat z)\cdot\mathbf q\le0$. Expanding the unchanged target mass shell gives

$$
Ee-P_zp+m^2=(E+e)f-(\mathbf P+p\hat z)\cdot\mathbf q>(E+e)m.
$$

Put $x=e+p$, $U=E+P_z$, $V=E-P_z$. Divide $(E-m)(e-m)>P_zp$ by $p$ and use $(e-m)/p=(x-m)/(x+m)$. This gives $x(V-m)>m(U-m)$. As $U\ge V$ and $x>m$, necessarily $V>m$. At the first event this requires $M>m$. Every exit has $f-q_z>m$, so

$$
0<V'=V+m^2/x-(f-q_z)<(V-m)U/(U-m).
$$

This also decreases $V$ from its initial value $M$. With $UV\ge M^2$, the [existing Möbius inequality](VariableBeam.lean) gives $h' > h(M+m)/(M-m)$ for $h=(M-V)/(M+V)$. Now the step holds on D and R as well as J. The first exit is directly back to J, so the first target recoil has speed $v_1=2h_1/(1+h_1^2)$. Since $h<1$ at the final cut,

$$
h_1<\left(\frac{M-m}{M+m}\right)^{12287}.
$$

| Projectile on target | First speed ceiling from the 4,096 straight returns | With all three directions in one frame |
| --- | ---: | ---: |
| Electron on muon | $1.256\times10^{-17}$ | $4.8484\times10^{-52}$ |
| Electron on tau | $0.18804$ | $0.00170537$ |
| Muon on tau | $3.522\times10^{-212}$ | $8.6009\times10^{-636}$ |

These are outward-rounded limits in units of light speed at the [same central mass ratios](VARIABLE_BEAM.md). A first recoil at or above **0.001714** excludes all three assignments under the extra premise, even increasing each ratio by ten stated standard uncertainties. There is no positive recoil measurement in the books.

## A control that preserves all the local angles

Keep the larger chart on each encounter but rotate the last chart about J until the third exit has the opposite transverse azimuth to the second. Both side exits still have forward cosine $-4/13$. Their spatial directions now have dot product $2(4/13)^2-1<0$. Such a change can break the extra gain at a side event.

The [rational check](cone.py) constructs three elastic encounters at $M=10$, $m=1$. Write a unit-mass energy and momentum magnitude as $((1+t^2)/(1-t^2),2t/(1-t^2))$. Use incident parameters $1/100,1/3,1/10000$. Reverse the first projectile exactly in the centre of momentum. For the second, the target shell residual changes sign between outgoing parameters 0.289 and 0.293. For any resulting target the third residual changes sign between 0 and 0.001. The check bounds this last change at all eight corners of the second target's energy and momentum intervals, since the change in squared mass is affine in the incoming target. Continuity gives two genuine side collisions. They obey $V_2<9.10$ and $V_3>9.07$, so $h_3<(11/9)h_2$.

This control invalidates the extra step if only local angles are known. It does not violate the straight-return bound. Run `python -IBS cone.py` here for the 336 angle comparisons, exact speed brackets and control, alongside the [original bearing checks](bearings/read.py) and [cycle replay](lepton_comparison/read.py).
