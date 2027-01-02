# Does one stored job give the same extra inertia in two places?

**2a and 2b · OW-26 · proposed test.** On the [bounded Level 202 opening 1477](WORK_LOAD.md), the observers can count jobs a load will pay for. They have yet to measure a freely moving load. Here is a recoil comparison that needs neither a known projectile mass nor a conversion between listeners' clocks.

### What the load records fix

Use a separate copy to test each job by top-up. For the proposed recoil keep the housing before top-up, with the collector outside it. Match its supports, internal energy apart from the tested load, and all other contributions to inertia within each array. Check that changing the preparation has no unaccounted effect on them.

| Array | Reference | Held comparison | What differs |
|---|---|---|---|
| 265 seats | Blank 0, low 186 | Northern 187 | Only 1350 gains a job, paying 1471 |
| 265 seats | Northern 187 | Internal move 187 | Same occupied seats, three changed recipients |
| 205 seats | Internal move 182 | Northern 183 | Only 1854 gains a job, paying 1721 |

The last pair both received 187 units. Five escaped to collection on the first and four on the second. A response to total funding predicts zero mass difference there. A response to retained jobs predicts one increment, equal to the gain at 1350. A displacement at fixed job count tests whether the increment depends on preparation.

### How two listeners could weigh the difference

Listeners L and R flank a straight coast in their shared inertial description. On each side of an isolated collision, they time the same two emissions from the target on their own clocks. Let $A$ before and $B$ after be the square root of the left/right reception interval ratio. For direct unit-speed markers, with elapsed interval $t$ and signed displacement $x$ toward R, the two intervals in common units are $t+x,t-x$. Thus the target's positive Doppler factors are $a=CA,b=CB$ for one unknown stable $C$ equal to the square root of the ratio of durations per listener tick. [Two-listener derivation](../../../experiments/particle_identification/joint/motion_clocks/mass_ratio/README.md)

Repeat the same incident energy and momentum $U=E+p>V=E-p\ge0$ in this frame. Require collinear elastic scattering, unchanged target mass $M$, unchanged projectile invariant $UV$, and no other impulse or loss. The target's energy plus and minus momentum change from $(Ma,M/a)$ to $(Mb,M/b)$. Conservation gives

$$
(U+M(a-b))(V+M(1/a-1/b))=UV.
$$

For forward recoil $b>a$ this reduces to $M(b-a)=U-abV$. With $d=B-A,\ k=AB,\ q=CM/U,\ z=C^2V/U$ one gets

$$
qd=1-zk,\qquad
z=\frac{d_2-d_1}{d_2 k_1-d_1 k_2},\qquad
B_{\rm held}=\frac{1+qA}{q+zA}.
$$

The middle formula uses two different initial coasts on the same blank. Require a nonzero denominator, $z\ge0$, and positive $q,d$. Read $q=(1-zk)/d$ once each on low and the smaller internal move. The common-increment hypothesis now predicts all three held $B$ values given their initial $A$. Writing subscripts for jobs, the **necessary and sufficient** checks for an affine mass per job on this panel with independent housing offsets are

$$
0<\frac{q_{186}-q_0}{186}
=q_{187}-q_{186}=q_{183}-q_{182},
\qquad q_{187\ {\rm moved}}=q_{187}.
$$

Indeed the first slope fixes the increment and each reference fixes its own offset. Require a positive inferred empty mass for each housing. With the same $A$ throughout, the equalities and sign also hold directly for $1/d=(q+zA)/(1-zA^2)$ in place of $q$.

### Controls and resolution

Authenticate the moving emitter and bound marker impulses and changes in delay on **each** path. For corrected positive interval bounds $L_\pm,R_\pm$ propagate $[\sqrt{L_-/R_+},\sqrt{L_+/R_-}]$ through the equations. Leave the comparison unresolved if a required nonzero denominator can vanish or competing predictions overlap within errors. On a [separate stationary source](../../../experiments/particle_identification/joint/motion_clocks/mass_ratio/relay_price/README.md), varying waits imitated a mass ratio $\sqrt{7/3}$. Independent relay checks reduced all 24 interval pairs to $(3,3)$, leaving zero recoil. Those corrections have no established transfer to 1477.

Run **python3 -IBS held_recoil.py** here. The [replay](held_recoil.py) checks both native archives. Separately, it constructs **synthetic** elastic collisions by reversing both momenta in the pair rest frame. The held $B$ values are $289/244$, $349/473$ and $98/83$ in table order. Total funding predicts $293/248$ on the last trial, a gap of $15/20584$. The replay also checks a massless projectile and rejects duplicate and zero kicks. Neither the free coasts nor the scattering have been recorded on the load experiment. Even a successful comparison would leave the absolute scale and the relation to gravitational sourcing to establish.
