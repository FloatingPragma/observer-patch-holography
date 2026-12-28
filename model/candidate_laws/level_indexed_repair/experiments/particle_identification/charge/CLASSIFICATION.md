# Which conserved charge could a single paid handoff carry?

**On every working-to-working flight, a real additive charge built from register stocks and ready doors gives every stock unit the same charge.** This holds with one common collector, a path from every working site to it, and conservation on every ordinary half-service of every admitted stock-and-hand preparation. The common coefficient can be zero, positive or negative. Two singly funded flights cannot represent one neutral and one charged particle by assigning their bare stock units different values of this charge.

## The class of readings

Take a finite reciprocal, two-lane chart with three ordered doors per working site. Multiple collector doors count separately. Write $t(u,h)$ for the target of door $h$ and $\ast$ for the collector. In any abelian value group consider every sum

$$Q=C(s_\ast)+\sum_u F_u(s_u,h_u).$$

Each $F_u$ is an arbitrary function of the site's entire stock and ready door. The theorem allows arbitrary finite nonnegative stocks, independent hands and conservation at each ordinary paid half-service. External funding sets a preparation. A machine replay tests particular stock values within its integer and journal capacity. Conservation on one default stock-four history or solely between cleared configurations is a weaker condition. [Physical rule](../../../SPEC.md#opening-and-service) · [Native service](../../../service.c) · [Reciprocity and collector paths](../../../opening.py#L75)

At every site with a working neighbour, conservation forces

$$F_u(n,h)=nq_u+b_u(h),\qquad b_u(h+1)-b_u(h)=q_u-q_{t(u,h)},\qquad 3q_u=\sum_{h=0}^2q_{t(u,h)}.$$

The collector has $C(n)=C(0)+nq_\ast$. Hand indices wrap modulo three. Given harmonic weights, the third equation permits solving the second once around each rotor, up to one constant. Conversely, each paid transfer cancels between its sender and recipient under these formulas. Adding the transfers proves conservation across the entire batch.

## Necessity on native half-services

Choose an incoming working edge $u\to v$. Hold the only disbursement fixed, from two units at $u$ through its chosen door to $v$. Vary $v$'s incoming stock $n$ and hand $r$. Conservation equates $F_v(n+1,r)-F_v(n,r)$ to the same group element for every $n,r$. This gives stock slope $q_v$. A transfer between two such sites gives the rotor equation, and summing it over all three doors gives the harmonic equation. The following preparations respect the native lane-0 start even at a high-stock lane-0 receiver.

- For a lane-1 receiver, make just the chosen lane-0 sender eligible at stock two. The receiving stock and hand are free.
- For a lane-0 receiver at stock zero or one, leave lane 0 quiet in the initial half and put two on the chosen lane-1 sender. It pays in the second half.
- For a lane-0 receiver to hold $n\geq1$ before the comparison, start it at $n+3$ with the desired hand. Give its chosen lane-1 sender one, its other working recipients zero, and leave every other lane-0 sender quiet. Its first half pays all three doors, returning it to stock $n$ and the desired hand. Only the chosen lane-1 sender now holds two. Its hand faces the receiver, so the second half is exactly the required $n\to n+1$ transfer. Working contacts are distinct wherever present. A collecting-side payment in the first half cannot affect the second comparison.

For arbitrary collector stock, an isolated payment into it gives the identical finite-difference argument for $C$. An empty-collector opening suffices on an all-one parked component with a collecting side and freely prepared hands. A lone release must reach the collector once: cycling without absorption on a finite chart forces infinitely many transfers down a path to the collector. Thus sequential single releases attain every finite collector count. For any outward door $(u,h)$ let $a_{u,h}=F_u(2,h)-F_u(1,h+1)$. By aiming a stock-two site directly at an empty collector, every door gives $a_{u,h}=C(1)-C(0)$. Now inspect the final one-unit payment of the $(n+1)$st release from the parked component. Its sender again has stock two, with some outward $h$. Conservation therefore gives $C(n+1)-C(n)=a_{u,h}=C(1)-C(0)$ for every $n$. A physically unread collector can be omitted by fixing its accounting coefficient to zero.

**A site with three collecting doors** admits no working arrival. On such an isolated site $F(0,h)$ is arbitrary and, for $n\geq1$, its additional freedom is exactly

$$F(n,h)=(n-1)q_\ast+c_{\,h+n-1\bmod 3}.$$

Stock two pays one, stock three pays two, and stock of at least four pays three and restores the hand. These cases give the formula by recursion. The extra constants belong to an isolated opening and never enter a working-to-working flight.

## Real weights and modular controls

Subtract the collector's real weight. At a site attaining the maximum of the resulting grounded harmonic weights, each successor must attain the same maximum, since their average equals it. Follow a path to the collector, where the weight is zero. The maximum is zero. Apply the same argument to the negative weights to obtain minimum zero. Hence $q_u=q_\ast$ and $b_u$ is constant at every site with a working neighbour. The result holds componentwise for finite real vectors. On complete Level 202 every home is within 94 contacts of a collector, allowing seven exemptions. [Formal maximum principle](Charge.lean) · [Full-sphere distance certificate](../duration/README.md)

Over an arbitrary abelian group, the three displayed equations are the classification. After subtracting $q_\ast$, harmonic slopes are exactly homomorphisms into the chosen group from the group with generators $e_u$ at nonisolated working sites and relations $3e_u=\sum_{h:\ t(u,h)\ne\ast} e_{t(u,h)}$. This group is the cokernel of the grounded contact Laplacian. Its real rank deficiency is zero by the maximum principle, so the cokernel is finite. Nontrivial torsion-valued responses can survive, including binary parities or phases defined modulo a turn. Indeed whole Level 0 has ten independently checked closing parities. On 37 flights the two-endpoint meter recovered no nonzero combination of them at every eligible handoff. [Measured parity certificate](../../../openwave/MEASUREMENTS.md) · [Moving endpoint comparisons](../../moving_response/README.md)

Different boundary values at separately metered collectors allow nonconstant real harmonic extensions. A joint response to neighbouring records, to phases or to other degrees of freedom also exceeds this classification. Comparing a relocated grant with a baseline can produce a signed shortage even when the bare stock has one common slope. The theorem fixes no electromagnetic coupling.

## A comparison that would separate the two electric sectors

At one fixed aperture admit the two proposed preparations into the same incident mode. Calibrate a signed probe independently on both orientations of a reference field and on a blank. At matched incoming work, receiver records and clock, does reversing the field reverse a reproducible transverse response for one preparation while the other remains unchanged? Repeat at a second handoff of each freely continuing excitation. A distinction on this comparison would locate mobile information beyond the conserved bare-stock sum. An electron assignment also requires spin, exchange and rest-energy readings on the charged sector. A photon assignment requires the neutral mode to carry the transverse electromagnetic propagation. The electroweak theorem identifies its massless gauge direction under its own hypotheses. The missing physical step is an independently tested gauge action on the tracked preparations. [Particle register](../README.md) · [Electroweak composition](../../../../../../Lean/Screen/ElectroweakBreakingComposition.lean)

The Lean theorem starts at the harmonic weights and finite reachability. The arguments above give the native reduction and the isolated-site exception.

**Which parity would measure electric charge?** On the separate complete Level 0 donor roster, four odd reference grants leave 64 additive binary meters consistent with the measurements. Their answers on donors 0 through 5 run through every six-bit word exactly once. Six independent yes/no electrical standards on those donors would select one meter on the roster; at least six binary answers are needed to distinguish 64 possibilities. The previously selected meter predicts 0,0,1,1,1,1. The available records establish the six native responses for any proposed meter. The electrical standards remain open. [Donor measurements](../../local_service/screening/neutral_field/probe/fixed_sites/blind_meter/donors/README.md) · [Enumeration](electric_parity.py)

For additive electric charge and additive parity on a group of accessible preparations, parity depends only on electric charge exactly when every difference of charge zero has even parity. Indeed, equal charges differ by a neutral element. Conversely, any function of charge that gives the vacuum even parity gives the same answer on every neutral element. It would suffice to test a generating set of those neutral differences if the charge comparisons, additive composition and completeness hold for the independently isolatable products. With an independently identified odd electron and all other contributions accounted for, two equal-charge daughters then have even total parity and cannot exhaust the parent. Extending the finite Level 0 calibration to a travelling Level 202 excitation requires a shared measurement on that preparation.
