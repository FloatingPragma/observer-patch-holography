# A shared count preserves the location fringe and hides the common central phase

Two simulated observers keep the SWAP sign and read the total number of clear
ports on a seam. A prepared unlike-sector pair retains its location fringe
through this reading. Even with this coherence, the full and traceless paper
quadrupoles give the same complete quantum output on every count branch under
the common booked turn. A supplied control with the trace phase on one
endpoint changes the joint sign frequencies. [Branch calculation](CountPhase.lean) ·
[Exact sign and count records](readout.py) · [Retained-stock source instrument](../README.md#what-is-kept-between-successive-services)

## Construction and observer records

The ports have the six levels and rank-three projectors (P_0,P_1) of the
registered specification. Call sector (0) clear and sector (1) marked.
The first observer retains both outputs of the comparison
\(\Pi_\sigma=(I+\sigma S)/2\) with the measured sign \(\sigma\). The second
reads just the number of clear ports, \(n\in\{0,1,2\}\), via the projectors

\[
C_0=P_1\otimes P_1,\qquad
C_1=P_0\otimes P_1+P_1\otimes P_0,\qquad
C_2=P_0\otimes P_0.
\]

The declared count instrument coherently adds each endpoint's clear bit into
a shared three-level pointer before reading that pointer. Outcome \(n\)
therefore applies \(C_n\) to the two material outputs. Separately committing
the endpoint labels and summing their classical records implements a different
operator on the count-one branch. The outcome \(\sigma,n\) includes its
posted contrast and is public. The material and any untouched reference
continue to the next service or to the terminal analyzer. All six sign and
count outcomes are retained. The six projections \(C_n\Pi_\sigma\) sum to
the identity because the count commutes with SWAP. Their ranks at counts
0, 1 and 2 are \((6,9,6)\) for the plus sign and \((3,9,3)\) for the
minus sign. [Candidate specification](../../../SPEC.md#a-booked-seam)

## Finite implication for all adaptive records

Fix a posted \(s\). Write \(W\) for the common one-port turn with the
trace term removed and \(z=\exp(-i\theta s/12)\). The trace term commutes
with the traceless generators and its commutator contribution vanishes.
The full one-port turn is \(WZ\), where \(Z=zP_0+P_1\). On the two endpoints,
\((Z\otimes Z)C_n=z^n C_n\). The full and traceless branches are therefore

\[
K^{\mathrm{full}}_{\sigma,n}
=(W\otimes W)(Z\otimes Z)C_n\Pi_\sigma
=z^n (W\otimes W)C_n\Pi_\sigma
=z^n K^{\mathrm{traceless}}_{\sigma,n}.
\]

The scalar cancels from the unnormalized output operator on each branch,
including for inputs entangled with any spectator. Its trace gives the joint
sign and count probability. Equality of the entire operator gives equality
of every subsequent common detector record. On a whole cell the branch
calculation applies on any of its thirty seams by adjoining the other ports
to the spectator. Apply the branch identity at every node of a finite
booking tree. Since the compared output and recorded label agree at each
node, the same choices of seam, posted setting, detector and refusal rule
are made in both arms. This proves equality of every complete history,
including selected events obtained by adding the probabilities of leaves.
The tree may include identical interventions in the two arms. Coherently
recombining different bookings or coherently accessing the count pointer in
a downstream analyzer uses a different branch contract. [Exact count-branch identity](CountPhase.lean) ·
[Finite decision-tree theorem](../../row_02/BranchPhase.lean) ·
[Quadrupole trace comparison](../../../../../experiments/mamenas_visser_family_measurements/gauge_symmetry/README.md#reading-the-central-direction)

## Which outcome distinguishes the supplied control?

Prepare one clear port and one marked port in sharp basis levels. Keep the
first sign \(\sigma\), the count \(n\), and a terminal SWAP sign \(\tau\).
On count one the common turn commutes with SWAP, so \(\tau=\sigma\) with
probability one. This certain return is a coherence witness on this probe.
Committing both endpoint labels between the comparisons gives a repeat
probability of one half because each sharp opposite-sector word has zero
SWAP expectation. Thus preserving the location fringe alone leaves the
central phase invisible under the common booking.

In the discriminating control, the full turn acts on the first endpoint
and the traceless turn acts on the second. This is a supplied asymmetric
turn. Both share the traceless common factor, which the SWAP analyzer is
invariant under. The two exchanged words acquire different trace phases.
The exact raw frequencies on the original starts satisfy

\[
\Pr(\sigma,1,\tau)=\frac{1+\sigma\tau\cos(\theta s/12)}{4}.
\]

All count-zero and count-two records have zero probability on this probe.
The two count-one terminal-sign probabilities differ from the common turn
for any nonzero \(s\in(0,\sqrt2]\). The code calculates the complete record
table as Laurent coefficients of \(z\), which gives exact probabilities
for all settings without sampling. The central-direction premise fails on
the declared common instrument even with the nondemolition count. The
endpoint-asymmetric comparison gives a discriminating control for a changed
instrument. Whether the law supplies that control through its own bookings
is a separate premise. [Exact coefficient calculation](readout.py)

From the repository root, run

```sh
python3 model/candidate_laws/mamenas_visser/openwave/stock_transport/count_phase/readout.py
```

From `Lean/`, check the count identity and its history theorem.

```sh
lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/stock_transport/count_phase/CountPhase.lean
lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_02/BranchPhase.lean
```
