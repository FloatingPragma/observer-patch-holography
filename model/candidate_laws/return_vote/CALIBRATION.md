# Return Vote calibration

Two neighboring homes can compare their two probe columns after translating
the twelve port slots into the marked chart. The thirteenth slot travels
unchanged. At the standard hold the aligned word distinguishes all 24
signed ports. At zero exposure every setting of the port and sign gives
the same aligned blank. This tests the instrument used by [the contact
rule](law.py).

## Supplied atlas

[Frames](frames.py) use the [oriented faces](../../../Lean/ObserverPatchHolography/CoreAxioms.lean)
and the executable cell's [proper rotations](../../executable_model/symmetry.py).
[Screen](screen.py) checks the SHA-256 of each native [carrier](../../executable_model/carriers)
at 20, 80 and 320 homes. The separate deposit hashes are [reference
metadata](../../executable_model/refinement.py). The program needs only
the native files.

A circuit of five or six homes identifies a corner. Each home has three
corners and each side belongs to two circuits. Child order fixes the
first face's orientation. Propagating across edges gives a bijection to
the oriented icosahedron and its successive four-way subdivisions, with
every child in its recorded parent. Each subdivision realizes the same
sphere by the identity on the parent triangles, hence degree one.
The 20- and 80-home center coordinates check winding independently.
At a marked corner the gateway across the opposite side maps to port
zero, with the other two gateways breaking the tie among proper turns.

## Supplied command and exact turns

[Instrument](instrument.py) specifies $D(v)=\sum_i v_i D_i$ on 13 slots.
Each $D_i$ gives a one-step antisymmetric difference on the near
pentagon, a two-step difference weighted by $\phi=(1+\sqrt5)/2$ on the
antipodally matched pentagon, and the same skew coupling of the twelve
ports to slot 13. The real matrices are skew-Hermitian on complexification.
Integer arithmetic in $\mathbb Z[\phi]$ checks all 144 identities
$[D_i,D_j]=D(\pi(D_i e_j))$, where $\pi$ keeps the first
twelve entries. An interval lower bound on the Gram determinant is
positive, so this command is injective.

Let $S$ advance both matched pentagons one place and fix the poles
and scalar. The coefficient check gives

$$
D_{\bar i}-D_i=S^{-1}-S+\phi(S^{-2}-S^2).
$$

Set $\theta=2\pi/5$. For $S$ eigenvalues $e^{ik\theta}$ with
$k=0,1,2$, the right side has eigenvalues $0,-4i\sin\theta,2i\sin\theta$.
The other two follow by conjugation. Exponentiating for
$\theta/\sin\theta$ therefore gives exactly $S$. Products of at most
three such pulses cover the 60 proper turns, and conjugation sends
$D_i$ to $D_{S(i)}$. This proves inner turns for the continuous
command family. It assumes access to opposed strengths and variable
exposure. The signed single-port trials alone do not establish that access
or completeness of the command family for all repairs.

## Precision of the command

The [instrument](instrument.py) takes twelve finite real strengths and a
finite real exposure. Its probes can have complex amplitudes. A marked
chart must be a proper cell turn. Checking the command before numerical
evaluation prevents one strength from broadcasting to all twelve ports
and a complex strength from producing a nonunitary response.

The integer arrays define the exact generators. The numerical array
`D` approximates them for pulse evaluation. The distinction matters
even if every recorded word agrees. To see why, substitute a number
$t$ for the golden ratio and write $D_i(t)=A0_i+tA1_i$. With zero-based
indices take

$$
L(M)=M_{11,4}+M_{0,1}+M_{10,6}.
$$

For every port combination the three entries sum to
$(v_2-v_5)+(v_5-v_7)+(v_7-v_2)=0$. The [coefficient test](test_boundary.py)
gives $L([D_0(t),D_1(t)])=2(t^2-t-1)$. This vanishes at $t=\phi$.
Taking the stored binary approximation as an exact rational gives
a nonzero result, so that bracket lies outside the span. The exact
coefficient check establishes closure. The separate readout check below
establishes what the observers see at the registered settings.

## Readback and replay

At setting $p$, read the two marked probe columns of
$\exp((p-\phi)D(v))$, multiply by 4096 and round to nearest integer.
For the supplied [hold](../../cosmology.py) $p=1.6309682414$,
160-bit interval arithmetic certifies all 4,056 bins for the 24
signed unit commands. The nearest rounding boundary is at least
0.048040331 gain units away. Both scalar readings are $+53$ or $-53$
according to sign. All 60 frames give the same aligned words at that
hold and at $p=\phi$. This calibration leaves the probabilities of
the commands and the physical interpretation of the hold open.

Run from the repository root with the model dependencies installed.

```sh
python -m model.candidate_laws.return_vote.screen
python -m model.candidate_laws.return_vote.instrument
```
