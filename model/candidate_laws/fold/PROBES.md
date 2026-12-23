# Fold · What a home measures with two probes

**A home can distinguish all 24 signed single-port commands at the supplied hold.** The two probe columns also separate every pair of real commands in the unit cube before rounding. Fold uses the signed command at axis 0 to communicate an answer. The other settings here test the instrument. This establishes the local actuator part of [A1](../../../docs/BASIS.md#the-three-premises) for the supplied machine. It leaves the source of the signs and the selection of the final law open.

## 2a · Read a sign at one exposure

A home fixes a marked chart, prepares the two basis probes at positions 0 and 1 in that chart and applies the same command to both. [The detector](instrument.py) returns two columns of 13 integers. At setting $p$ the pulse is $\exp((p-\phi)D(v))$. Multiply the columns by 4096 and round to nearest integer. One exposure is a calibration operation. It does not assign a proper duration to a journal addition.

At the [supplied setting](../../cosmology.py) $p=1.6309682414$, write $s=53$ for a positive command and $s=-53$ for a negative command. The measured nonzero entries in the common chart are as follows. Each pair gives the zero-based slot and its integer reading.

| Command axis | Probe 0 | Probe 1 |
|---|---|---|
| 0 | $(0,4096),(12,s)$ | $(1,4095),(5,-s),(7,s),(12,s)$ |
| 1 | $(0,4095),(5,s),(7,-s),(12,s)$ | $(1,4096),(12,s)$ |

The neighbouring axis keeps both scalar signs and changes the other readings. Thus a sign alone cannot identify a command. At $p=\phi$ every command gives the same two aligned blank columns. The function `calibration()` constructs its dictionary from the measured columns of all 24 signed unit commands. Each entry identifies an axis and a sign.

A [marked frame](frames.py) $F$ maps a home's local port numbers into the common chart. A common command on $q$ therefore acts at local port $F^{-1}(q)$. The probes likewise occupy local ports $F^{-1}(0)$ and $F^{-1}(1)$. Moving a column into another chart permutes its first twelve entries and keeps slot 12 unchanged. Two homes can compare their aligned words even when different local ports carry the commands.

The [interval check](instrument.py) uses the exact decimal setting and 160-bit real balls to bound every entry of every signed exponential. All 4,056 gain bins coincide with the numerical evaluator, with at least 0.048040331 gain units to the nearest rounding boundary. The [tests](test_instrument.py) compare all 60 frames before and after rounding, verify the two words above for either sign and check that removing the exposure erases the distinction.

## 1 · The supplied cell

[The boundary packet](../../../Lean/ObserverPatchHolography/CoreAxioms.lean#L104-L126) fixes twelve vertices, thirty edges and twenty oriented faces. The [cell tests](test_instrument.py) compare the relabelled [executable seams](../../executable_model/carrier.py) with the [Lean neighbours](../../../Lean/Screen/PortFrameGram.lean), check each face against its directed generator entries and reject a reflected face. Every proper turn preserves these oriented face cycles.

Given three distinct gateway ports, send the marked port to zero. Of the five proper turns doing this, use the one giving the lexicographically least sorted pair of remaining images. A nonidentity rotation fixing zero has only one other fixed port and all its other orbits have length five. Thus no unordered pair of distinct other ports is fixed. All 1,320 ordered choices give a unique chart.

## Supplied command and exact turns

[Instrument](instrument.py) specifies a real-linear response
$D(v)=\sum_i v_i D_i$ from $\mathbb R^{12}$ to $\mathfrak u(13)$.
Each $D_i$ gives a one-step antisymmetric difference on the near
pentagon, a two-step difference weighted by $\phi=(1+\sqrt5)/2$ on the
antipodally matched pentagon, and the same skew coupling of the twelve
ports to scalar slot 12. The real matrices are skew-Hermitian on complexification.
Integer arithmetic in $\mathbb Z[\phi]$ checks all 144 identities
$[D_i,D_j]=D(\pi(D_i e_j))$, where $\pi$ keeps the first
twelve entries. An interval lower bound on the Gram determinant is
positive, so this command is injective. The bracket identities extend
by bilinearity to all pairs of real commands. A command commutes with
all generators exactly when its upper $12\times12$ block is zero.
This block has rank 11 as a map of command space and vanishes for
equal strengths, so those strengths span the one-dimensional centre.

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
$(v_2-v_5)+(v_5-v_7)+(v_7-v_2)=0$. The [coefficient test](test_instrument.py)
gives $L([D_0(t),D_1(t)])=2(t^2-t-1)$. This vanishes at $t=\phi$.
Taking the stored binary approximation as an exact rational gives
a nonzero result, so that bracket lies outside the span. The exact
coefficient check establishes closure. The separate readout check below
establishes what the observers see at the registered settings.

## 2a · Which other commands can the two probes distinguish?

Fix the marked chart and compare the two columns returned at the same exposure. Dropping a probe or using an opposite pair reduces the number of visible directions at zero command.

| Probe columns | Number of sets | Independent infinitesimal directions visible |
|---|---:|---:|
| One port | 12 | 9 |
| Two opposite ports | 6 | 9 |
| Other distinct pairs, including the actual 0 and 1 | 60 | 12 |

For instance apply $e_3-e_0$. Both columns 0 and 3 are exactly unchanged at **every** exposure. The linear combination of the two generators kills each of those basis vectors, as the coefficient check verifies. Replacing column 1 by 3 is a concrete fault that loses information. At the standard exposure the control gives zero displacement on both of those columns and a peak change of 87 bins on column 1. Independent 160-bit interval enclosures certify all 169 bins for this mixed pulse. Repeating the call to the installed detector in all 60 proper charts gives exactly the predicted local columns.

## What survives finite exposure and digitization?

Let $P$ select any two distinct nonopposite port columns. Write $t$ for the standard hold minus $\phi$. We prove on the whole real command cube $[-1,1]^{12}$ that
$$
4096\left\|(\exp(tD(v))-\exp(tD(w)))P\right\|_F >21\|v-w\|_2
\qquad(v\ne w).
$$
In particular every two of the $3^{12}=531441$ simultaneous settings with each strength $-1,0,1$ have different rounded words. For unit-separated commands at least one of the 26 entries differs by more than four bins before rounding. Even errors up to two bins per entry **including** quantization cannot make the words coincide. Nearby arbitrary real settings can agree after rounding. This bound certifies the ideal calibrated map, with a stated tolerance on numerical evaluation. The [separate interval test](instrument.py) certifies all gain bins used by the actual repair. The larger command family was not individually pulsed.

### Proof

Split an input into a constant vector and a zero-sum vector. From the exact integer coefficient arrays, the first acts on the plane of the unit constant vector and the extra slot. The other acts only on the orthogonal eleven-dimensional subspace. Thus the two parts of the output difference are orthogonal. Each input component has length at most $\sqrt{12}<7/2$. The exact hold satisfies $0.0129<t<0.013$.

For constant input $c$ the rotation angle on the plane is $12t$ times the signed length of $c$. The difference of angles between two such inputs has absolute value below $2(0.013)12(7/2)<\pi$. The projection of the two probes onto that plane has Frobenius norm $1/\sqrt6$. The chord is at least $2/\pi$ times the arc, so the output difference has norm at least $2\sqrt{24}\,t\|\Delta c\|/\pi$.

For the other subspace write $A(z)$ for the angular block, extended by zero on the constant plane. The exact Gram bounds below give, for zero-sum $h$,
$$
\|h\|\le\|A(h)P\|_F\le(17/4)\|h\|,\qquad
\|A(h)\|_{\rm op}\le\|A(h)\|_F/\sqrt 2\le5\|h\|.
$$
The first inequality uses the full probe Gram since the scalar coupling vanishes for zero-sum input. The factor $\sqrt2$ uses paired singular values of a real skew matrix.

At $z$ the derivative of $\exp(tA(z))P$ in direction $h$ is the integral from 0 to $t$ of
$$
 \exp((t-s)A(z))A(h)\exp(sA(z))P.
$$
Subtract $A(h)P$ inside the integral. First remove the right exponential using orthogonality of the left one, then remove the left exponential. Integration bounds the difference from $tA(h)P$ by
$$
\frac{t^2}2\left(\|A(h)\|_{\rm op}\|A(z)P\|_F+
\|A(z)\|_{\rm op}\|A(h)P\|_F\right).
$$
Take $h$ to be the whole angular difference and put $b=\|A(h)P\|_F$. Integrating the derivative along the segment, the error is at most $t^2(7/2)(5b+5(17/4)\|h\|)/2$. Since $\|h\|\le b$, the error relative to the linear signal $tb$ is at most $(0.013)(7/2)(5+5\cdot17/4)/2$. Subtract this fraction of $tb$ and then use $b\ge\|h\|$. The lower bound divided by $t\|h\|$ is $1289/3200$. The constant sector has a stronger bound. Combine by orthogonality and use $4096(0.0129)(1289/3200)>21$.

### Exact arithmetic

The [test](test_instrument.py) represents the two coefficients of $1,\phi$ separately as unbounded Python integers. For a linear map $L$ from command space let $G=L^*L$ in Euclidean and Frobenius norms. For each nonopposite pair the full two-probe $G-I$ is positive definite. For the angular two-probe $G$, $18I-G$ is positive definite ($16I-G$ for neighbours). For the whole angular block $50I-G$ is positive definite. For probes 0 and 2, $h=(0,0,0,0,-1,-1,1,1,-2,2,0,0)$ gives squared angular probe norm $84+72\phi>192=16\|h\|^2$ by substitution. Thus the neighbour bound fails for some other pairs. The common bound uses $17/4>\sqrt{18}$.

Each check computes the coefficients of $\det(I+xM)$ by the trace recursion with checked exact divisions. Positivity through degree $r$ and zeros above it give rank $r$ and no negative eigenvalue, since a negative eigenvalue would give a positive root. The [test](test_instrument.py) compares signs of integers plus integer multiples of $\sqrt5$ by exact squaring with signs retained. The determinant argument uses real symmetry. No tolerance enters the ranks.

## What the signed commands leave open

Finite observations at this hold do not determine a continuous generator uniquely. As a [control](test_instrument.py), add $2\pi i I/t$ to $D_0$ where $t$ is the standard exposure. This scalar term commutes with every command. Every signed single-axis pulse at the standard exposure or zero exposure yields the same columns as before. At half exposure the two columns for axis 0 reverse sign. The complete response and access to variable exposure are supplied by the builder.

Run the calibration and controls from the repository root with the model dependencies installed.

```sh
python -m model.candidate_laws.fold.instrument
python -m pytest -q model/candidate_laws/fold/test_instrument.py
```
