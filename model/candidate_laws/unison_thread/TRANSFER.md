# Can the sharp comparison also report what it transferred?

**An observer with only the output of the sharp slope test
loses an input distinction worth half a port unit.** Even
retaining the hands and the full outcome record leaves a worst
absolute error of at least **one quarter** in the mean change at
one end. Giving the observer a separate earlier reference changes
the question.

[Exchange and notation](EXCHANGE.md) · [All twelve port checks](test_exchange.py)
· [Lean check of the last inequality](Source.lean)

## 2a · Two preparations the read makes indistinguishable

A sender and a recipient use a common frame after link transport.
Keep the link, port and apparatus fixed. Let $p$ be the positive
triplet direction of $H$, $r$ an orthogonal triplet direction
with eigenvalue zero and $q$ the negative doublet direction.
Use these two preparations with independent signs at the two ends.

| Preparation | Sender | Recipient | Initial sender mean |
|---|---|---|---:|
| First | $(p\pm q)/\sqrt2$ | $(r\pm q)/\sqrt2$ | 0 |
| Second | $(r\pm q)/\sqrt2$ | $(p\pm q)/\sqrt2$ | $-1/2$ |

Each sign is fair. Withhold the preparation labels, coins and
all prior records correlated with them. The read is a genuine
sharp measurement of $D=iW(A-B)$ with a classical outcome, where
$A=H\otimes I$, $B=I\otimes H$ and $W$ is exchange. Everything
after it may be retained. Use one fixed instrument for both runs.

Averaging the coins gives an equal mixture of ordered pairs
$(p,r),(p,q),(q,r),(q,q)$ or the four reversed pairs. In every
unequal pair, $D|ij\rangle=i(h_i-h_j)|ji\rangle$ with a
nonzero gap. Projecting onto **any** eigenspace of $D$ therefore
gives identical unnormalized density matrices from $ij$ and
$ji$. The equal pair is already identical.

This holds for any instrument with these effects. Each branch
operator $K$ of outcome $d$ vanishes on the kernel of its
effect $\Pi_d$ since $\sum K^\dagger K=\Pi_d$ on that branch.
Thus $K=K\Pi_d$. No retained output of the branch can
distinguish the two mixtures. The final sender mean and the mean
of any proposed report agree between preparations. The required
changes differ by $1/2$. The larger absolute mean error is at
least $1/4$. A worst error over individual balanced products
is at least the error on a mixture.

## 1 · Reading a finite change sharply has a related cost

Consider measuring $O=aD+b(A-B)$ sharply, with real $a\ne0$.
Let $e$ bound the absolute error of the **mean** transfer report
on every independent balanced product input. An input is balanced
when the two blocks have equal weights. The report may use any
retained output. Include all actual operations in the final
sender read. Then

$$
1 \le (4+12|b/a|)\,e .
$$

In particular, the formal finite change $(D-(A-B))/2$ of a
quarter turn, **if itself read sharply**, has error at least
$1/16$ in this task. A coherent quarter turn followed only by
other detector measurements makes no such sharp commitment.

**Proof.** Pull the mean final sender reading minus the mean
transfer report back to an input observable $C$. The sharp
effects imply $[C,O]=0$ by the branch argument above.
By definition $|\langle C-A\rangle|\le e$ on balanced products.

For each unequal pair above the two-dimensional span of $ij,ji$
reduces $O$. Write $c=C_{ij,ji}$ and
$d_{ij}=C_{ij,ij}-C_{ji,ji}$. The off-diagonal commutator entry
in this span gives $|d_{ij}|\le 2|b/a|\,|c|$.

For a pair across blocks take the inputs
$(i+e^{it}j)/\sqrt2$ and $(i+e^{i(t+\phi)}j)/\sqrt2$.
Average over $t$. The only dependence left on $\phi$ in
$\langle C-A\rangle$ is a sinusoid of amplitude $|c|/2$.
Its range has length at most $2e$, so $|c|\le2e$. For $p,r$
put amplitudes $1/2,e^{it}/2$ on the two triplet directions
of the first hand and $1/2,e^{i(t+\phi)}/2$ on the second.
Fill each doublet with amplitude $1/\sqrt2$ on $q$, averaging
independent phases there. This gives amplitude $|c|/8$,
hence $|c|\le8e$. These averages can use four equally spaced
phases for each averaged angle. The bounds use all choices of
the relative phase $\phi$.

The difference of the two mixture means of $C$ is
$(d_{pr}+d_{pq}+d_{qr})/4$, with magnitude at most
$6|b/a|e$. It must approximate $1/2$ to within $2e$.
This gives the claim. [The scalar inequality](Source.lean)
is checked in `transferErrorBudget`. The instrument and phase
arguments are the mathematical derivation above.

## 2b · Scope for a repair law

The tests use the twelve actual port matrices and the stated
calibration preparations. These are calculations about possible
instruments. The [157 Thread meetings](EXCHANGE.md) do not
establish free preparation of these inputs or implement this
sharp meter. No Thread run is excluded by this argument.

A pre-existing comparison on a separate record can carry the
missing distinction. So could a different instrument. A test of
a new law should name that information, verify the backaction
of the operation which created it and check the transfer against
a separate later reading. The outcome of a joint slope test by
itself cannot serve as that accounting.
