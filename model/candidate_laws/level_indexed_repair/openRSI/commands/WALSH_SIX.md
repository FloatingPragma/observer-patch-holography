# A stronger efficiency test with two four-mode measurements

**2a · [PC-005650](https://openrsi.foundation/openrsi-physics/commons/p/PC-005650/).** In the [Walsh experiment](WALSH_LOSS.md#what-alice-and-bob-compare), Alice sends a calibrated mixture of two labels in one of two bases. Bob reports a label or a timeout on his clock. Count every attempt. Let $\eta$ be the fraction reported and $L_{\rm out}$ the fraction reported outside Alice's pair, with the same denominator. This note extends the sharp three-level bound to **every $\kappa\ge6$**. In particular

```math
 \eta-9 L_{\rm out}\le s_6=\frac{\sqrt{304}-12}{8}\simeq0.67944947 .
```

The [attaining device](WALSH_LOSS.md#a-memory-attaining-the-bound) now gives the exact visibility threshold through $\eta_6\simeq0.69264607$, up from $\eta_7\simeq0.68878724$. Its endpoint visibility is $v_6\simeq0.99576613$. At zero loss this score excludes $v>1-4(1-s_6)/18\simeq0.92876655$, weaker than the [lossless bound in Corollary 8.4](https://www.everythingequation.com/research/sounding-the-source/section-8) $8/9$. The new exclusions concern selective erasures.

[A stronger test](WALSH_FURTHER.md) keeps the same observations and extends the sharp scores to $\kappa\ge23/4$. The calculation below stands independently.

**A distinguishing probability table.** For a target with isotropic noise take $\eta=0.6921$ and $L_{\rm out}=0.0014$, equivalently individual error $w=0.0021$ and $v=1-4w/(3\eta)$. The score at six is 0.6795, above $s_6$. At seven it is 0.6774, below $s_7$. No $\kappa\ge7$ inequality of that family excludes the table. The device attaining the bound at seven has $w_7<0.0021$, so its score starts higher and decreases more slowly. This is an exact probability comparison. A finite experiment would have to resolve the small margin including all errors.

## A test on the actual three-dimensional support

Retain all [encoder assumptions and branch notation](WALSH_LOSS.md#bound-for-each-classical-message). In particular unlimited classical records are allowed. In a branch let $z$ be a unit vector in the kernel of the reference marginal. Work on $z^\perp$, including when the support is smaller. Write $P_i,Q_j$ for the standard and Walsh projectors, $q_u=\kappa |\langle u,z\rangle|^2$ for a basis vector and call it active when $q_u<1$. Write $P,Q$ for the sums of active projectors in their respective bases, $n_P,n_Q$ for their ranks and

```math
 A_Q=\sum_{j\ {\rm active}}(1-q_j),\qquad
 a=251/200 .
```

Define $A_P$ similarly. Each rank is at most three. The target is the [same score ceiling](WALSH_LOSS.md#what-alice-and-bob-compare) $s=s_\kappa$, with $d=2s,\ t=d-1,\ D=\kappa+t$. The identity $\kappa(3t-1)=2t(1-t)$ and $1/3<t<1/2$ still hold at $\kappa\ge6$.

Try the diagonal operator $Y=\sum_j y_jQ_j$ with $y_j=(1-q_j)/(1-q_j/\kappa)$ on active labels, zero otherwise, and $X=dI-Y$. They are positive, sum to $dI$, and $Y$ covers the Walsh rewards on $z^\perp$ by the [previous argument](WALSH_LOSS.md#one-basis-with-small-total-positive-reward). We test $X$ against each standard reward on that same space. Set

```math
 R=D(DI-Y)^{-1}=I+\sum_j r_j Q_j,\qquad
 r_j=\frac{y_j}{D-y_j},\qquad
 K=D(1-1/\kappa).
```

On active labels $r_j=(1-q_j)/(D-1-q_jt/\kappa)\le(1-q_j)/K$. A failed standard label $i$ must itself be active. It requires

```math
 \frac14\sum_j r_j-\frac{|\langle i,Rz\rangle|^2}{\langle z,Rz\rangle}>\frac{t}{\kappa}.
```

Indeed the condition to cover that label is $DI-Y\ge\kappa P_i$ on $z^\perp$. Transform the test vector by $(DI-Y)^{1/2}$. The transformed vector must be orthogonal to $(DI-Y)^{-1/2}z$. The squared norm of the transformed label after projection onto this allowed space is $(\langle i,Ri\rangle-|\langle i,Rz\rangle|^2/\langle z,Rz\rangle)/D$. Each squared basis overlap is $1/4$, giving the stated inequality. The subtraction is the gain over the full-space test.

Put $x=1/\kappa\le1/6$. Then $4tK/\kappa\ge(4/3)(1+4x/9)(1+x/3)(1-x)>a$ by the same decreasing polynomial. Thus failure implies $u_Q=A_Q-a>0$. Also $\langle z,Rz\rangle\le1+n_Q/(4\kappa K)$ by $q(1-q)\le1/4$. Using the triangle inequality on $Rz=z+(R-I)z$ gives

```math
 \sqrt{q_i}
 \le\sqrt{\frac{\kappa}{4K}\left(1+\frac{n_Q}{4\kappa K}\right)u_Q}
      +\sum_{j\ {\rm active}}\frac{(1-q_j)\sqrt{q_j}}{2K}
 \le\sqrt{0.30u_Q}+0.04 n_Q .
```

For the last step use $K/\kappa\ge(1+x/3)(1-x)$ and $(1-q)\sqrt q\le2/(3\sqrt3)<2/5$. By weighted Cauchy, for any $b>0.30$,

```math
 q_i\le b u_Q+\frac{(0.04 n_Q)^2}{1-0.30/b}.
```

## Why at least one test succeeds or the parallel construction applies

If either choice of basis for the diagonal operator works, the branch bound follows. Otherwise each side has at least two active labels since $A_Q,A_P>a$. Choose one failed label in each test.

**Two active Walsh labels.** Exchange bases if needed. Among active standard labels, pair the failed $i$ with another row $l$ whose restriction to the two active Walsh columns is orthogonal to that of $i$. Such a row exists with three active standard labels because the relative sign splits the four rows two and two. With two rows it exists unless they are parallel. In that remaining case use the [parallel operators](WALSH_LOSS.md#large-totals-in-both-bases), whose positivity and determinant calculation hold unchanged at six and above.

For orthogonal restrictions, the rank-two projectors $P_i+P_l$ and $Q$ have both overlap singular values $1/\sqrt2$. Their sum is at least $(1-1/\sqrt2)I$, as follows by squaring their difference. But $b=1$ gives

```math
 6(1-1/\sqrt2)\le q_i+q_l+2-A_Q
 <3-a+0.08^2/0.70<6(1-1/\sqrt2).
```

**Three active labels on each side.** Write $i,j$ for the failed labels. For every choice of triples and of a label in each,

```math
 P+Q+2(P_i+Q_j)\ \ge\ (61/100)I .
```

To see this, take the two omitted vectors as the columns of $U$ and the two failed vectors as the columns of $V$. Then $U^\dagger U,V^\dagger V\le(3/2)I$ by their pairwise overlaps. Also $U^\dagger VV^\dagger U=I/4$ because $U^\dagger V$ has zero diagonal and off-diagonal magnitudes $1/2$. Put $c=139/100$. The inverse formula gives

```math
 U^\dagger (cI+2VV^\dagger )^{-1}U
 =\frac1c U^\dagger \left[I-2V(cI+2V^\dagger V)^{-1}V^\dagger \right]U
 \le \frac1c\left(\frac32-\frac1{2(c+3)}\right)I<I .
```

Thus $UU^\dagger \le cI+2VV^\dagger $, which gives the claim since $P+Q=2I-UU^\dagger $. The [rational check](walsh_loss.py) subtracts the right side and verifies strictly positive elimination pivots for all $4^2\cdot3^2=144$ matrices. With $b=1/2$ in each direction, taking the expectation in $z$ times $\kappa$ would give

```math
 6(61/100)\le6-A_P-A_Q+2(q_i+q_j)
 \le 6-2a+4(0.12)^2/0.4<6(61/100).
```

This proves the score bound. The original equality construction uses the same positive root and works for all $\kappa\ge6$. In its parameter $r$, the new endpoint is $r_6=(18-\sqrt{304})/10$. The original monotonicity and noise mixing give the full interval claimed above.

Run `python3 -IBS walsh_loss.py` here for the finite inequalities, endpoint brackets, separating probabilities and six examples of the device, including $r=1/18$ in the new range. No physical run or derivation of these devices from repair is assumed.
