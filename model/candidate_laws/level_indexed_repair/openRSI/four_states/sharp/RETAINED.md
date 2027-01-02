# The retained word 01011 at three states

**[Removing one state](README.md#removing-one-state).** We give a local proof of the special case $P_3(01011)\le x=81/256$ of [Zhang and Cui's three-state comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/9178). The other retained words, 10011 and 11001, contain 001 and require four states for certainty, so the [sharp gap theorem](../../first_tick/SHARP.md) applies directly. This argument arose in independent review of the four-state proof.

## Three owners

Use the [suffix notation](../README.md#how-the-proof-works) with zero-based indices. Suppose $M_0>x$. Among positions 0 through 3 the only pair without a mismatch before the distance between the positions is 0 and 2. By the early mismatch test the owners must therefore be A,C,A,B. Write

$$
b=M_3,\quad t=M_2,\quad m=M_1,\quad z=P_C(0),\quad
a=1-x-t,\quad c=b(1-b),\quad V=\min(t,bz).
$$

Then $x<m\le t\le b\le1$ and $m\le(1-z)t$. At A the disjoint words 01011 and 011 start with 0, so $P_A(1)\le a$ and $t<1-x$. At C, $q_2(C)\le V$. At B, writing $p=P_B(1)\ge b$, we have $q_2(B)\le b(1-p)$ and $q_1(B)\le bP_B(10)=b(p-b)\le c$.

## Returning to A

Define $F(y,k)=\max_{0\le s\le1}(1-s)(y+sk)$ for nonnegative arguments. It equals y when $y\ge k$ and $(y+k)^2/(4k)$ otherwise. Put $u=T_{01}(A,A)$ and $S=P_A(01)$. Expanding twice gives

$$
M_0=u^2 q_4(A)+\sum_{v\ne A}T_{01}(A,v)(q_2(v)+u q_4(v)).
$$

Bound $q_4(A)\le1-S$ and replace the score in parentheses by its maximum off A. The resulting expression is affine in S on $[u,1]$. The first endpoint gives at most $4/27$. At the other we need $(1-u)(q_2+u q_4)>x$ at B or C. At B the score is at most $b(1-p)+up$, hence at most $\max(u,c+ub)$ by the endpoints of $p\in[b,1]$. After multiplication by $1-u$ this gives at most $\max(1/4,b(2-b)^2/4)\le8/27<x$. Thus

$$
F(V,1-z)>x.
$$

## Two ways to read the first step

For any $r\ge0$, emit 01 from A. The weighted sum of the destination scores $q_2+r q_4$ is $M_0+rt>x+rt$. A maximal score at A contributes at most $(1-P_A(1))(t+rP_A(1))$ after allowing for the probability of emitting 01. Bound the other states as above to obtain

$$
x+rt<\max\{\min(t+ra,F(t,r)),r,c+rb,bz+r(1-z)\}.
$$

At C emit 1. For every $s>0$ the same destination score with weight s is bounded before weighting by the emission probability by $K_s=\max(t+sa,V+s(1-z),s,c+sb)$. Therefore $m+s q_3(C)\le(1-z)K_s$. For any finite nonempty collection of positive s this gives

$$
q_3(C)\le J=\min_s ((1-z)K_s-m)/s.
$$

Also $m\le bP_C(10)=b(1-z-q_3(C))$. Finally emit just 0 from A. The weighted sum of the scores $q_1+r q_3$ is again $M_0+rt$. The two words start with 1 and are disjoint. Applying the bounds at A, C and B in turn yields

$$
x+rt<\max\{\max(1,r)a,\ m+r\min(J,1-z-m/b),\ c+rb\}.
$$

## Finite check

Run `python3 -IBS retained.py`. The [checker](retained.py) covers the closed ranges of $(b,t,m,z)$ above by splitting a longest coordinate at its midpoint. It uses weights $0,1/16,\ldots,25/16$, omitting zero for J. In each test compare a lower bound on the left with an upper bound on the right. Use monotonicity of F, the maximum of $b(1-b)$ at or nearest $1/2$, and both z endpoints for the affine expression $bz+r(1-z)$. For $m+r(1-z-m/b)$ use the upper endpoint B of b first, then maximize the resulting affine function of m according to the sign of $1-r/B$. The 298 terminal boxes close by order and emission constraints (32), the return test (134), the pair 01 (5) or the single 0 (127).
