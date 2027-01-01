# Which grant chances and sampling intervals give a positive transfer?

**2a · Bounded Level 202, seed 1486.** Use [observer 8's click](README.md), the uniform warm-up and independent grants at 23 with any real chance $0<p<1$. Read the click bit every $h$ receipts from 19, for a positive integer $h$. **All choices give a stationary, time-reversible binary process. Exactly the fair grants with $h$ divisible by 80 give a positive transfer.** Every other choice fails a gap reflection test using at most 77 sampled intervals.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=fair-sampling) · [Reader](sampling.py) · [Earlier finite scan](stride.py) · [Follow-up books](follow.json.gz)

## One control on the observer's clock

A click means 3 pays 8 in the intake and 8 next pays 3. Let $r_n$ be the chance of a click $n$ intakes after a click, allowing other clicks. Write $d_j=r_{160j}-p/40$. At both half and quarter chance, $d_1$ through $d_7$ decrease strictly, stay positive and satisfy all adjacent inequalities $d_jd_{j+2}>d_{j+1}^2$. Reflect the same score on the two sides of a gap using weights $(0,4,-23,25)$ from nearest to farthest. For centered click bits the mean product divided by the click rate is

$$
16d_3-184d_4+729d_5-1150d_6+625d_7.
$$

Exact counts give **+0.00310639** at half chance and **−0.00001651** at quarter chance, rounded. This is a test of the specified sampling laws. The finite books have insufficient precision for that small negative. The interval and weights were chosen after examining the model.

A separate check uses the [fixed lists](held.py) from the earlier forecast. Starting at each click from intake 66 through 4,080, count two subsequent clicks at successive gaps $a,b$. A click fixes the phase relative to its target, so the independent model predicts $r_a r_b$ per start. The following retrospective comparison gives that probability times the observed number of starts for scale. The starts overlap. The grant lists also predict every recorded bit exactly.

| Chance | Starts | 80 then 80 | 80 then 160 | 160 then 80 | 160 then 160 |
|---|---:|---:|---:|---:|---:|
| Half, prediction | 6,504 | 12.86 | 9.11 | 9.11 | 6.45 |
| Half, observed | 6,504 | 11 | 9 | 13 | 8 |
| Quarter, prediction | 3,241 | <0.001 | <0.001 | <0.001 | 1.07 |
| Quarter, observed | 3,241 | 0 | 0 | 0 | 0 |

## Proof for every sampling interval

The [finite detector check](README.md#why-this-click-works) gives a phase modulo 40. It advances by 29 plus the grant bit. From mark three onward a click requires the preceding grant and the resulting target phase. Use the stationary preparation in the [transfer proof](README.md#a-transfer-for-every-binary-word). The uniform initial phase remains uniform and the click rate is $p/40$. At any selected marks the probability of all clicks equals this rate times the product of the return probabilities across successive gaps. Reversal preserves the product. Inclusion and exclusion gives stationarity and reversal for every binary word, even when positivity fails.

Put $u_k=\exp(2\pi i k/40)$, $b_k=1-p+p u_k$ and $z_k=(u_k^{29}b_k)^h$. Projecting the total shift onto zero with the forty roots of unity and requiring a grant on the last decision gives

$$
r_{hj}-p/40=\frac1{40}\sum_{k=1}^{39}\frac{p u_k}{b_k}z_k^j,\qquad j\ge1.
$$

When $p=1/2$, omit the term $k=20$ for $hj>1$. At $h=1$ the direct test $r_1=0<p/40$ suffices.

### A finite reflection test

A stationary positive self-adjoint transfer requires the matrix with entries $r_{h(1+i+j)}-p/40$ for $0\le i,j\le38$ to be positive semidefinite. Each entry is a centered two-click product divided by the click rate. The test spans at most $77h$ intakes.

The moduli $|b_k|$ decrease strictly from $k=1$ to 20, with equal moduli only at conjugate frequencies. If any $z_k$ is nonreal, its coefficient $w_k=p u_k/b_k$ is nonzero and cannot cancel. Choose a real polynomial $P$ of degree at most 38 vanishing at all the other distinct nodes except this conjugate pair. Assign $P(z_k)$ so $w_k z_k P(z_k)^2=-1$, and the conjugate value at the other node. Interpolation on at most 39 nodes gives real coefficients by conjugacy. Using those coefficients in the matrix test gives a negative value. A negative real node with positive combined coefficient also fails, by assigning one there and zero elsewhere.

For fair grants the first node has argument $2\pi\cdot59 h/80$ modulo a turn. Its coefficient and its conjugate sum to one. Positivity therefore forces $80\mid h$. The [explicit positive walk and detector](README.md#a-transfer-for-every-binary-word) work at 80 and taking powers covers every multiple.

### Why a biased chance cannot pass

Suppose all nodes are real. Write $a=(1-p)/p>0$. Since $u_k$ is a root of unity, so is

$$
W(u_k)=\frac{a+u_k}{a+\bar u_k}
$$

for $k=5,10,15$, by dividing $z_k$ by its conjugate. These three $u_k$ are $e^{i\pi/4},i,e^{3i\pi/4}$. Put $Q=W(i)$, let $N$ be its order, and let $L=\operatorname{lcm}(N,8)$. Then $a=i(Q+1)/(Q-1)$ belongs to the field of $L$th roots of unity.

We use two elementary cyclotomic facts. A power coprime to $L$ acts as a field automorphism on the roots. Every root of unity in this field has order dividing $L$, since $L$ is even. Indeed adjoining a root of order $m$ generates the field of order $\operatorname{lcm}(L,m)$, whose degree by Euler's totient formula increases for every proper multiple of even $L$.

* If $8$ does not divide $N$, the power $1+L/2$ fixes $Q$ and $i$, hence $a$. It sends $u=e^{i\pi/4}$ to $-u$ and sends $W(u)$ to itself or its negative. Thus $W(-u)=\pm W(u)$. Cross multiplication gives $a=0$ or $a^2=1$. Only $a=1$ is allowed.
* If $8$ divides $N$, then $L=N$. Send $Q$ to $e^{2\pi i/N}$ by a coprime power. The image of $a$ is $\pm\cot(\pi/N)$. The images of $u_5,u_{15}$ have opposite real parts. Choose the one with the same real sign as the image of $a$. The corresponding image of $W$ has absolute principal argument
  $2\arctan((1/\sqrt{2})/(\cot(\pi/N)+1/\sqrt{2}))$, strictly between zero and $2\pi/N$. No $N$th root has this argument.

Thus a bias forces a nonreal node at every integer spacing. The proof needs enough funding for the finite comparisons used. It gives neither an autonomous source of fair grants nor a conversion from these receipt counts to physical time or energy.

Run `python3 -IBS sampling.py` here.
