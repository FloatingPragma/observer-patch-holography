# Which quadratic attains the bound?

The [two-sided bound](REFERENCE_FLOOR.md) gives an interval of width $10^{-11}$. In the **full real quadratic space** one can also specify the optimum exactly. This need not be the optimum within squared contrasts of contracting references.

Number the nodes from zero by $5j+k$ in [the preparation grid](VISIBILITY.md#records-and-test). Let H be the quadratic taking the following prescribed values.

| Node | 7 | 10 | 11 | 12 | 13 | 14 | 15 | 19 | 22 |
|---|---|---|---|---|---|---|---|---|---|
| H | −1 | 1 | 1 | −1 | 1 | −1 | 1 | −1 | −1 |

The exact constant is **the maximum of H on the sphere**. No fit or choice among other sign patterns enters this description.

The [replay](sharp_reference.py) certifies that the nine interpolation nodes are independent and that H has magnitude below one on the other sixteen. Apply the same angular subdivision as in the two-sided bound with the cutoff $L=1.99055120424$. In 98 final boxes the bound with L passes. In the remaining eight, every interpolation coefficient has the sign in the table. Consequently any quadratic P of nodal maximum m satisfies $|P(n)|\le m H(n)$ in those eight boxes, by the triangle inequality with equality for H.

The two-sided proof gives a witness of ratio greater than L. Thus $\max H\gt L$ since the witness reaches its maximum magnitude, after the permitted symmetry, in one of the eight boxes. Any P either has ratio at most L or has its maximum in one of the same eight boxes after a symmetry. This proves the optimum, including attainment.

## How to verify the signs

Write A for the exact matrix of the nine feature rows, V for the inverse of the rounded matrix in **unscaled** units and $d_i$ for the sum of absolute entries of column i of V. Put $s=\sum d_i$. Each entry in column i of $AV-I$ has magnitude at most $\eta d_i$ with $\eta=10^{-16}$. The maximum absolute row sum is at most $\eta s\lt 1/2$. Hence A is invertible.

For a feature row f, let $\lambda=fA^{-1}$ and compute $\tilde\lambda=\tilde f V$ with the rounded row. Since $|f_j|\le1$, the identity $\lambda=fV-\lambda(AV-I)$ gives

```math
\Vert \lambda\Vert _1\le s/(1-\eta s),\qquad |\lambda_i|\le d_i/(1-\eta s),\qquad |\lambda_i-\tilde\lambda_i|\le \eta d_i(1+s/(1-\eta s)).
```

Check the unused sixteen nodes by applying the last bound to the signed sum of coefficients. At each of the four corners of a signed box the computed signed coefficient divided by $d_i$ exceeds

```math
\eta(1+s/(1-\eta s))+2.03h^2/(1-\eta s).
```

The second term covers bilinear interpolation of the exact coefficient, itself a quadratic. This proves the signs throughout the box.

## An algebraic specification

Write $H(n)=c+2b^T n+n^T G n$ with G real symmetric, using the feature basis. Equivalently the answer is the least y for which a real t makes

```math
\begin{pmatrix}tI-G&-b\\-b^T&y-c-t\end{pmatrix}
```

positive semidefinite. Testing the form on $(n,1)$ gives the upper bound. To attain it, start with t above the largest eigenvalue and decrease t until $(tI-G)^{-1}b$ has unit norm. If it never reaches one before the top eigenvalue, b is perpendicular to the top eigenspace. Use the limiting vector and add a component in the top eigenspace to reach norm one. In both cases the resulting n satisfies $(tI-G)n=b$. With $y=H(n)$ the form on $(u,v)$ is $(u-vn)^T(tI-G)(u-vn)\ge0$. All entries of H are determined by algebraic data.

Run **python3 -IBS sharp_reference.py**.
