# How far can the numerical wave frequencies be from the continuum?

The [record comparison](RECORD_LAW.md) uses the Laplacian on the closed surface obtained by gluing the received triangles with unit sides. After two subdivisions each triangle has side a = 1/4. The variational bounds below apply to the surface itself, including the twelve exceptional corners. The metric and the identification of mode rank with detector rank remain supplied.

Positive eigenvalues are counted with multiplicity, starting at j = 1 after the constant j = 0. For the 1,280-home surface the first triplet is enclosed in [0.045278, 0.045319] and the next five in [0.135370, 0.135567]. These ranges use the [numerical rank checks](enclosure.json) below. They do not require the within-group eigenvalues to be exactly equal.

## A lower and an upper trial space

The upper bound uses continuous piecewise linear functions. Their subspace is conforming, so the min–max principle gives λⱼ ≤ νⱼ for its ordered eigenvalues ν. On the vertex adjacency A with degree matrix D, the stiffness and mass pencil after a common scaling is

    K = 8(D−A)/a²,     M = D+A.

For the lower bound allow linear functions with matching means on each shared edge (the Crouzeix–Raviart space). Use the sum of the individual triangle energies E. The local basis is 1−2φᵢ for the three barycentric functions φᵢ. Its mass is diagonal, area/3 on each local entry. Its stiffness is four times the nodal stiffness. If B is the unsigned face-by-edge incidence, the assembled operator is 4(6I−BᵀB)/a². Nonzero eigenvalues of BᵀB and BBᵀ agree. The extra null directions of the former only add top frequencies at 24/a². Thus for the low eigenvalues μ use 4(6I−BBᵀ)/a².

Map u in the surface energy domain to Iu by edge means on each triangle. The gradient of Iu on each triangle is the mean of the gradient of u, by the boundary integral. Consequently for e = u−Iu,

    E(u) = E(Iu) + E(e).

Here and below the norm is the surface L² norm. On an equilateral triangle of area A₀, write m for the mean of e. Reflect e into the six triangles around one vertex, forming a regular hexagon. The boundary values match on opposite sides by translation. In fact the two noncentral vertex labels alternate around the six outer vertices, and translation matches equal labels. Thus the extension lies in the periodic energy space with periods a(3/2,√3/2) and a(0,√3). Norm squared and energy both multiply by six. The shortest nonzero reciprocal vector has length 4π/(3a), so Fourier expansion gives

    ‖e−m‖² ≤ [3a/(4π)]² E(e)

on each triangle. To bound the mean put q = |x−centroid|²/4. Its Laplacian is one and its outward derivative is constant on each edge. The edge means of e vanish, hence A₀m = −∫∇e·∇q. The mean of |x−centroid|² is a²/12. Cauchy–Schwarz yields A₀m² ≤ a² E(e)/48. Summing gives

    ‖e‖² ≤ C a² E(e),         C = 9/(16π²) + 1/48.

Take a unit u among the first j+1 continuum eigenfunctions, including the constant, with Iu orthogonal to the first j edge eigenfunctions. There are only j homogeneous conditions. For j ≥ 1,

    1 ≤ ‖Iu‖ + ‖e‖
      ≤ √(E(Iu)/μⱼ) + √(C a² E(e))
      ≤ √[(1/μⱼ + C a²) λⱼ].

Thus **μⱼ/(1+C a² μⱼ) ≤ λⱼ ≤ νⱼ**. The proof uses energy and traces on individual flat triangles. It requires no second derivatives of an eigenfunction at a cone point.

## Numerical rank checks

The [program](enclosure.py) uses sparse eigenvalue estimates only to propose shifts. For each group j through k it uses a binary shift slightly below the proposed lower endpoint and one slightly above the proposed upper endpoint. At each shift t it compares a permuted K−tM with L diag(d) Lᵀ using a unit triangular L. The number of negative diagonal entries counts negative directions of that congruence. The lower comparison allows at most j negative directions, including the constant. The upper comparison requires at least k+1.

If the symmetric residual has norm at most ε, the same counts give lower and upper endpoints padded outward by ε. Both mass matrices dominate the identity. In the vertex case summing the local quadratic forms gives D+A ≥ D/2 ≥ 5I/2. On the nonnegative subspace of the comparison form, K−(t−ε)M is nonnegative. On its negative subspace, K−(t+ε)M is negative. This proves the asserted rank bounds with the indicated padding.

The implementation estimates the residual by the maximum absolute row sum. It adds a floating-point allowance using the maximum row length of L and the row sums of |L| diag(|d|) |L|ᵀ, multiplies by four, and uses at least 2⁻¹⁸ of padding. It stops on an asymmetric permutation, invalid pivot, failed rank or estimated error of 0.001 or more. The [small checks](test_enclosure.py) compare the counts and the assembled edge matrix with dense calculations. The variational inequalities are analytic. The reported numerical endpoints and the probability calculation use floating point, with no formal interval-arithmetic certification.
