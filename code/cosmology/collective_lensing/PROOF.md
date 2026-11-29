# Source counts, spatial power and a finite-support contrast

Write the source count in one pool as M = D 1[N>0] + beta N, with D = alpha 48 n + gamma and N binomial with n opportunities and success probability w. The measured native law fixes alpha = 38/1155, beta = -1780/124509 and gamma = 131792/622545. For n >= 1 every M is nonnegative, including M = 0 on a quiet pool. Let S = 1-(1-w)^n and mu = nw. Direct multiplication of the active indicator by N gives

E M = DS + beta mu,

Var M = D² S(1-S) + 2 D beta mu(1-S) + beta² nw(1-w).

A stationary translated cubic partition of side L with independent pool marks, and uniform density inside each pool, therefore has the continuous power

P_total(k) = f² L³ Var(M)/(E M)² times the orientation average of product_j sinc²(k_j L/2).

Here f is the source fraction of the mean total gravitating density. A global orientation average specifies the isotropic comparison. Uniform density makes the ensemble mean constant across the partition. The source is an operational ordinary-equivalent count, whose conversion to a gravitational density is a physical hypothesis. Independent contact chains do not prove independence of astronomical pools.

For the finite-support test allow arbitrary nonnegative density profiles inside each pool, correlated with its active mark. Require their ensemble mean density to be uniform inside the pool, for example by a uniform translation on its periodic guide. This removes coherent power at reciprocal-lattice points. Let A(k) be a pool's Fourier mass relative to its centre. If the profile lies within radius R and kR < pi, then the orientation average of its real amplitude is at least M sinc(kR), because sinc(kr) decreases for 0 <= kr <= pi. Jensen's inequality and the quiet-pool probability imply

average_direction Var A(k) >= (1-S)(E M)²/S times sinc²(kR).

One way to see the indicator bound is to condition the real amplitude on activity. Its variance includes the between-activity contribution S(1-S) times its conditional mean squared. The within-activity variance is nonnegative. The directional Jensen inequality then applies to the conditional mean. Also average_direction Var A(k) <= E M² by the triangle inequality. Thus, after absorbing E M² into a free nonnegative amplitude, the power window is bounded below by eta sinc²(kR) for kR < pi, and above by one, where

eta = (1-S)(E M)² / (S E M²).

Zero is a valid lower bound for kR >= pi. This includes a density localized relative to a uniformly enrolled parked guide source. A mode chosen at one fixed cosmic address without the stated ensemble averaging has another mean field and requires its full coherent contribution. Correlations between different pools also add cross terms outside this independent-pool result.

The specified positive FLRW line-of-sight kernel and nonnegative ACT band windows preserve these inequalities. If lower and upper binned windows are l and u, every admissible band mean obeys m_j >= (l_j/u_i) m_i. Set v_i=l_j/u_i, v_j=-1 and all other v=0. Then v dot m <= 0. For observed y and covariance C, every admissible mean obeys

(y-m)^T C^-1 (y-m) >= max(0, v dot y)²/(v^T C v).

This follows directly from Cauchy-Schwarz in the covariance metric. Choosing a contrast after reading the vector is allowed for separating a fixed joint confidence ellipsoid: every contrast is a necessary consequence of membership in that same ellipsoid. It does not turn selected one-dimensional tails into independent tests. A radius crossing obtained from this lower bound is a necessary radius, not a feasible profile construction at the crossing.

The projection uses the Limber weak-lensing approximation, flat FLRW distances and a linear Poisson mapping for the total density contrast. The frozen branch transports the same comoving density contrast through the past light cone. The growth branch multiplies its power by g(z)², where g solves the explicitly supplied pressureless linear growth equation with smooth radiation and constant vacuum and is normalized at zero redshift. The rare pool amplitudes are not in a small-density-contrast regime; this extrapolation supplies a comparison rather than a nonlinear structure-formation solution. Native free writing relaxes the repaired word populations and supplies neither cosmic history. The ACT Gaussian compression is used with its complete lens-only covariance and Hartlap correction. Its nominal Gaussian ellipsoid is conditional on that error model; no covariance for a highly non-Gaussian alternate sky is derived here.

# Finite populations and the weak-field domain

There is a distinction between an ensemble mean and a typical observed volume. The expected active-pool count in a comoving ball is its volume times S/L³. Counting fully contained and intersecting cubes bounds the number of eligible pools between the volumes at radii chi minus and plus sqrt(3)L, divided by L³ and rounded outward. The all-quiet probability is therefore bounded by the corresponding powers of 1-S. The receipt retains logarithms to avoid silently rounding a small positive probability to zero.

For the mass identification used in the projection, the mean active mass is rho_x L³/S. Eliminating G with rho_x = 3 (100 km/s/Mpc)² omega_x/(8 pi G) gives the dimensionless compactness at the circumscribed pool radius R:

2 G M_active/(c² R) = 3 omega_x (100/c)² L³/(4 pi R S).

Every active count obeys M >= D + beta n, because beta is negative and 1 <= N <= n. Multiplying the expression above by S(D+beta n)/(E M) gives a lower bound for every active pool. This algebraic diagnostic uses no absolute SI Newton constant or particle assignment. Values near or above one are outside the weak-field continuation used for the projected bandpowers. An expanding or pressure-supported nonlinear spacetime requires its own source and geometry solution. The nominal ACT Gaussian covariance also does not describe arbitrary rare, highly non-Gaussian populations. Covariance distances for such settings are formal continuation diagnostics, not coverage-certified exclusions.

# A local source of correlated access records

An independent bank of native third-head reads supplies flags Y_j with probability f at a fixed imaged filling. Each recipient retains a uniform choice of one of its four face neighbors and copies that neighbor's already classical flag to its repair shutter. Its local source and receiver copies are independent of that bank. These choices are recorded, including zero flags. Two distinct recipients share a flag with probability equal to the number of common face neighbors divided by 16. Thus their flag covariance is f(1-f) times that fraction. It is nonzero at four axial offsets of length two and four diagonal offsets of length sqrt(2), and zero beyond two cells.

The single-recipient variance is f(1-f). Summing the covariance gives the dimensionless structure factor

S(kx,ky) / [f(1-f)] = 1 + [cos(2kx)+cos(2ky)]/8 + cos(kx)cos(ky)/2.

Its zero-wave-number value is 7/4. The actual native source tables give exact blind and informed pair changes D0 and D1, plus the common reference odds o. The conditional modular reading is Q0 + (Q1-Q0)Y with Qi=-Di log(o). Hence its covariance is (Q1-Q0)² times the flag covariance. Two fresh conditional receiver copies have a bright-reading covariance equal to (D1-D0)² times the independently measured mixed fringe gain squared times that same flag covariance. Single-shot receiver variance contains an additional local Bernoulli term; the table reports cross-copy covariance, not that marginal shot variance.

This is a forward correlation rule for committed shared records. At the image width of 0.8 kpc its correlation support ends at 1.6 kpc. It concerns the native two-head modular and receiver instruments, which require the stated reference odds. It does not identify their signed readings with the nonnegative gravitational mass mark used by the ACT comparison. A theorem equating the regional source to this record field would be an additional physical premise.
