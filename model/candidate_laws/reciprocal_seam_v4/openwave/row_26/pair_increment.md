# Which colour changes identify partners?

**Two active holders have cancelling changes exactly when they share a contact.** In one registered layer the minimum signal for a wrong pair is **3/4**, even with arbitrary initial colour correlations or entanglement with spectators. Two waiting holders also cancel. Their separate readings distinguish this case.

[Six-holder experiment](pair_ruler.md) · [Integer certificate and twelve-ray replay](test_pair_increment.py) · [Binary comparisons](response_action.md)

## 2a · What the observers compare

Use 288–291–290–481–483–480 on Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This is a theorem and a detector calculation for a supplied follow-up. Match the start and end of one continuing record per holder, including waits. Require a single disjoint layer of equal-charge three-colour contacts and waits, with the same preparation on fresh trials. No stationarity is needed.

Choose one common ray uniformly from the four [bases](one_visit.md). Each observer writes +1 on a match and −1 otherwise, preserving coherence within each answer. Let h(X,Y) be the mean product of the two signed answers on an independently repeated trial. For one holder i and another j denote the pre-visit questions by A,B and the post-visit questions by X,Y respectively. At one time the two different sites can be measured together. Across the visit the earlier measurement is invasive. Keep every trial. Form

    Wᵢ  = (9/4)[1−h(A,X)],
    Wᵢⱼ = (9/8)[4 + 2h(A,B) + 2h(X,Y)
                     − 2h(A,X) − 2h(A,Y) − 2h(B,X) − 2h(B,Y)].

Each cross-time product is the expectation of the symmetrized operator product by the two-branch projection identity. Thus Wᵢ and Wᵢⱼ are 9/8 times the mean squares of Δᵢ and Δᵢ+Δⱼ respectively, where Δᵢ=U†ZᵢU−Zᵢ and Z=2|ray⟩⟨ray|−I. No four-answer history is assumed. An absolute error ε on each h costs at most 9ε/4 and 27ε/2. For the registered turns **ε<1/36** separates both tests at threshold 3/8.

## 1 · Exact bound on every input

For two distinct sites the ray average of ZᵢZⱼ is Sᵢⱼ/3, where S exchanges the two colours. Indeed the sum of ray projectors tensor themselves is I+S. The nine flat rays give matrix entry one when the two indices on each side have equal sum and sum of squares modulo three, zero otherwise. This identifies the unordered pair. The three coordinate rays add the second unit precisely on repeated indices. Using only that coordinate basis would give a false zero on the all-equal word.

Write a contact on sites 1,2 as exp(iθP) up to common phase, with P=S₁₂. The registered turn has θ=π/4. Put s=sin θ and V=exp[i(θ−π/2)P/2]. Since P anticommutes with Z₂−Z₁,

    Δ₁ = (Z₂−Z₁)(s²I−i s cos θ P) = s V†(Z₂−Z₁)V,     Δ₂ = −Δ₁.

Thus partners cancel. The individual averaged operator is (3/4)s²(3I−P). Its two eigenvalues are 3s²/2 and 3s², with multiplicities six and three. Pairing with a wait gives the same reading. Once the partner is identified, s²=(1−h(A,X))/(1−h(A,B)), with denominator at least 2/3.

For holders 1,3 on disjoint contacts 12,34 set Q=S₃₄, let t be the second sine, and define

    C = S₁₃+S₂₄−S₁₄−S₂₃,        η=s²+t².

The two rotations V commute and are independent of the ray. Removing them by conjugation gives the operator for W₁₃ as

    (3/4)[s²(3I−P) + t²(3I−Q) + st C].

The [integer check](test_pair_increment.py) uses all 81 four-site words. C reverses both P,Q signs. In the equal-sign sectors of dimensions 36 and 9, C²(C²−12I)=0 and the trace of C² is 72 in each. Thus C couples six pairs with strength √12. In the two opposite-sign sectors of dimension 18, C²=4I. Diagonalizing these two-by-two blocks and retaining the uncoupled dimensions gives

| Eigenvalue before the factor 3/4 | Multiplicity | Registered value including 3/4 |
|---|---:|---:|
| 3η−√(η²+12s²t²) | 6 | 3/4 |
| 2η | 48 | 3/2 |
| 4η | 21 | 3 |
| 3η+√(η²+12s²t²) | 6 | 15/4 |

The least reading is at least 3η/4 since 4s²t²≤η². This applies even to unequal or oppositely signed turns. A multiple of π acts as a wait. Without a lower bound on nonzero exchange strengths, the finite noise threshold need not persist.

The inequalities are operator bounds. Tensoring by spectator identities and averaging over mixtures preserves them. The test also builds both signed branches for all twelve rays and checks the resulting operators directly. This identifies active pairings within the specified contact family. It does not determine the orientation of every turn, distances, elapsed proper times or a common spacetime metric.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_increment"
~~~
