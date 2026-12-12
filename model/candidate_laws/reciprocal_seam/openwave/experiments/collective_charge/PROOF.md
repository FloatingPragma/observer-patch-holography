# The five traces with arbitrary copy numbers

[Measured comparison](README.md) · [Formal identity](Trace.lean) · [Coefficient check and exceptions](algebra.py) · [All numbers](receipt.json)

Use the exterior components of the supplied three-colour, two-weak module. Let sᵢ, mᵢ and tᵢ be nonnegative integer multiplicities of components with i colours and respectively 0, 1 and 2 weak levels. Count them with the same left-handed convention throughout. A conjugate represented by a different exterior component has its own nonnegative multiplicity. There is no hypothesis on the count of families. Require the weak single m₀ to occur, and a nonzero weak mean. Rescale to make that mean −1. Let the colour mean be x, unknown.

## A polynomial obstruction

For each (i,j) set q = ix−j, c = (1,3,3,1)ᵢ, w = (1,2,1)ⱼ. Multiply the following coefficients by the multiplicity of that component and sum.

| Symbol | Trace | Coefficient |
| --- | --- | --- |
| C | Cubic colour | w times (0,1,−1,0)ᵢ |
| M | Two colour and one central | wq for i = 1,2 and zero elsewhere |
| V | Two weak and one central | cq for j = 1 and zero elsewhere |
| G | Gravitational | cwq |
| U | Cubic central | cwq³ |

The [earlier theorem](../../row_12/forced_response/README.md) uses four conditions on sets, including parity. Here use all five continuous equations, allowing arbitrary repetitions. Put

    D = m₀ + t₀ + 3(s₂ + m₂) + s₃ − t₃.

The exact identity is

    U = −6x(x−2)(x−1)C − 18x²M − 6V
        + (9x²−6x+4)G + 6x(3x−2)D.

One verifies it separately for each of the twelve rows, without dividing by any candidate charge. [Lean](Trace.lean) verifies the polynomial and the following implication over real x and natural multiplicities. If the traces all vanish then x ≠ 0, since V at x=0 is negative. Consequently either **3x=2** or

    t₃ = m₀ + t₀ + 3(s₂ + m₂) + s₃.

In particular, if t₃ is absent, **3x=2**. A top component (3,2) needs three separate colour stocks and the two weak levels. Even using the registered weak double, four owners are necessary. Thus every permitted census on at most three owners per component selects the balanced direction, whatever the copy numbers. This is a statement about components of the stated exterior grammar. A general composite could have other transformation properties.

## How many top components permit an escape?

Also require even doublet count m₀ + 3m₁ + 3m₂ + m₃. The following integer argument and examples extend the polynomial result. Assume 3x ≠ 2 and write y = 3x, K = t₃. At K ≤ 2, the displayed count forces s₂ = m₂ = 0 and K = m₀+t₀+s₃. The cubic colour equation now gives

    N = s₁ + 2m₁ + t₁ = t₂.

First suppose any colour triplet or antitriplet occurs. Then N > 0 and M gives (y−2)N = 2(m₁+t₁). So y > 2. Subtracting three times M from G removes every coloured contribution. The remaining equations are

    2(m₀+t₀) = y s₃ + 2(y−1)m₃ + (y−2)K,
    m₀ = (y−3)m₁ + (y−1)m₃.

Here s₃ = 0, since a positive s₃ would leave m₀+t₀ ≤ 1 with a right side above 2. Thus

    y = (4K+2m₃)/(K+2m₃),    0 ≤ m₃ < K.

At m₃ = 0 one gets y=4, hence m₁+t₁=N and s₁=m₁=0. V would give m₀=0. Otherwise K=2, m₃=1, y=5/2 and m₀=(3−m₁)/2. The only positive integer possibility is m₀=m₁=1. That gives **five doublets**, failing parity. This proves the two-copy bound with coloured matter.

Without a colour triplet or antitriplet, K=1 still forces m₀=1 and t₀=s₃=0. Substitution of V into G then gives y=2. At K=2 the bound can fail. These explicit counterexamples use the [original trace code](../../row_12/forced_response/forced_response.py) as a second check. The entries in each column are multiplicities for i = 0, 1, 2, 3. The vacancy count is immaterial.

| Census | s | m | t | Doublets | x |
| --- | --- | --- | --- | ---: | ---: |
| One plus three exterior levels | 0,1,0,1 | 1,0,1,0 | 0,1,0,0 | 4 | 2/3 |
| No triplets | 0,0,0,1 | 1,0,0,3 | 0,0,0,2 | 4 | 4/9 |
| Coloured, fails parity | 0,2,0,0 | 1,1,0,1 | 1,0,4,2 | 5 | 5/6 |
| Coloured, all six pass | 0,2,0,0 | 1,4,0,1 | 2,0,10,3 | 14 | 14/15 |

The last row fits even a four-site counting rule that treats every distinct placement as a possible copy. With weak levels compressed, there are 4 choose i ways to place colours, and, if j > 0, a further 4−i positions for the weak label or double. That is a generous capacity assumption. The measured contact response tests whether those locations constitute independent persistent labels.

## The two material aliases can pass all six equations

For every rational 3/2 < y < 3 the following multiplicities, multiplied by a common denominator d, give an explicit competing census.

    m₀ = (2y−3)d,   s₁ = (3−y)d,   t₁ = (y−1)d,
    m₂ = d,         s₃ = (3−y)d,   t₃ = (y+3)d.

All other components are absent. Direct polynomial substitution gives the five zeros, and 2yd doublets. For the [lifted responses](../../row_12/response_selection/lift/README.md) with y = 74/49 and 362/241 this construction uses 221 and 1085 copies respectively of the top component. These are witnesses, without a minimality claim on those large counts. Thus the chiral equations alone do not distinguish even those aliases when multiplicities are unrestricted.

## What remains electrically unselected

The balanced direction gives the central ratio of one colour stock to the magnitude of the weak determinant as x/2 = 1/3. If the electric response is this central current plus a traceless weak diagonal, the weak outputs in determinant units can still be (−η,η−1) for any η. In each doublet the two opposite displacements cancel in the linear trace. In the cubic trace they add a common multiple of V, which is already zero. The [controls](test_groups.py) include η=0, 1/2, 2/3 and 1. Neither the count identity nor the material detector selects the measured upper as neutral. The absolute reference, identification of the electric current, and assignment of actual chiral species are separate premises.
