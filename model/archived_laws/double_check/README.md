# Double Check

[Scorecard](SCORECARD.md) · [Law](law.py) · [Memory](records.py) · [Receipts](records/receipts.json) · [Settled runs](records/settled.json)

**The repair law as error correction on the holographic screen.** Double Check is an [archived repair law](../README.md#double-check). Its local repair reaches global consensus on every sphere tried. Its settled sphere holds nothing that can move, so coherent dynamics is open at its first premise.

## What it does not carry

- **No wave.** Every move of a failed check follows a check that reads it, and every settled patch has a flat spectrum. [Why nothing interferes](#why-nothing-interferes)
- **No odds other than certain and fair.** An answer either repeats or is a fair coin.
- **Three of the fifteen half-turns of the cell.** The complete twelve-port response is absent.
- **The third way is asked by an experiment.** Left alone the law asks two ways, and two stored signs per side reproduce each of its records.
- **No entropy response to matter.** A failed check changes no patch entropy, so the gravity rows have no source.

## The law

Each side between two homes holds one sign. It can be asked three ways, called turn, agree and both.

1. **Corner check.** A vote passes around the homes of a corner. It is the product of agree over the sides at that corner.
2. **Home check.** A home turns itself once. This is the product of turn over its three sides.
3. **Try again.** A corner whose vote came back reversed asks turn on one of its sides. A home that read a change asks agree across one of its sides.
4. **Memory.** A question that the kept answers settle gets the settled answer. Any other question gets a fair coin, and the new answer erases exactly what cannot be kept with it.

Corners and homes act in any order. Every home records each answer it takes part in. The run is a deterministic computation from its seed, and for a home inside it an unsettled question is a fair coin.

## What the records show

### Settlement

From an empty memory every stored run settles, on spheres from 20 to 81,920 homes. The [settled runs](records/settled.json) give activations, sweeps and journal digests. The Python sampler and the C sampler write byte-identical journals at 20 and 80 homes, which the tests reproduce.

### Rims read what is inside

On a disc of homes the vote around the rim equals the parity of failed corners inside. The joint turn of the rim equals the parity of odd homes inside. The readings change no check. A disc leaves open one question fewer than it has rim corners with a side leading outside. [Receipts](records/receipts.json)

### Three ways and one sign

Three sides that share no home and no record are each asked one of two ways. The four products score 4 with kept answers. Answers stored at the sides cannot exceed 2, and the stored control scores −2. The whole difference is one sign: the question both on two sides equals minus the product of their turn answer and their agree answer. The spheres in this comparison are prepared settled, so it is a calculation on the law. The three ways and this sign are declared in the memory.

### Failed checks

Failed checks appear and vanish in pairs of one kind. A failed check moves by a random walk and ends when it meets another. The [counts at fixed sweep marks](records/decay.json) follow diffusion with pair annihilation in two dimensions, a density that falls as (ln t)/t. The predicted coefficients, with no fitted number, are 0.276 per corner and 0.414 per home. The measured corner value falls from 0.38 at 16 sweeps to between 0.24 and 0.30 beyond 3,000 sweeps. The home value lies between 0.37 and 0.44. These counts read the sampler state, so they are a calculation on the law.

## Arguments

### The memory rule

Four requirements fix the memory. An asked question repeats. Kept answers that can be held together with the asked one stay. Two questions that exclude each other are never both kept. An unsettled question is fair, because reversing a kept answer that excludes it maps the memory to itself and swaps the two outcomes. The input is which questions exclude each other and the sign of the product of the three ways.

### The entropy optimum on discs

Take a cover of the sphere by discs. Every kept answer supported in a disc is a product of the checks inside it. The settled family is therefore the unique family of largest entropy with those checks certain. An annulus also holds a loop answer that is fixed from outside, so the statement needs a cover closed under filling.

### Why nothing interferes

A failed check moves only after a corner or home has read it. Its place is on record before each step, so no path stays unrecorded and no two paths interfere. This holds for every retry rule and every sphere size.

A settled sphere keeps as many answers as it has sides. Every sign is fixed by a check and no free part is left. Each patch state is flat on the answers it allows, so the modular flow of a patch is the identity and supplies no clock.

## Reproduce

In the [model environment](../../README.md), run from the repository root.

~~~sh
python -m model.archived_laws.double_check.run
python -m pytest -q model/archived_laws/double_check
python -m model.evaluation.scorecard --check
cc -O2 -o settle model/archived_laws/double_check/settle.c && ./settle 1 2026122300100
~~~

## Prior work

The checks are those of the surface code of A. Kitaev, [Fault-tolerant quantum computation by anyons](https://arxiv.org/abs/quant-ph/9707021), Annals of Physics 303, 2 (2003). E. Dennis, A. Kitaev, A. Landahl and J. Preskill treat it as a memory with repeated checks in [Topological quantum memory](https://arxiv.org/abs/quant-ph/0110143), J. Math. Phys. 43, 4452 (2002). The memory of kept answers follows S. Aaronson and D. Gottesman, [Improved simulation of stabilizer circuits](https://arxiv.org/abs/quant-ph/0406196), Phys. Rev. A 70, 052328 (2004). The three-ways test is that of N. D. Mermin, [Extreme quantum entanglement in a superposition of macroscopically distinct states](https://doi.org/10.1103/PhysRevLett.65.1838), Phys. Rev. Lett. 65, 1838 (1990). The stored control is the toy theory of R. W. Spekkens, [Evidence for the epistemic view of quantum states](https://arxiv.org/abs/quant-ph/0401052), Phys. Rev. A 75, 032110 (2007). The entropy of a patch follows A. Hamma, R. Ionicioiu and P. Zanardi, [Bipartite entanglement and entropic boundary law in lattice spin systems](https://arxiv.org/abs/quant-ph/0409073), Phys. Rev. A 71, 022315 (2005). The decay of the failed checks follows B. P. Lee, [Renormalization group calculation for the reaction kA → ∅](https://arxiv.org/abs/cond-mat/9311064), J. Phys. A 27, 2633 (1994).
