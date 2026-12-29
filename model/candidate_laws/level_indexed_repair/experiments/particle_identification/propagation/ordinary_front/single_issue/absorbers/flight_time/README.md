# Observer 390 resolves an early arrival, a tie and a late arrival

Observer 158 buys two tickets on one visit. They leave through different doors. One travels through a science guide, the other through a fixed fourteen-contact reference guide. Both end at observer 390, who knows their final payers from single-path calibrations. **Adding one two-contact detour brings the science issue into the same receiving visit as the reference. Adding both detours takes it past the reference.** No other station needs to tell 390 the time. [Plan](PLAN.md) · [Instrument](bench.py)

### 2a, 2b · The two readings at one receiver

| Science contacts | First two payers on 390’s ordinary Level 202 book | After reversing only 390’s incoming priority |
|---:|---|---|
| 12 | 387, then 385 | 387, then 385 |
| 14 | 385, then 387 | 387, then 385 |
| 16 | 385, then 387 | 385, then 387 |

The two issues at 158 are consecutive entries in its first batch. The reference path is internally disjoint from each science path. At 390 a change of incoming priority can reverse two receptions only when both are available in the same visit. The table therefore resolves a three-way comparison on local books, including a positive check of the instrument at its tie. The two source issues have no measured physical launch-time difference. A visit groups transactions, and its duration in seconds is open.

Give 158 one further grant. Its third door now fires. In all three races the **entire earlier book at 390** is preserved through its first payment to 385. A new third receipt comes from 389 along a twenty-contact path. It pays for 390’s second purchase, witnessed by 387. With just the late door open, 390 hears only 389 and pays nobody. With the science and late doors alone, it hears from 387 and 389 and can pay once. The receiver can double its completed work from one purchase to two with exactly the same leading event. The additional work has a separately counted arrival. [Level 202 books](level202.json.gz) · [Independent bilateral reader](read.py)

### Which spheres give the reading?

We repeated all 42 preparations on each of **complete Levels 4 and 5** and the bounded Level 202 opening. The incoming slot order can differ between levels. Interpreting the slots with that receiver’s roster gives the same early, tied and late comparison and the same extra purchase. [Level 4 books](level4.json.gz) · [Level 5 books](level5.json.gz)

For every integer level from 4 through 202 the oriented physical side map preserves every enrolled contact with its reverse side, including the next door at each purchasing station. Each visited station is a working station. Start with the specified one-resident guides, two vacancies and source surplus, and allow both receiving priorities as instrument settings. Only a station with an arrival or an original surplus can issue. Induction thus confines every payment to the archived paths and purchases through visit 21, for any exterior filled to at most one with no incoming funding. This proves the comparison on that mounted domain even when the whole sphere is too large to allocate. At Level 3 the same door at 196 pays 771 instead of 387. This tests the transfer argument against a different contact map. The preparation concerns a deliberately released excitation. Its abundance in a settled universe is a separate question. [Finite geometry check](levels.py) · [Native acquisition](acquire.py)

### When would a timing measurement bound rest mass?

Suppose the same freely propagating species can be launched at two independently calibrated **single-event total energies** with ratio $a=E_h/E_l>1$. In a common inertial frame assume the relativistic dispersion law. Write $x=(mc^2/E_l)^2$ and $q=v_h/v_l$. Then

$$q^2(1-x)=1-x/a^2,\qquad x=\frac{q^2-1}{q^2-a^{-2}}.$$

This follows from $v/c=\sqrt{1-(mc^2/E)^2}$. Exact equality of the two speeds forces zero rest mass under these hypotheses. At $a\ge2$, a measured bound $1\le q\le1.01$ would give $x\le67/2567$, or $mc^2/E_l\le0.162$. These numbers specify an example instrument tolerance. [Particle Data Group kinematics, §49.1](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-kinematics.pdf)

One way to measure $q$ uses two physical baselines with the same length increment at both energies. If durations obey $T_{i,j}=b_i+g L_j/v_i$ for a common positive clock gain $g$ and baseline-independent delays $b_i$, then $q=(T_{l,2}-T_{l,1})/(T_{h,2}-T_{h,1})$. Both absolute ruler and absolute clock units cancel. The timing must follow the energy-selected pulse. A delay that grows with guide length enters the measured slope. Here 390 reads order and a batch tie. It has measured neither a ratio of physical elapsed durations nor two energies for the same counted projectile. Counting the late contribution as added energy of the first would give a spurious zero-mass inference. The two-energy test concerns masslessness. Identifying the electromagnetic excitation further requires its optical or electromagnetic response.

Run `python3 -IBS read.py` and `python3 -IBS levels.py`. In the law’s Python environment `python3 -IB acquire.py` reacquires all 126 preparations.

A [five-contact arrival](fastest_routes/README.md) contains two distinct branch reports even though a causal chain through both would need seven contacts. This constrains the interpretation of a fastest signal as a direct null ray independently of absolute speed units.
