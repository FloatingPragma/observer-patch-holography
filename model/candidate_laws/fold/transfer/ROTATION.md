# Can three filters leave a rotation after their bias cancels?

[Response cone](CONE.md) · [Plan](BOOST_PLAN.md) · [Public service](boost.py) · [All branches](boost.json) · [Exact calculation](test_boost.py)

**2a · Observer measurements.** Yes on a specified sign class of Fold. The registered service uses parity and single-tip comparisons. The class takes the same fraction of any entrance preparation, yet rotates its terminal answers in a predictable direction. Seven of the eight registered cross readings exclude zero in the first cohort. One missed that criterion. A separately planned fresh comparison resolved the missed setting. These observations test the response of the instrument. A rotation of spacetime frames, a gravitational field and the final law remain open.

## Prediction before the run

Use the [one-step map](CONE.md) with $u^2+w^2=1$. At each step read the spare role at $(u,0,w)$ in its own chart with sign $a$, ask a parity with sign $s$, then release the sender with sign $h$. Compare the sender along $n$ and the receiver along Z. For $n=(n_x,0,n_z)$ the release direction is $(n_z,0,-n_x)$ in the sender's current chart. The next controller carries these same transverse, Y and longitudinal components into the receiver chart with signs $(ah,ahs,s)$. No terminal direction is chosen from a predicted rotation angle.

Let $q=as$ and write $v=(t,r)$. The unnormalized response in the corrected chart is
$$
 2F_q v=(t+qw\,n\cdot r,\quad u r + n[(1-u)n\cdot r+qw t]).
$$
Place two filters with $(u,w)=(3,4)/5$ along $Z$ and $(56,0,-33)/65$. We used rational directions to keep every question inside the registered domain. The settings were found by searching for rational sides with a rational closing axis. For two positive signs, applying the doubled maps to $(1,0)$ gives a time component of $1097/1625$ and a vector of length $928/1625$. To cancel it, choose
$$
 n_3=(-1813,0,-516)/1885,\qquad
 (u_3,w_3)=(585,928)/1097.
$$
This closes the bias of the scalar coordinate. It leaves no free orientation adjustment. Multiplication for three positives or three negatives gives
$$
 F_{q,3}F_{q,2}F_{q,1}
   ={1053\over43880}\begin{pmatrix}
 1&0&0&0\\0&C&0&S\\0&0&1&0\\0&-S&0&C
 \end{pmatrix},\qquad (C,S)=(48393,25424)/54665 .
$$
Thus the two closed classes together have probability $1053/21940$. Reversing all X components of the comparison axes reverses $S$. Removing all three polar tilts leaves the identity on the closed classes, with total probability $1/4$. The axes, moving chart convention and terminal settings remain in that control. The [branch check](test_boost.py) compares the actual two-tip update to matrix multiplication for all eight classes and both terminal signs, including the much more frequent open paths.

## What was measured

Homes 2 and 3 or 10 and 13 open one positive pole and one X helper. Each row gives the signed mean among closures with the number of closures in parentheses. Each cell starts with 4,096 releases.

| Homes | Setting | Z to X | X to Z | X to X | Z to Z | Y to Y |
|---:|---|---:|---:|---:|---:|---:|
| 20 | Ordinary | 0.466 (206) | −0.473 (182) | 0.850 (200) | 0.923 (209) | 1 (193) |
| 20 | Mirror | −0.500 (216) | 0.273 (198) | 0.901 (202) | 0.849 (185) | 1 (205) |
| 20 | Zero tilt | 0.011 (1,027) | 0.016 (986) | 1 (1,000) | 1 (1,012) | 1 (1,003) |
| 80 | Ordinary | 0.495 (186) | −0.622 (196) | 0.871 (202) | 0.909 (198) | 1 (193) |
| 80 | Mirror | −0.510 (200) | 0.503 (181) | 0.859 (199) | 0.913 (183) | 1 (189) |
| 80 | Zero tilt | 0.044 (977) | 0.080 (1,020) | 1 (1,049) | 1 (991) | 1 (994) |

The planned simultaneous intervals cover the thirty closure rates and thirty conditional predictions under fresh ideal proposals. They include zero for both cross readings of each control. **The original detection criterion failed** at the 20-home mirror X to Z reading. There 126 positives and 72 negatives give $3/11$ with radius 0.3081 rounded up. The original failure remains in the tests.

The [new plan](MIRROR_PLAN.md) reserved 8,192 trials per size for that pair. The [separate records](mirror.json) give $195/397$ on 20 homes and $196/372$ on 80. The radii are below 0.218 and 0.225 respectively. Both exclude zero. The log likelihood ratios against a fair terminal sign were 49.86 and 53.41. No data were pooled. The fresh result concerns this pair only.

## Replay

~~~sh
python -m model.candidate_laws.fold.transfer.boost --workers 4
python -m model.candidate_laws.fold.transfer.mirror --workers 4
python -m pytest -q model/candidate_laws/fold/transfer/test_boost.py
~~~

Both native Python replays compare all deliveries across the homes. Class order is lexicographic on the three q signs, then the terminal sign, minus first. Each SHA-256 covers ordered batch digests. Each batch hashes the ordered binary SHA-256 digests of the full 128 packed histories. The first release per batch repeats in reverse service order. The exact implication uses the calibrated questions and installed memory of Fold. Equal event probabilities across inertial observers or a proper time interval would require a separate identification.
