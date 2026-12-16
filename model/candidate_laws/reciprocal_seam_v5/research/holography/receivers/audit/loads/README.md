# How a later public comparison reveals a placement

**2a · Observable.** Use only the public pair of incoming loads at each service and the local succession of those services on the [v5 pass](../../../../../SPEC.md#primary). Opening loads for owners with services are their first local readings. [The detector](detect.py) receives the contact list, local order and these pairs. Depth orders contacts at one home. It supplies no elapsed time.

Select homes $w$ in increasing index with opening 0 or 2, at least two services and only initially single active neighbours. Accept if none of those neighbours belongs to a previously accepted star. Let $p$ be the first served neighbour of $w$. Before its first odd comparison, $p$ remains single. Since $w$ still has its opening load at that meeting, the first odd comparison at $p$ occurs by then.

If earlier, read $p$ at its very next service. If at that meeting, read $w$ at its very next service. Each chosen reader necessarily has this next comparison. Its incoming load equals exactly one of the two distinct earlier inputs. Retaining its own input means stay. Receiving the other means exchange.

**1 · Distinctness and capacity.** Selected peers are distinct. Two of them cannot share their first odd comparison because both would still be single. For fixed openings and service order, the chosen endpoint at each selected tie is decided before that tie's outcome. In a full history each star is selected exactly once. Under fresh conditionally fair odd placements, an arbitrary prescribed stay/exchange vector on $m$ stars has probability $2^{-m}$. Indeed force the prescribed bit whenever the corresponding first odd tie occurs, leaving all other conditional choices unchanged. Each resulting history has original probability $2^{-m}$ times its forced probability. This proves a public record support bound of $2^m$ and $m$ bits of conditional entropy under that branch law. It does not assign fresh randomness to a fixed archived seed.

## Verification

[Receipt and hashes](result.json) for campaign 20261216-v5-r13952-02, seed 2026120113, shot 0. The sharp placement bytes and their independent addressed draws are checked **after** the incoming-load detector. Substituting the reader's terminal load for its next incoming reading can select the wrong bit or match neither input.

| Level | Distinct ties | Read $p$ | Read $w$ | Stay | Exchange | Terminal wrong | Terminal impossible |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 6 | 1 | 5 | 2 | 4 | 2 | 0 |
| 2 | 19 | 1 | 18 | 7 | 12 | 3 | 1 |
| 3 | 101 | 14 | 87 | 42 | 59 | 30 | 1 |
| 4 | 425 | 68 | 357 | 182 | 243 | 136 | 9 |

On Level 1 at centre 38, peer 39 meets 36 with inputs (1,2) before meeting 38. Peer 39 next reports 1. Its terminal 2 would falsely indicate exchange. All 551 detections match. The four levels reuse the seed and some key pairs, giving only 479 distinct odd hash inputs across levels. The counts describe each release separately.

The [test](test_loads.py) also checks all 64 tapes of a six-contact example where the first result changes which later contact is selected. Each of the four public bit pairs occurs 16 times. From RER set `OPH_V5_OBSERVATIONS` to the mounted campaign observations and run

~~~sh
a=model/candidate_laws/reciprocal_seam_v5/research/holography/receivers/audit/loads
python -B "$a/detect.py" "$OPH_V5_OBSERVATIONS" --check
python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$a"
~~~
