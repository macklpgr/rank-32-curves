# Two elliptic curves of rank exactly 32

[Hexagon 2612.10830](https://hexagonmath.org/2612.10830) · [interactive page](https://onlytheorems.com/paper/rank-32-curves)

The elliptic curves [ICARM 9196](https://elliptic-rank.icarm.cloud/curve/9196) and [ICARM 9197](https://elliptic-rank.icarm.cloud/curve/9197) each have 32 independent rational points. FNacc found the points and submitted them to the ICARM rank database on 27 December 2026. This repository proves the matching upper bound: **both curves have Mordell–Weil rank exactly 32.**

For each curve:

- E(Q) ≅ Z³², the 2-Selmer group has dimension 32, and the 2-primary part of the Tate–Shafarevich group is trivial.
- The 32 points generate a subgroup of finite odd index. The index at odd primes is not determined.
- Let K be the cubic field of the 2-torsion. The 2-part of its class group is C₂²³ × C₄ for 9196 and C₂¹⁷ × C₈ for 9197. The 2-part of its narrow class group is C₂²³ × C₄ and C₂¹⁸ × C₈.

**What this rests on.** The lower bound is elementary. The upper bound is a 2-descent over K. It uses a local computation, principal ideal relations in K, and the Riemann hypothesis for the Dedekind zeta functions of the unramified quadratic extensions of K. That last input is a case of the extended Riemann hypothesis for all number fields. OpenAI has a Lean proof of it, and [Andrew Sutherland's report](https://math.mit.edu/~drew/erh/) records an independent check of that proof. The formal statement covers every number field, including the signature (2,2) fields needed for 9196. We did not rebuild that formal proof. Without it, the bounds hold conditionally, and the following still hold unconditionally: rank ≥ 32, the class group 2-ranks are at least 24 and 18, and the class groups contain C₂²³ × C₄ and C₂¹⁷ × C₈.

Nine other curves already had rank exactly 32 (Jain, under GRH), so this does not raise the rank record.

The paper: [PDF](paper/main.pdf), [source](paper/main.tex).

## Checking it

`check/` holds the two curve files from ICARM, the rank witnesses, the higher-power certificates and every program the paper uses. Requirements:

- Python 3.10 or later
- PARI/GP 2.17 or later, as `gp` on PATH
- xz, gzip, shasum and a C++17 compiler
- Jain's [rankbound](https://github.com/rjain2470/rankbound) at commit `7783c50625594480a52da54528a619d6bb09b4a7` (version 3.2.0, GPL-2.0-or-later, not included here)

```sh
python3 -m pip install git+https://github.com/rjain2470/rankbound.git@7783c50625594480a52da54528a619d6bb09b4a7
sh check/replay.sh full
```

You can also set `RANKBOUND_DIR` to a checkout of that commit instead of installing it.

| Command | What it checks | Time on an Apple Silicon Mac |
|---|---|---|
| `python3 check/check.py` | the 32 points and their independence (lower bound) | seconds |
| `sh check/replay.sh` | lower bounds, local bounds, Jain's checker on both witnesses | about 80 s |
| `sh check/replay.sh audit` | the second, independent class group bound | about 150 s, 2 GB memory |
| `sh check/replay.sh powers` | unramified characters, pairing, 4th and 8th powers, real signs | about 35 s |
| `sh check/replay.sh full` | all of the above | |

All of these were run from this folder on 28 December 2026 and passed. The output is in [check/expected-output.txt](check/expected-output.txt). The dates, timings and `.gz` digests in the checker's JSON verdicts change from run to run. The two rank witnesses ship as `.xz` files attached to the [v1.0.0 release](https://github.com/macklpgr/rank-32-curves/releases/tag/v1.0.0), because they are too large for the repository (19 MB and 8 MB). Download `icarm9196.witness.json.xz` into `check/upper/` and `icarm9197.witness.json.xz` into `check/descent/` before running the replay. The replay checks their JSON digests against the ones recorded in [verdict-9196.json](check/upper/verdict-9196.json) and [verdict-9197.json](check/descent/verdict-9197.json), then unpacks them to the `.gz` files the checkers read.

Which program checks which step is listed in Table 3 of the paper. In short:

- `check.py`: the points (lower bound)
- `descent/local_caps.py`: the local bound dim Sel₂ ≤ g + 8 and g + 14
- `descent/verify.py`: Jain's checker on both witnesses (g ≤ 24 and g ≤ 18)
- `upper/audit.py`, `weights.py` and `rank.cpp`: the second class group check, with its own explicit formula, relation check and binary ranks
- `certificates/unramified.py`, `upper/artin.py`, `upper/powers.py`, `certificates/higher_review.py` and `points/checkpowers.py`: the class group structure

## Who did what

FNacc found the 32 points on each curve. Ritik Jain wrote rankbound, whose solver produced the relation witnesses and whose checker verifies them. AI systems run by Mack Grenfell found and wrote everything else. GPT-6.3 Astra, in Codex, computed the witnesses and wrote the local argument, the second verifier and the class group programs. Claude Opus 5.5 re-derived the arguments, checked the scope of the zeta input, reran every check from this folder and wrote the paper.

No person has checked the proofs, and the paper has not been peer reviewed. If you find a mistake, please open an issue.

The code here is under the MIT licence. The curve data in `check/9196.json` and `check/9197.json` is from the ICARM Elliptic Curve Rank Leaderboard, and the points are FNacc's. The paper is under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
