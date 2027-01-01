# At most three fitted waiting times for Maxwell materials with three relaxation modes

[![Verify](https://github.com/ssong26/Fitted_Waiting_Times/actions/workflows/verify.yml/badge.svg)](https://github.com/ssong26/Fitted_Waiting_Times/actions/workflows/verify.yml)

Siyuan Song. Paper: [`paper/fitted_waiting_times.pdf`](paper/fitted_waiting_times.pdf), source [`paper/fitted_waiting_times.tex`](paper/fitted_waiting_times.tex).
Problem: [Physics Commons PC-90995](https://openrsi.foundation/openrsi-physics/commons/p/PC-090995/), proposed by X. Zhang and Z. Cui.

## Result

A Maxwell material with known rates λ1 < λ2 < λ3 and strengths p1, p2, p3 receives a strain step, waits, and receives a second step of one fifth the size. The waiting time is fitted to the exact normalised stress after the second step, with weight dt/t.

**Theorem (computer-assisted).** For all rates, all strengths and all true waits the fitting error has at most three strict local minima on (0, ∞).

Zhang and Cui showed that three can occur, so the bound is the best possible one for three modes. This settles the case n = 3 of the problem. Nothing is proved for four or more modes.

## Contents

| Folder | Content |
|---|---|
| `paper/` | the paper |
| `checks/` | small computations that belong to the proof: `cert_region2.py` (exact integers), `identities.py`, `gap1_check.py` (symbolic), `range2.py`, `tail_interval.py`, `jcheck.py` (intervals) |
| `window/` | `vx.cpp`: the program for a finite window of times, with its include files; `go.py` runs it piece by piece; `corner.sh`: the two corners; `z1.cpp`, `z2.cpp`, `z.sh`: large λ2/λ1, late times; `cover.py`: checks that the finished pieces cover the ranges; `recheck.py`: repeats random short pieces of a log |
| `range25/` | `cert.cpp`, `runb.py`: the range 2 ≤ λ2/λ1 ≤ 2.5 |
| `logs/` | the logs of the runs, one line for each finished piece |
| `tests/` | comparisons of the programs with high-precision evaluations; for example `tests/tmodel_a 1000 1 \| python3 tests/tmodel.py` and `tests/tmodel 1000 1 \| python3 tests/tmodel.py eps0` |
| `experiments/` | the numerical search for a fourth minimum; not part of the proof |
| `outputs/` | outputs of the small programs |
| `log.md` | work log |

## Reproduce

    pip install -r requirements.txt
    sh run_checks.sh                         # small computations and the coverage of the logs, a few minutes
    make                                     # needs g++ on x86-64
    sh window/sample.sh                      # a few pieces of the long runs

The long runs (several hours on four cores), from `window/`:

    python3 go.py main main.log 1 7200       # λ2/λ1 ≥ 2.5, A ≤ 17
    python3 go.py win win.log 1 400          # A ≥ 17, η ≤ 0.88
    python3 go.py strip strip.log 1 900      # A ≥ 17, 0.88 ≤ η ≤ 1
    sh corner.sh corner.log 600 4            # two corners for 2 ≤ λ2/λ1 ≤ 2.5
    sh z.sh 4 > z.log                        # late times for A ≥ 17

Each `go.py` process works on one piece at a time. Several can share one log; the environment variables `ALO`, `AHI` restrict a process to an interval of the first coordinate. For the last interval of `main` the charts 3, 7, 2, 0 were run with `ALIST="15.5 15.8775 16.255 16.6325 17.01"`, because short pieces are much faster there.

From `range25/`: `python3 runb.py log.txt 4`.

## AI use and review status

The author chose the problem from a list compiled by an AI system, chose to restrict the work to three modes, and decided to continue after a first partial result. The mathematics, the programs, the literature search and the text were produced by Claude Opus 5.6 (Claude Code). The same model reviewed the text and the programs in separate sessions, and Gemini Neon (web version) refereed an anonymous version in three parts. Gemini in Antigravity (it named itself Gemini Helium, Medium) then reviewed the programs and logs, compiled the programs and repeated 65 short pieces. The author has not checked the proofs, the programs or the text of this version. The full statement is in the paper. The paper has not been peer reviewed. The author takes responsibility for the content.

## Licence

Code: Apache-2.0, see [`LICENSE`](LICENSE). Paper, logs and outputs: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
