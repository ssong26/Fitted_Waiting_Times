# Work log

Times in UTC. All steps were done by Claude Opus 5.6 (Claude Code) unless stated otherwise.

## 2026-12-31 before 04:12: first partial result
- The author chose the problem. The three accepted results on the problem page were read.
- Random search with local optimisation for 3 to 8 modes: no spectrum with more minima than modes. For 7 and 8 modes the search was shallow. An early version reported a false near-counterexample for strengths near 1e-17; this was rounding.
- No idea for a proof for all n. The author chose to work on three modes only.
- Bound three on two explicit ranges of rates, by counting sign changes; reviewed by the same model in separate sessions, one uncovered range and several statements corrected. It was not submitted. The author decided to close the remaining ranges first.

## 2026-12-31 04:20 to about 13:00: removing terms from both ends
- By hand: the rest of the range λ2 ≤ 2 λ1.
- For λ2 ≥ 2 λ1 a computer version of the same count. It works but is far too slow for large λ2/λ1; it was kept only for 2 ≤ λ2/λ1 ≤ 2.5.

## 2026-12-31 about 13:00 to 22:00: curvature
- The error is a squared distance to a point of a plane curve without inflection; four minima force changes of monotonicity of the curvature. The true wait drops out.
- Proof for late times by hand; program for a finite window; expansions for λ2/λ1 → ∞ and for the nearly circular case; two small corners.
- Review by the same model in a separate session: no error that affects the theorem; one gap in the coverage of a corner (closed by further runs) and corrections of formulas and constants in the text.

## 2026-12-31 22:00 onwards: runs
- The long runs, with small changes of the subdivision rule and one sharper condition for late times.
- Four reviews of the text and the programs by new sessions of the same model, and one more review of the changed estimates for 0.88 ≤ η ≤ 1. No error that affects the theorem; several gaps in the written proof and wrong constants, all corrected.
- During the runs a few pieces did not finish. The reasons were the rule for the subdivision (boxes that were long and thin in one coordinate), the limit for the number of time cells, and the criterion for nearly circular boxes, which was improved. The sources here are the last version.
- 2027-01-01, about 04:00 to 07:50: the last pieces, with a further criterion for boxes on which the curve is nearly circular only on a middle interval of times. All ranges covered at 07:51.
- One more review by a new session of the same model, of the two criteria for nearly circular boxes: no error in the lemmas and in the code that was run. It found an error in an option of the program (time points that move with the parameters) that no run had used; the option was removed. The number of boxes of a test piece did not change.
- The older pieces were then repeated, so that the logs here belong to the last version of the programs, up to changes that do not affect the results: pieces whose line contains "circb" were run when the last criterion was being extended, and the unused option was still present. Each version used is valid by the statements in the paper.
- 2027-01-01, about 12:40 to 12:56: three review tasks for an anonymous version, written by Claude and run by the author with Gemini Neon (web version): the curvature part, the parts by hand, the computer part. No error that affects the theorem. Corrected afterwards: a misprint (m = 5 instead of m = 4 in Section 7), the order of two exponents in the lemma on the total angle, two missing estimates in the lemma on late times, the value u = 2 excluded in two lemmas, clearer conditions for the use of the second lemma on nearly circular boxes.
- `cover.py` is now stricter: the bounds printed by the program must agree exactly with the key after rounding, the program variant and the constants of both corners are checked. The logs pass unchanged; `tests/cover_test.py` checks that damaged logs are refused.
- The interval arithmetic now treats products with an infinite factor, or close to overflow, as unknown. With it `z` and `u25` were repeated completely, and 1507 of the 1957 pieces of `vx.cpp` (the short ones): same numbers of boxes; in the pieces of `vx.cpp` the new rule never applied and the largest product was below 1e28. The other 450 pieces, which are long, were not repeated.
- 2027-01-01, about 13:35 to 14:00: an anonymous package with the programs and logs, reviewed by Gemini in Antigravity (it named itself Gemini Helium, Medium), run by the author on a PC with Ubuntu. It compiled the programs, ran all checks and tests, and repeated 65 short pieces with the same numbers of boxes. No error that affects the theorem. Changed afterwards: `cover.py` checks 0 < M_1 <= 1/10; an undefined (NaN) remainder counts as unknown in every operation. With this version `z` and `u25` were repeated completely and 219 random short pieces of `vx.cpp`: same numbers of boxes. Lines with HALF in the logs are runs that were stopped and whose box was then divided; they are not used.
