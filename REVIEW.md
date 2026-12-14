# Review record

This file records the internal checks made on this paper before release, the substantive objections raised, and how each was resolved. It is not a peer review: the paper has not been reviewed by an independent journal referee. Numbers refer to the theorem numbering of `manuscript.pdf`.

## How the paper was produced and checked

The paper merges two independently drafted manuscripts on the same question (the average-prior conjecture of Arieli, Babichenko and Smorodinsky, and the exact two-expert minimax problem). Both drafts were written with AI assistance. The merged text keeps, for each claim, the cleaner proof, and keeps the other version's independent certificate in an appendix where the two differ.

Checks performed:

1. **Attempt to break the main theorems.** A separate numerical search (`code/numerics/attack_two.py`) maximised the regret of the two-expert rule F and of the average-prior rule A over identical and unequal two-forecaster experiments with many random starts. It found no experiment exceeding K for F (unequal) or for A (identical, or unequal with b1 b2 >= 0), and reproduced the unequal maximum of A, 0.0259924 (Proposition 8).
2. **Independent internal review** from five angles: editorial scope, computer-assisted proof methodology, the forecast-aggregation literature, practitioner use, and an adversarial reading of every headline claim. No reader found a step that fails.
3. **Exact replay of every certificate** (`code/run_all.py`), including two mathematically distinct certificates for Conjecture 3 (Appendices C and D), each in two independent implementations, and two distinct proofs of the two-expert majorisation (Section 3 and Appendix A).
4. **Line-by-line adversarial audit** of three claim groups (two-expert theorem; Conjecture 3 and the unequal-forecaster maximum; many forecasters and compression), each with fresh reruns of the scripts. One minor presentational point was raised (an inequality used in Appendix H was applied before being stated); it was fixed. No other objection was raised.

Nothing here is formalised in a proof assistant.

## Substantive objections and resolutions

| Objection | Resolution |
|---|---|
| "Resolves Conjecture 3" rests on computer certificates, not a hand-checkable proof. | Theorem 6 and the abstract now say "computer-assisted" and "not formally verified". Two certificates with different majorants and constants are given (Appendices C, D); each is replayed exactly. The status table (Table 1) separates hand proofs from computer-assisted ones. |
| Neither draft explained what a regret of 0.0225 means to a practitioner. | Section 1 translates regret into root-mean-square percentage points, the 0-2 Brier scale, and benchmarks (constant 1/2, plain average, F). Section 9 adds guidance and a plain-English summary. |
| The many-forecaster expansion converges slowly; the o(1) is misleading at realistic n. | Theorem 11 now states the explicit Gaussian quantity M_n as the result, with the bound nΔ_n <= M_n for every n >= 2; Table 4 and Figure 2 give certified finite-n bounds and show that the two-term formula is unreliable at n = 100. |
| Large-panel rules in the code could be used as if they were recommended forecasters. | They are now in `code/panel_rules.py`, whose header and the paper (Sections 6, 7, 9) say they are proof devices; the recommended tools are in `code/rules.py`. |
| The empirical headline of one draft overstated what the laboratory data show. | The human-data result is removed from the abstract and reported in Section 8 as exploratory, with the participant-deletion range, the reconstruction offsets relative to the source table, and the effect of reports of exactly 0 or 100%. |
| The two drafts use clashing notation (m, r, K/L, labels). | One notation table (Table 2) is used throughout; each symbol has one meaning. |
| One draft's two-expert proof left the denominator-clearing identity and side conditions unchecked. | `certificates/two_experts/product.py` now asserts the identity and the conditions a < 0, d > 0 and the value at t = 1/2. |
| Scripts whose assertions carry proofs could be run with `python -O`, which silently disables the checks. | Every such script now refuses to run under `-O`. |
| Missing related work (substitutable signals, max-min aggregation, correlated information, extremising). | Section 1 discusses these sources with DOIs, describing each neutrally. |
| A heterogeneous-forecaster version of Conjecture 3 might be expected. | Proposition 8 gives the exact unequal-forecaster maximum of A (0.0259924), which is above K; Theorem 6 identifies the larger class b1 b2 >= 0 on which A still attains K. |

## Disagreements between the two drafts and how they were settled

- **Two-expert proof.** Draft 2 uses the weight (3t-2)/(1+t) and constant 1/45; draft 1 uses max(0, t-1/2) and 1/48. Both were replayed; draft 2's is in the main text because its script checks the full chain from denominator clearing to critical points; draft 1's is Appendix A.
- **Conjecture 3 certificate.** Draft 1 splits the prior at 6/25 with a single constant; draft 2 splits at 3/10 with piecewise constants. The constants are not mixed: Appendix C is draft 1's certificate, Appendix D draft 2's.
- **Many forecasters.** Draft 2's error term O(n^{-1/2} log^5 n) for nΔ_n is sharper than draft 1's and is the one stated, with its own proof (Appendix G). Draft 1's convexity argument supplies the exact one-sided bound nΔ_n <= M_n.
- **Compression.** Draft 1's results concern the sum of log-odds and draft 2's the average of reports; they are different summaries and both are kept (Section 7, Table 5). Their scalings agree after the change of variable recorded in Appendix H.

## Extension tested for this release

Three forecasters (Section 6.1): a simple rule of the odds product was evaluated numerically. Its worst regret is about 0.0451, against the certified lower bound 0.0231 for the minimax value. This is a numerical bracket, not a theorem.

## What remains open or unverified

- The exact minimax value for any fixed n >= 3 (Section 9.4).
- The certificates are exact but not formalised.
- The participant-level human-data figures were produced from the public data file of Kong, Wang and Wang (2024) and were not regenerated for this release; the data file is not redistributed. A sensitivity analysis truncating reports of 0 and 100% was suggested and has not been done.
