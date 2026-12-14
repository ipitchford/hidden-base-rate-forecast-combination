# Replay receipt: 0.1.0-candidate

## Release replay (14 December 2026)

- **Input:** the approved candidate package (70 files) before the DOI was added, zipped deterministically and extracted into a fresh directory. `SHA256SUMS` checked before the run: every file matched.
- **Command (from `code/`):** `uv run --no-project --python 3.12 --with-requirements requirements.txt python3 -B run_all.py` (full verify mode, one thread).
- **Environment:** CPython 3.12.11, optimisation off; sympy 1.14.0, mpmath 1.3.0, numpy 2.3.5, scipy 1.17.0, matplotlib 3.10.7; macOS 27.2.1 arm64. See `ENVIRONMENT.txt`.
- **Result:** exit 0. `SHA256SUMS: all listed files match`, then `pass` for all 22 scripts (14 certificate scripts, 4 numerical scripts, `attack_two.py`, the design benchmark, `rules.py`, `panel_rules.py`) and `All checks passed.` Each script's output matched its recorded log in `code/logs/` exactly, timing lines excluded. The package was unchanged by the run. Wall time 141 s, peak memory about 0.64 GB.

## Negative controls (on separate copies)

| Control | Expected | Observed |
|---|---|---|
| `K (Theorem 2) 0.0225424859374` changed to `...375` in `code/logs/numerics__claim_values.txt`, with its `SHA256SUMS` line updated | output comparison fails | exit 1, `DIFF numerics/claim_values.py` |
| the same change, `SHA256SUMS` untouched | integrity check fails before any computation | exit 1, `SHA256 mismatch or missing file: code/logs/numerics__claim_values.txt` |
| `python -O run_all.py` | refused | exit 1, `Run without -O: ...` |
| `python -O verify_two.py` | refused | exit 1, `Run without -O: ...` |

## Changes after the replay

Only release records changed: the version and DOI line on the title page of `manuscript.tex` and the rebuilt `manuscript.pdf` (45 pages; its text differs only by that line and the resulting reflow), release passages in `README.md` and `AI_INDEX.md`, the new files `CITATION.cff`, `.zenodo.json`, `ENVIRONMENT.txt`, `REPLAY_RECEIPT.md`, `RESEARCH_GATES.json` and `.github/workflows/verify.yml`, and the regenerated `SHA256SUMS`. No code, recorded output or figure changed, so the certificate suites were not rerun after the DOI was added.

## Not replayed at release

- `code/empirical/human/` (participant-level analysis of the public data of Kong, Wang and Wang): needs the third-party data file, which is not redistributed. Its recorded outputs are shipped as produced by the authors' run.
- `code/numerics/figures.py` (redraws the figures; `run_all.py --figures`).

## Continuous integration

GitHub Actions on Linux runs the quick mode (`run_all.py --quick`) and the same negative controls on every push; see `.github/workflows/verify.yml`. Timing lines are not compared.
