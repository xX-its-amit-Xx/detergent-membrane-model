# HELD-BACK.md: what is deliberately not here

This repository is built from public literature and public methods. The following are **not** included, by design:

* **No buffer recipe.** The study explores *relative* behaviour of detergent classes and mixtures in an abstract
  model. It does not state a complete lysis or extraction buffer (no pH, buffering agent, salts, additives, protease or
  nuclease inhibitors, or product-specific concentrations), and the output must not be read as one. Top-scoring candidates
  are model outputs under stated assumptions and are not validated on cells.
* **No organisation's internal formulation, result, platform name, protocol or figure.** Nothing here reproduces
  or reconstructs any employer's or collaborator's recipe or measured improvement. Published lysis chemistry appears
  only as cited literature.
* **No person is named** other than the authors of cited papers.
* **No unpublished data.** Every experiment-derived number is from a cited open paper (see `DATA.md`).
* **Not done and not claimed:** laboratory validation of any mixture; coarse-grained molecular dynamics (see
  `docs/PIPELINE.md` for what it would take); cell-type-specific calibration; non-enveloped virus detergent data beyond
  AAV/adenovirus yield papers.
* **Compositions, totals and optimum ratios are not published.** The shipped tables and summaries (`results/tables/`,
  `results/headline*.json`) carry detergent classes, ranks, fractions of simulated draws and sensitivities only. The
  candidate-level search outputs (named mixtures with millimolar totals) are regenerable intermediates in `results/work/`,
  which is gitignored and not distributed; they depend on unsourced priors and grid edges and are not a formulation.
  No pair-by-ratio-by-amount-by-temperature lookup is shipped: an earlier slider explorer and its grid file were removed for exactly that reason. The success thresholds are the author's choice (see table R2); the AI-hypothesis cards are untested model-derived ideas, not protocols.
  Some values of the model's
  own parameters (for example the host lipid load) are assumptions, listed as such in `docs/PRIORS.md`.
* **Doubtful details are listed here rather than published:** the red-cell hemolysis comparison for SDS (its source units are unverified, so no ratio is quoted as a finding); if other
  doubtful details appear, they go in this file before anything is shared.

Built from public data; not affiliated with or endorsed by any employer; no proprietary data or code is included.

* **Licences of cited papers are not checked** (only an open-access flag); `data/lit/validation_points.csv` carries short extracted facts and is marked "LICENCE NOT CHECKED" on every row. Check before redistributing.
