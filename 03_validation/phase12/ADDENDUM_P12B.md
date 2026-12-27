# Phase 12b Addendum | Scaled Smooth Morphology Optimizer (Locked Prior to F13–F18 Holdout)

> **STATUS: LOCKED (27 December 2026) — HASHED PRIOR TO ANY F13–F18 GAIA DR4 QUERY OR SCORING.**
> The original locked Phase 12 files (`phase12_competitors.py`, `phase12_detector.py`, `PROTOCOL.md`, `frozen_code.json`, `protocol_sha256.txt`) remain **byte-identical**. Both `p12_screened` and `p12b_screened` are evaluated blindly side-by-side on the fresh disjoint F13–F18 holdout.

## Change Relative to Phase 12
In `phase12_competitors.smooth_decoupled_fit`, Powell optimization operated on unscaled coordinates `[t0 (~2500 d), log(width) (~4.5), rel_delay (~0.5)]`, stalling directly at coarse grid points (`smooth_width = 75.0` or `150.0`) on all 3 surviving Phase 11 `multivisit_confound` false flags.

`02_code/phase12b_competitor.py:smooth_decoupled_scaled_fit` fits the **exact same physical model family and BIC threshold (`SMOOTH_BIC_MIN = 0.0`, 11–13 params vs wide Ellis's 13)** with:
- Normalized optimization coordinates `[(t0 - t_mid)/50.0, log(width) - log(60.0), rel_delay]`.
- Finer width grid `[15, 30, 55, 95, 150, 220]` d, diverse top-8 seed selection (minimum separation `0.35` in normalized space), and bounded Nelder-Mead → Powell refinement.

## Development-Only Result on Completed Phase 11 (`p12b_dev_check.csv`, NOT an Independent Rate)
- **All 8/8 `multivisit_confound` P10 survivors rejected (`new_smooth_bic < 0`):**
  - `4534263086833871744/multivisit_confound_1`: `+227.40` → **`−129.16`**
  - `2969582242912996992/multivisit_confound_1`: `+19.45` → **`−46.37`**
  - `4057208905910635264/multivisit_confound_1`: `+19.47` → **`−8.26`**
- **All 56/56 (100.0%) true Ellis P10 flags pass `new_smooth_bic >= 0`** (min `+3.91`, next `+10.45`, `+11.34`).
- Combined **Phase 12b** (`LOVO + L2VO fallback + Scan BIC≥0 + Scaled Smooth BIC≥0`) on completed Phase 11 (`n_P10 = 74`):
  - **True Ellis retained:** **`55 / 56 (98.2%)`** (zero additional Ellis lost relative to `p12_screened`).
  - **Non-Ellis false flags:** **`18 → 0` (`100.0%` eliminated across all 2,128 Phase 11 non-Ellis trials)** — `multivisit_confound` `8 → 0`, `visit_artifact` `4 → 0`, `double_visit_artifact` `1 → 0`, `scan_correlated` `5 → 0`.
