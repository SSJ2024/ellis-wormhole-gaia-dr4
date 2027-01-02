# Phase 38 Handover & Next Steps — Proceeding to Phase 39

Phase 38 (peer-review corrected) completed all four objectives on stacked branch `phase38-population-feasibility` (PR #36, stacked on `phase37-archived-time-coverage`):
- **Objective 1 (Diagnosed with local replay nuance):** All `549/549` `ordinary_point` jobs were bit-for-bit identical between runs `53262516895` and `53269065180`. Local SIMD probing and direct replay of `T_e1bc51b6e37af6bf2f7e_V` prove NumPy AVX-512 `np.power` in `lens.ellis` shifts Ellis receipt bytes while leaving `lens.point` bit-for-bit invariant, though the exact Azure `ubuntu-26.04` duplicate-run CV sign flip remains partially runner/libm-specific.
- **Objectives 2–4 (Peer-review corrected):** Real Gaia DR4 parallaxes/distances locked for all `3,234/3,234` searched stars (under user-authorized `A1` metadata query); matched $u_0 \in [0, 2.0]$ (and $u_0 \in [0, 1.85]$) empirical vs ceiling comparison (`1.41×` at halo $10^6\text{ km}$); explicit separation of the untested interior gap $u_0 \in (0.35, 1.15)$ (`44.7%` at $10^5\text{ km}$, `55.4%` at $10^6\text{ km}$); data-driven `conservative_tested_only` bounds (`0` in the untested gap); and all $n_{0,95}$ values explicitly framed as model-conditional sensitivity bounds.

## Recommended Next Step — Phase 39 (Galactic Bulge Discovery Feasibility)

Per peer review, hold off on merging or preparing a manuscript until the two dominant modeling assumptions exposed by Phase 38 are tested experimentally on existing local archives (zero external network downloads, zero detector retuning):

1. **Test the missing physical encounter range ($u_0 \in [0.35, 1.15]$) + realistic kinematics** on held-out archived Phase 32 Gaia DR4 + ZTF DR light curves (`archives/v0.32.0/`), with real Gaia DR4 source distances, realistic halo/disk transverse velocities, and matched ordinary point-lens controls under frozen Detector v5.
2. **Audit archived Galactic bulge & inner-disk Gaia DR4 + OGLE-IV / KMTNet samples** (`archives/v0.18.0/`, `archives/v0.19.0/`, `archives/v0.22.0/`) to measure actual observation overlap, crowding, blending (`fbl`), astrometric noise (`gaia_med_al_err`, `gaia_excess_noise`, `ruwe`), survival cuts, and frozen Detector v5 recovery (including matched ordinary-lens controls).
3. **Compute genuine Galactic bulge discovery potential:** Combine the empirically measured $u_0 \in [0.35, 1.15]$ response and measured bulge survival/efficiency penalties to determine how many **enrolled** and **usable** stars are truly required (replacing Phase 38's idealized `3,318`-star isolated-transfer upper bound).

## Preserved seals and hygiene

- Frozen Detector v5 (`phase30_detector.screen_joint_v5`, `phase22_config.json`, `delta_chi2_min = 25.0`) and `02_code/lens.py` remain untouched.
- All CI workflows pin `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, and `NPY_DISABLE_CPU_FEATURES="AVX512F,AVX512_SKX,AVX512_CLX,AVX512_CNL,AVX512_ICL,AVX512_SPR"`.
- No new real-sky search, merge, tag, or release is executed without explicit user approval.
