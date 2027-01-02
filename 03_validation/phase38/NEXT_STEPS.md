# Phase 38 Handover & Recommended Next Steps

Phase 38 completed all four objectives on stacked branch `phase38-population-feasibility` (based on `phase37-archived-time-coverage`):
- **Objective 1 (Resolved):** Cross-runner NumPy `np.power` AVX-512 SIMD dispatch in `lens.ellis` (`r**-2`, `r**-3`) caused the `1/840` borderline CV flip in Phase 37 (`549/549` `ordinary_point` jobs were bit-for-bit identical; real-sky searches unaffected).
- **Objectives 2–4 (Completed):** Real Gaia DR4 parallaxes/distances retrieved and locked for all `3,234/3,234` searched stars; Galactic population models (`halo_isothermal`, `galactic_disk`, `uniform_local_v50/v220`), calibrated Phase 36/37 exposure surfaces, 95% CL local abundance upper limits $n_{0,95}(a)$, and $10^4\text{–}10^6$-star feasibility scaling computed and checksum-locked.

## Decision-grade takeaway

1. **Do NOT run a 10,000-star expansion of the current Northern $|b|=14^\circ$ Gaia DR4 + ZTF (`1.23 yr`) pipeline.** Even at `10,000` stars, 95% CL limits remain `2.3 pc^-3` (halo, $10^6\text{ km}$) to `127 pc^-3` (disk, $10^5\text{ km}$) — far above local stellar density (`0.1 pc^-3`).
2. **Highest-leverage scientific next steps (choose one before authorizing new compute):**
   - **Option A — Paper / Preprint Synthesis & PR Stack Consolidation (recommended first):** Merge the validated PR stack (`#31` → `#35` → Phase 38 PR) to `main`, and package our end-to-end methodological + empirical null + physical abundance limit framework into a clean manuscript/technical note (with real Gaia DR4 distance-anchored limits and an honest feasibility roadmap for Gaia DR4/DR5 + OGLE/Rubin).
   - **Option B — Archival Full-5.5-Year Low-Latitude Feasibility Pilot (Gaia DR4 + OGLE-IV / KMTNet):** Because a `5.5 yr`, `D_S ≈ 7.5 kpc` inner-disk/bulge sightline delivers **`30×–263×` more exposure per star** than Northern ZTF, run a small, bounded **crowding + overlap pilot** on public OGLE-IV Galactic Disk / Bulge archival curves (`2014–2019` full Gaia DR4 overlap, where `phase18_ephem.py` / `phase19_ephem.py` loaders already exist) to test what fraction of `D_S = 5–8 kpc` giants pass crowding/isolation and Detector v5 recovery.
   - **Option C — Targeted Distant-Giant (`D_S > 4 kpc`) Full-Baseline Northern Pilot (ASAS-SN `V+g` + ZTF):** Combine ASAS-SN (`2015–2019`) + ZTF (`2018–2019`) on pre-selected distant giants (`D_S > 4 kpc`) to get both the `~3.4×` distance multiplier and `~4.4 yr` baseline without bulge crowding — though note this still yields `~5–10×` less exposure per star than deep bulge/inner-disk sightlines.

## Preserved seals and hygiene

- Detector v5 (`phase30_detector.screen_joint_v5`, `phase22_config.json`, `delta_chi2_min = 25.0`) and `lens.py` remain frozen and untouched.
- All future CI workflows must pin `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, and `NPY_DISABLE_CPU_FEATURES="AVX512F,AVX512_SKX,AVX512_CLX,AVX512_CNL,AVX512_ICL,AVX512_SPR"`.
- No new real-sky search, merge, tag, or release is authorized without explicit user approval.
