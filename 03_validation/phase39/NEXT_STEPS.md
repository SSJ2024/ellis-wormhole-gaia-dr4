# Phase 39 Handover & Strategic Next Steps

Phase 39 completed all four peer-review objectives on stacked branch `phase39-bulge-feasibility` (based on corrected Phase 38 PR #36) using 100% locally archived data, zero external network downloads, zero detector retuning, and `0/184` ordinary point-lens false alarms across `368` new frozen Detector v5 evaluations.

## Key quantitative takeaways

1. **Untested $u_0 \in (0.35, 1.15)$ gap closed:** Held-out Phase 32 Gaia DR4 + ZTF tests (`224` jobs, `0` errors, `0/112` point FP) confirmed strong recovery inside `[0.35, 1.15]` (`93.8%` / `81.2%` at $10^5\text{ km}$; `87.5%` / `62.5%` at $10^6\text{ km}$) and exact out-of-sample parity for realistic halo $10^6\text{ km}$ draws (`87.5%` observed vs `87.0%` predicted). Phase 38's `3,234`-star limits tighten slightly (`5.57 → 5.48 pc^-3` at halo $10^6\text{ km}$).
2. **Galactic bulge reality check (`1,679` EWS + `409` inner-disk + `448` P22 + `144` new frozen v5 bulge jobs, `0/72` point FP):**
   - Faint bulge stars ($G > 16.5$, `80%` of BWSB) drop to `8.3%` recovery even at halo $a = 10^6\text{ km}$, inflating general $G \le 18$ bulge requirements to `27,882–69,282` usable (`79,075–196,490` enrolled) stars.
   - At halo $a = 10^5\text{ km}$, bulge astrometric noise yields `0/36` recovery and makes even bright bulge giants (`986,711` usable) worse than full 5.5-year Northern $|b|=14^\circ$ (`714,963` usable).
   - **Only pre-selected bright bulge giants ($G \le 16.5$) with full 5.0-year archival OGLE-IV/KMTNet overlap genuinely excel:** `50.0%` (`6/12`) frozen v5 recovery at halo $10^6\text{ km}$, `85.1%` quality survival, needing **`11,495` usable (`13,506` pre-selected enrolled) stars** for $n_{0,95} = 0.1\text{ pc}^{-3}$ (`17.5×` over current Northern ZTF) and reaching `0.0115 pc^-3` at `100,000` usable stars.

## Concrete next-step options (awaiting explicit user authorization)

- **Option 1 — Consolidate PR Stack & Publish Quantitative Methods + Feasibility Paper (recommended before launching any `>10k`-star external campaign):** Merge validated PRs `#31` → `#36` → `#37` and synthesize our frozen Detector v5 methodology, `3,234`-star real-sky null, gap-closed physical sensitivity bounds, and empirical Galactic bulge vs intermediate-latitude feasibility roadmap into a publication-ready manuscript.
- **Option 2 — Small (`~100`-star) Unbiased Bright Bulge Giant ($G \le 16.5$) Archival Access Pilot (Phase 40):** Verify whether public non-alert OGLE-IV or KMTNet bulk/archival photometry provides true `~5.0 yr` (`2014–2019`) light curves for Gaia-DR4-pre-selected bright ($G \le 16.5$, low-RUWE) bulge giants before committing to a `13,500`-star enrollment campaign.
- **Option 3 — Full-Baseline (`5.5 yr`) Distant-Giant Intermediate-Latitude Strategy (`|b| ≈ 8°–14°`, $D_S > 3.5\text{ kpc}$):** Best path for probing $a \sim 10^5\text{ km}$ where bulge crowding/AL noise fails, combining Gaia DR4/DR5 with multi-year uncrowded ground photometry (e.g., ASAS-SN `V+g` + ZTF + future Rubin/LSST overlap).

## Preserved invariants

- Frozen Detector v5 (`phase30_detector.py`, `phase22_config.json`, `delta_chi2_min = 25.0`) and `02_code/lens.py` remain strictly untouched.
- No real-sky search, merge, tag, or external data download executed without explicit authorization.
