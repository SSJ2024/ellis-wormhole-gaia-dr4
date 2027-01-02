# Phase 39 Report — Galactic Bulge Discovery Feasibility & Closure of the Untested $u_0$ Encounter Range

**Executive verdict (100% locally archived data; zero new network downloads; frozen Detector v5 untouched; `0/184` new ordinary point-lens false alarms across `368` new frozen Detector v5 evaluations):**

1. **Objective 1 — Phase 38 peer-review corrections landed (PR #36, commit `34a95e8`):** Matched $u_0 \in [0, 2.0]$ (and `[0, 1.85]`) empirical vs ceiling integration domains (`1.41×` at halo $10^6\text{ km}$), explicit untested $u_0 \in (0.35, 1.15)$ gap decomposition (`44.7%` at $10^5\text{ km}$, `55.4%` at $10^6\text{ km}$), data-driven `conservative_tested_only` bounds framed strictly as model-conditional sensitivity bounds, Objective 1 local replay caveat, explicit `A1` Gaia TAP authorization, and idealized-transfer qualification on bulge projections.
2. **Objective 2 — The missing $u_0 \in [0.35, 1.15]$ encounter gap holds high recovery (`0/112` point-lens false alarms):** Across `224` frozen Detector v5 jobs on `16` held-out Phase 32 Gaia DR4 + ZTF stars (disjoint from Phase 36's 20 cones, `0` errors), recovery inside the previously untested gap is **`15/16` (`93.8%`)** and **`13/16` (`81.2%`)** at $a = 10^5\text{ km}$, and **`14/16` (`87.5%`)** and **`10/16` (`62.5%`)** at $a = 10^6\text{ km}$ (`2.5×` higher than Phase 38's `25.3%` interpolation in `[0.75, 1.15]`). Out-of-sample realistic halo $10^6\text{ km}$ draws (actual Gaia DR4 $D_{S,i}$, rate-weighted $D_L$, Rice $v_\perp \sim 371\text{ km/s}$, full $u_0 \in [0.10, 1.85]$) recovered **`14/16` (`87.5%` vs `87.0%` gap-closed prediction)**. Every single recovered Ellis event (`81/81 = 100%`) recovered $t_0$ within $0.5\,t_E$. Closing the gap shifts Phase 38's `3,234`-star halo $10^6\text{ km}$ exposure by `+2.1%` (`n_{0,95}: 5.57 → 5.48 pc^-3`, `P(0 | n_0 = 0.1) = 94.68%`) and halo $10^5\text{ km}$ by `+12.9%` (`106.4 → 95.2 pc^-3`).
3. **Objective 3 — Galactic bulge crowding, Gaia AL noise, and ecliptic-plane scanning sharply degrade faint bulge transfer (`0/72` point-lens false alarms):**
   - Across `1,679` archived `OGLE_EWS` bulge stars (`|b|_{\mathrm{med}} = 2.61^\circ$, `G_{\mathrm{med}} = 18.29`), only **`592/1,679` (`35.3%`)** pass `bwsb_g18`, and only **`120/1,679` (`7.15%`)** are bright giants ($G \le 16.5$) — though pre-selecting $G \le 16.5$ via Gaia DR4 gives **`120/141` (`85.1%`)** quality survival. Bulge stars suffer `2–4×` larger Gaia AL errors (`0.17–0.34 mas`), `~40%` fewer Gaia transits (`54–64` vs `97` at $|b|=14^\circ$ due to the ecliptic-plane scanning law), median `1` neighbor within `2"`, strong OGLE blending (`fbl` `p16 = 0.29–0.36`), and shorter archived EWS overlap (`2.11–2.23 yr` mean).
   - Direct frozen Detector v5 transfer tests (`144` jobs across `18` archived bulge stars, real raw Gaia DR4 CCDs + real OGLE residual backgrounds + actual star `fbl`, `0` errors, `0/72` point FP) show a dramatic brightness cliff at halo $a = 10^6\text{ km}$: **`6/12` (`50.0%`) for bright bulge giants ($G \le 16.5$)**, dropping to **`1/12` (`8.3%`) for $G \in (16.5, 17.5]$** and **`1/12` (`8.3%`) for $G \in (17.5, 18.0]$**. At halo $a = 10^5\text{ km}$ ($D_S = 7.5\text{ kpc}$), recovery collapsed to **`0/36` (`0.0%`)** across all $G$ bins. Detector v5's CCD guard dropped only `0.0–0.5` median transits per bulge star.
4. **Objective 4 — Genuine Galactic bulge discovery potential (replacing Phase 38's idealized `3,318`-star upper bound):**
   - **General BWSB bulge ($G \le 18$) does NOT come close to `3,318` stars:** At halo $a = 10^6\text{ km}$ ($n_0 = 0.1\text{ pc}^{-3}$), archived EWS overlap (`2.23 yr`) requires **`69,282` usable (`196,490` enrolled)** stars (`21×` / `59×` higher than idealized), and even full 5.0-year archival OGLE-IV overlap requires **`27,882` usable (`79,075` enrolled)** stars.
   - **Pre-selected BRIGHT bulge giants ($G \le 16.5$) with full 5.0-year archival OGLE-IV/KMTNet overlap ARE the single viable bulge regime:** They require **`11,495` usable (`13,506` pre-selected enrolled)** stars for halo $a = 10^6\text{ km}$ at $n_0 = 0.1\text{ pc}^{-3}$ (`3.5×` more usable / `4.1×` more enrolled than Phase 38's idealized `3,318`, yet still **`17.5×` better per usable star than current Northern ZTF (`201,134`)** and `3.6×` better than full 5.5-year Northern $|b|=14^\circ$ (`41,036`)). At `100,000` usable bright bulge giants, $n_{0,95}$ reaches **`0.0115 pc^-3`** (nearly `10×` below local stellar density).
   - **At $a = 10^5\text{ km}$ (halo), the Galactic bulge loses its advantage entirely:** Even bright $G \le 16.5$ bulge giants with 5.0-year overlap need **`986,711` usable (`1.16M` enrolled)** stars — *worse* than full 5.5-year Northern $|b|=14^\circ$ (`714,963` usable) — because bulge astrometric noise erases sub-2 mas signals.

**Detection claim: `FALSE`. Survey-ready: `FALSE`.** No real-sky search was executed and no historical seals were modified.

---

## 1. Objective 2 — Closing the Untested $u_0 \in [0.35, 1.15]$ Gap & Testing Realistic Kinematics

Full trial table: [`results/objective2_trials.csv`](results/objective2_trials.csv) (`224` frozen Detector v5 jobs, `0` errors); cohort lock: [`results/objective2_cohort.csv`](results/objective2_cohort.csv); structured summary: [`results/objective2_summary.json`](results/objective2_summary.json).

Sixteen held-out completed Phase 32 stars (`8` from `G060p14`, `8` from `G040p14`; completely disjoint from Phase 36's 20 cones; real Gaia DR4 EDSD distance median `1.74 kpc`, range `0.78–5.63 kpc`) were injected on raw Gaia DR4 + ZTF receipts (`phase35_prepare`) and scored with frozen Detector v5 (`phase30_detector.screen_joint_v5`), pairing every Ellis trial 1-to-1 with an identical-geometry ordinary point-lens control.

| Arm | Regime & throat radius | $|u_0|$ range | Median $(\theta_E, t_E, v_\perp)$ | Observed Ellis recovery (`95%` CP CI) | Phase 38 pre-gap pred | Phase 39 gap-closed pred | Matched point-lens FP |
|---|---|---|---|---:|---:|---:|---:|
| `a100k_u0_035_075` | P36 benchmark, $10^5\text{ km}$ | `[0.35, 0.75]` | `3.31 mas, 114.6 d, 50 km/s` | **`15/16` (`93.8%`, `69.8–99.8%`)** | `97.3%` | `92.9%` | **`0/16`** |
| `a100k_u0_075_115` | P36 benchmark, $10^5\text{ km}$ | `[0.75, 1.15]` | `3.31 mas, 114.6 d, 50 km/s` | **`13/16` (`81.2%`, `54.4–96.0%`)** | `93.9%` | `88.9%` | **`0/16`** |
| `a1M_u0_035_075` | P36 benchmark, $10^6\text{ km}$ | `[0.35, 0.75]` | `15.35 mas, 531.7 d, 50 km/s` | **`14/16` (`87.5%`, `61.7–98.5%`)** | `69.0%` | `81.3%` | **`0/16`** |
| `a1M_u0_075_115` | P36 benchmark, $10^6\text{ km}$ | `[0.75, 1.15]` | `15.35 mas, 531.7 d, 50 km/s` | **`10/16` (`62.5%`, `35.4–84.8%`)** | `25.3%` | `62.4%` | **`0/16`** |
| `pop_halo_a1M` | Halo real $D_{S,i}$, $10^6\text{ km}$ | `[0.10, 1.85]` | `22.18 mas, 63.0 d, 371 km/s` | **`14/16` (`87.5%`, `61.7–98.5%`)** | `83.4%` | **`87.0%`** | **`0/16`** |
| `pop_halo_a100k` | Halo real $D_{S,i}$, $10^5\text{ km}$ | `[0.10, 1.85]` | `5.19 mas, 21.1 d, 254 km/s` | **`7/16` (`43.8%`, `19.8–70.1%`)** | `24.4%` | `30.7%` | **`0/16`** |
| `pop_disk_a100k` | Disk real $D_{S,i}$, $10^5\text{ km}$ | `[0.10, 1.85]` | `3.36 mas, 74.7 d, 63 km/s` | **`8/16` (`50.0%`, `24.7–75.4%`)** | `71.2%` | `71.2%` | **`0/16`** |
| **Total** | **All 7 arms** | **`[0.10, 1.85]`** | — | **`81/112` (`72.3%`, `81/81` $t_0$ OK)** | — | — | **`0/112` (`0.0%`)** |

**Key physical takeaway:** The previously untested crossover region $u_0 \in [0.35, 1.15]$ does **not** collapse on isolated Gaia DR4 + ZTF stars — in fact, at $a = 10^6\text{ km}$, the large Gaia AL astrometric deflection sustains `62.5%` recovery even in `[0.75, 1.15]` (pushing the fitted $t_{\mathrm{long}}$ transition center outward from $u_0 = 0.85$ to $u_{\mathrm{trans}} = 1.051$, `max |residual| = 0.077` across all `11` Phase 36 + Phase 39 ZTF anchors).

### Impact on Phase 38's `3,234`-star exposure (gap now empirically closed)

| Population model & throat radius | Phase 38 $\mathcal{E}_{\mathrm{eff}}$ ($\mathrm{pc}^3$) | Phase 39 gap-closed $\mathcal{E}_{\mathrm{eff}}$ ($\mathrm{pc}^3$) | ZTF ratio (`P39/P38`) | Continuously tested ZTF box share (`u0 ∈ [0.10, 1.85]`) | Phase 38 $n_{0,95}$ ($\mathrm{pc}^{-3}$) | Phase 39 gap-closed $n_{0,95}$ ($\mathrm{pc}^{-3}$) | $P(0 \mid n_0 = 0.1)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Halo isothermal**, $a = 10^5\text{ km}$ | `0.0282` | **`0.0315`** | `1.13×` | `59.1%` | `106.4` | **`95.2`** | `99.69%` |
| **Halo isothermal**, $a = 10^6\text{ km}$ | `0.5374` | **`0.5471`** | `1.02×` | `57.8%` | `5.57` | **`5.48`** | `94.68%` |
| **Galactic disk**, $a = 10^5\text{ km}$ | `0.00862` | **`0.00849`** | `0.98×` | `82.1%` | `347.6` | **`353.0`** | `99.92%` |
| **Galactic disk**, $a = 10^6\text{ km}$ | `0.0293` | **`0.0331`** | `1.16×` | `33.0%` | `102.3` | **`90.4`** | `99.67%` |

![Closure of the u0 in (0.35, 1.15) gap and out-of-sample realistic kinematics validation](results/u0_gap_and_kinematics.svg)

---

## 2. Objective 3 — Archival Gaia DR4 + OGLE-IV / KMTNet Galactic Bulge Audit & Detector v5 Transfer

Full structured audit: [`results/objective3_summary.json`](results/objective3_summary.json), [`results/objective3a_bulge_survival_funnel.csv`](results/objective3a_bulge_survival_funnel.csv), [`results/objective3b_phase22_bulge_stratified.csv`](results/objective3b_phase22_bulge_stratified.csv), and [`results/objective3c_bulge_v5_trials.csv`](results/objective3c_bulge_v5_trials.csv).

### Part 3A — Archival `2,385`-star survey funnel & data quality vs Northern $|b|=14^\circ$ ZTF

| Sample | $N$ | $|b|_{\mathrm{med}}$ | $G_{\mathrm{med}}$ | Gaia transits (`p50`) | Gaia AL err (`p50`) | Gaia excess noise (`p50`) | `RUWE` (`p50`) | Joint overlap (`mean / p50`) | Neighbors `< 2"` (`p50 / p84`) | OGLE `fbl` (`p16 / p50`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **OGLE EWS Bulge (all)** | `1,679` | `2.61°` | `18.29` | `54` | `0.449 mas` | `0.311 mas` | `1.084` | `2.24 / 2.63 yr` | `1 / 2` | `0.36 / 1.00` |
| **OGLE EWS Bulge (`bwsb_g18`)** | `592` (`35.3%`) | `2.88°` | `17.25` | `61` | `0.281 mas` | `0.203 mas` | `1.078` | `2.23 / 2.62 yr` | `1 / 2` | `0.29 / 1.00` |
| **OGLE EWS Bright ($G \le 16.5$)** | `120` (`7.15%` all / `85.1%` pre-cut) | `3.26°` | `15.91` | `64` | `0.190 mas` | `0.091 mas` | `1.055` | `2.11 / 2.14 yr` | `1 / 2` | `0.48 / 1.00` |
| **Northern $|b|=14^\circ$ ZTF** | `3,119` | `13.99°` | `15.07` | `97` | `~0.11 mas` | `~0.00 mas` | `0.998` | `1.23 yr` | `0 / 0` | `f16 = 0.95` |

- **Rejection breakdown in `DISCOVERY_EWS` (`1,679` stars):** `803` (`47.8%`) fail `G <= 18`, `157` (`9.4%`) fail base coverage, `98` (`5.8%`) have too few Gaia transits, `21` (`1.3%`) fail clean CCD count, `8` (`0.5%`) fail sparsity/span, leaving **`592` (`35.3%`)** passing `bwsb_g18` (`312` with KMTNet overlap). In `DISCOVERY_GD` / `VAL_SKY_GD` inner-disk fields (`409` stars, `G_med = 19.1`), only **`21` (`5.1%`)** pass `bwsb_g18`.
- **Selection caveat:** `DISCOVERY_EWS` stars were originally detected as OGLE microlensing alerts (already guaranteeing OGLE monitoring and finite baseline); unbiased bulge field stars require explicit Gaia DR4 $G \le 16.5$ + quality pre-selection to achieve the `~85%` quality survival seen in bright EWS targets.

### Parts 3B & 3C — Empirical Bulge Recovery (448 Phase 22 v4 trials + 144 new Phase 39 frozen Detector v5 trials)

| Bulge $G$ stratum | P22 v4 `fresh_benchmark` $\theta_E=4\text{ mas}$ | P22 v4 `fresh_benchmark` $\theta_E=10\text{ mas}$ | P22 v4 `signal_in_overlap` | **P39 v5 bulge halo $a=10^6\text{ km}$** (`0/36` pt FP) | **P39 v5 bulge halo $a=10^5\text{ km}$** (`0/36` pt FP) | Median AL err / `fbl` / v5 CCD drops |
|---|---:|---:|---:|---:|---:|---|
| **Bright ($G \le 16.5$)** | `3/10` (`30.0%`) | `7/10` (`70.0%`) | `3/20` (`15.0%`) | **`6/12` (`50.0%`)** | **`0/12` (`0.0%`)** | `0.175 mas` / `0.97` / `0.5 tr` |
| **Mid ($16.5 < G \le 17.5$)** | `2/25` (`8.0%`) | `6/25` (`24.0%`) | `2/50` (`4.0%`) | **`1/12` (`8.3%`)** | **`0/12` (`0.0%`)** | `0.266 mas` / `1.00` / `0.5 tr` |
| **Faint ($17.5 < G \le 18.0$)** | `0/13` (`0.0%`) | `6/13` (`46.2%`) | `0/26` (`0.0%`) | **`1/12` (`8.3%`)** | **`0/12` (`0.0%`)** | `0.340 mas` / `1.00` / `0.0 tr` |
| **Combined $G \le 18.0$** | `5/48` (`10.4%`) | `19/48` (`39.6%`) | `5/96` (`5.2%`) | **`8/36` (`22.2%`)** | **`0/36` (`0.0%`)** | **`0/72` P39 pt FP; `0/891` P22 ctrl FP** |

- **Equal performance across the $u_0$ gap in the bulge:** At halo $a = 10^6\text{ km}$, Part 3C recovered **`4/18` (`22.2%`)** in `u0 ∈ [0.10, 0.35]` and **`4/18` (`22.2%`)** in `u0 ∈ [0.35, 1.15]`, while Phase 22 confirmed **`0/85` (`0.0%`)** bulge detections beyond $|u_0| > 1.15$ (where blending and AL noise overwhelm the outer dip wing).
- **Why KMTNet didn't rescue faint bulge stars in Phase 22:** In `fresh_benchmark`, `OGLE+Gaia` (`37.5%`) actually outperformed `OGLE+KMTNet+Gaia` (`12.5%`) because extra dense ground streams did not cure the **Gaia AL astrometric bottleneck** (`failed_cv_null`, `failed_lovo`, `failed_joint_epoch_evidence`, `failed_point_trend_equal`) and slightly increased photometric systematics on faint crowded targets.

![Archival Galactic bulge survival funnel, Gaia AL noise vs G, and empirical bulge Detector v4/v5 recovery](results/bulge_archival_audit.svg)

---

## 3. Objective 4 — Genuine Galactic Bulge Discovery Potential (`Usable` vs `Enrolled` Stars Required)

Full table across halo and disk models: [`results/objective4_genuine_bulge_feasibility.csv`](results/objective4_genuine_bulge_feasibility.csv); calibration audit: [`results/objective4_summary.json`](results/objective4_summary.json).

Using our empirically calibrated bulge Detector v5 efficiency model per $G$-stratum (fitted jointly to all Phase 22 + Phase 39 Part 3C bulge trials: `bright <=16.5` $\theta_{50,0} = 4.69\text{ mas}$; `mid` $\theta_{50,0} = 6.93\text{ mas}$; `faint` $\theta_{50,0} = 5.85\text{ mas}$, $t_{\mathrm{short}} = 64.4\text{ d}$):

### Halo isothermal ($v_c = 220\text{ km/s}$), target $n_{0,95} = 0.1\text{ pc}^{-3}$ (`95%` detection probability)

| Throat radius $a$ | Survey architecture | Overlap | Survival (`pre-cut / unsel`) | Per-usable-star gain vs current ZTF | Ratio vs P38 idealized bulge | **Usable stars required** | **Enrolled stars (Gaia pre-cut)** | **Enrolled stars (unselected OGLE)** | $n_{0,95}$ at `100k` usable ($\mathrm{pc}^{-3}$) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`10^6 km`** | Current Northern ZTF (gap-closed) | `1.23 yr` | `88% / 88%` | `1.0×` | `0.017×` | `201,134` | `228,561` | `228,561` | `0.201` |
| **`10^6 km`** | Full `5.5 yr` Northern $|b|=14^\circ$ | `5.50 yr` | `88% / 88%` | `4.9×` | `0.081×` | `41,036` | `46,632` | `46,632` | `0.041` |
| **`10^6 km`** | *P38 idealized bulge (untested transfer\*)* | `5.50 yr` | `100%*` | `60.6×*` | `1.000×` | `3,318*` | `3,318*` | `3,318*` | `0.0033*` |
| **`10^6 km`** | Bulge BWSB $G \le 18$ (archived EWS) | `2.23 yr` | `35.3% / 35.3%` | `2.9×` | `0.048×` | **`69,282`** | **`196,490`** | `196,490` | `0.069` |
| **`10^6 km`** | Bulge BWSB $G \le 18$ (full archival) | `5.00 yr` | `35.3% / 35.3%` | `7.2×` | `0.119×` | **`27,882`** | **`79,075`** | `79,075` | `0.028` |
| **`10^6 km`** | Bulge bright $G \le 16.5$ (archived EWS) | `2.11 yr` | `85.1% / 7.15%` | `7.1×` | `0.116×` | **`28,518`** | **`33,507`** | `398,851` | `0.029` |
| **`10^6 km`** | **Bulge bright $G \le 16.5$ (full archival)** | **`5.00 yr`** | **`85.1% / 7.15%`** | **`17.5×`** | **`0.289×`** | **`11,495`** | **`13,506`** | `160,763` | **`0.0115`** |
| **`10^5 km`** | Current Northern ZTF (gap-closed) | `1.23 yr` | `88% / 88%` | `1.0×` | `0.035×` | `3.25M` | `3.69M` | `3.69M` | `3.25` |
| **`10^5 km`** | **Full `5.5 yr` Northern $|b|=14^\circ$** | **`5.50 yr`** | **`88% / 88%`** | **`4.55×`** | **`0.161×`** | **`714,963`** | **`812,458`** | `812,458` | **`0.715`** |
| **`10^5 km`** | *P38 idealized bulge (untested transfer\*)* | `5.50 yr` | `100%*` | `28.2×*` | `1.000×` | `115,172*` | `115,172*` | `115,172*` | `0.115*` |
| **`10^5 km`** | Bulge BWSB $G \le 18$ (full archival) | `5.00 yr` | `35.3% / 35.3%` | `0.93×` | `0.033×` | `3.48M` | `9.87M` | `9.87M` | `3.48` |
| **`10^5 km`** | Bulge bright $G \le 16.5$ (full archival) | `5.00 yr` | `85.1% / 7.15%` | `3.30×` | `0.117×` | `986,711` | `1.16M` | `13.80M` | `0.987` |

- **Galactic disk ($a = 10^6\text{ km}$, $n_0 = 0.1\text{ pc}^{-3}$):** Pre-selected bright bulge giants ($G \le 16.5$, full `5.0 yr`) require **`80,649` usable (`94,758` pre-selected enrolled)** stars (`5.2×` higher than Phase 38's idealized `15,381`, yet still **`42.4×` better per usable star than current Northern ZTF (`3.42M`)** and `4.4×` better than full 5.5-year Northern (`357,541`)). At disk $a = 10^5\text{ km}$, bright bulge (`2.21M` usable) and full 5.5-year Northern (`2.47M` usable) are nearly tied.

![Genuine Galactic bulge usable and enrolled star requirements vs Phase 38 idealized benchmark](results/genuine_bulge_feasibility.svg)

---

## 4. Scientific Decision & Limitations

1. **Both peer-review hypotheses are decisively resolved:**
   - The Northern ZTF $u_0 \in (0.35, 1.15)$ gap was **not** a hidden efficiency collapse — Phase 38's `3,234`-star limits actually tighten slightly (`5.57 → 5.48 pc^-3` at halo $10^6\text{ km}$, `106.4 → 95.2 pc^-3` at halo $10^5\text{ km}$).
   - Conversely, Phase 38's idealized `3,318`-star bulge projection **was** substantially optimistic (`3.5×` too optimistic in usable stars even for pre-selected bright $G \le 16.5$ giants at full 5-year overlap, and `8.4×–21×` too optimistic for general $G \le 18$ bulge stars).
2. **Exact optimal observational strategy going forward:**
   - **Do NOT run a general $G \le 18$ bulge search** (`79k–196k` enrolled stars for halo $10^6\text{ km}$, and worse than Northern fields at $10^5\text{ km}$).
   - **ONLY pursue a Galactic bulge campaign if full 2014–2019 (~5 yr) ground photometry (OGLE-IV / KMTNet archival fields, not just short EWS alert segments) is accessible for Gaia-DR4-pre-selected bright red-clump / RGB bulge giants ($G \le 16.5$, low `RUWE`, low `gaia_excess_noise`)** — where **`~13,500` enrolled (`~11,500` usable) stars** genuinely cross $n_{0,95} \le 0.1\text{ pc}^{-3}$ at halo $a = 10^6\text{ km}$ (`~17.5×` more efficient than current Northern ZTF).
   - **For $a \sim 10^5\text{ km}$**, full-baseline (`5.5 yr`) uncrowded intermediate-latitude distant giants (`|b| ≈ 8°–14°`, $D_S > 3.5\text{ kpc}$) actually outperform the crowded Galactic bulge per usable star!
3. **Key caveats preserved:**
   - All $n_{0,95}$ figures remain **model-conditional Poisson sensitivity bounds** conditional on the assumed Galactic halo/disk profiles and calibrated Detector v5 efficiency surfaces.
   - Archival `DISCOVERY_EWS` stars are microlensing-alert-selected; a prospective bright-giant ($G \le 16.5$) bulge campaign should first run a small (`~100`-star) pilot on non-alert archival OGLE-IV / KMTNet field light curves to verify that `~85%` quality survival and `~5.0 yr` overlap hold on unbiased bright bulge giants.
4. **Verification:** `tests/test_phase39.py` + all prior test suites pass; all Phase 39 outputs and SVG figures are checksum-locked in [`results/RESULTS_SHA256SUMS.txt`](results/RESULTS_SHA256SUMS.txt).
