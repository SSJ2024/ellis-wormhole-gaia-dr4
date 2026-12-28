# Phase 18 (`v0.18.0`) Reproducibility Archive

All 27 artefacts plus `ARTEFACT_MANIFEST_v0.18.0.json` and
`SHA256SUMS_v0.18.0.txt` (`509.7 MB` / `486 MiB` total, max single file
`56.9 MB` / `54.3 MiB`) are committed verbatim under `archives/v0.18.0/` at
tag `v0.18.0` and automatically included in the `v0.18.0` release source
archive (matching `v0.13.0`–`v0.17.0`, where `uploads.github.com` returned
`HTTP 401` on the remote publishing proxy while `github.com` and
`api.github.com` succeeded).

Note: `Phase18_Fold_Predictions_And_Evidence.zip` is intentionally absent
because `cv_tables_verified == 0` under the locked Phase 18 run: no locked
`DISCOVERY` or `VAL_SKY` trial reached Stage 3 cross-validation
(`OGLE-2016-BLG-0059` / `4064049685012894080` failed `point_trend` in Stage 2,
and `5882451358234169984` / `r5_ellis` raised `ValueError` in
`_ccd_projection_joint` before Stage 3 CV).

## Verify & Reconstruct

From the repository root at `v0.18.0`:

```bash
(cd archives/v0.18.0 && sha256sum -c SHA256SUMS_v0.18.0.txt)
mkdir -p work_p18
for z in archives/v0.18.0/Phase18_*.zip; do unzip -q -o "$z" -d work_p18; done
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python 02_code/phase18_blind.py \
  --mode audit --work-dir work_p18 --lock-dir 03_validation/phase18/blind
```

Direct download URL pattern for every file:

```text
https://github.com/SSJ2024/ellis-wormhole-gaia-dr4/raw/v0.18.0/archives/v0.18.0/<filename>
```

## Data Credits

- ESA/Gaia/DPAC — https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/
- OGLE-IV Early Warning System (Udalski et al. 2015), Galactic Disk Microlensing (Mróz et al. 2020), BLG errorbar recalibration (Skowron et al. 2016), and OCVS (Soszyński et al.).
