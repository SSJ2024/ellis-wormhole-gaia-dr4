"""Reconstruct only needed Phase 19 calibrated cadences from checksum-verified archives."""
from pathlib import Path
from zipfile import ZipFile
import hashlib
import pandas as pd
import phase19_ephem as E19
import phase19_blind as B19
from concurrent.futures import ProcessPoolExecutor

ROOT = Path(__file__).resolve().parents[1]
ARCH = ROOT / "archives"
NS = "phase22-v4-joint-al-20261229"

def read(path):
    return pd.read_csv(path, dtype={"source_id": str, "event": str, "trial": str}, low_memory=False)

def pfile(p, name):
    return ARCH / f"v0.{p}.0" / f"phase{p}_{name}.csv"

def ledger():
    return read(pfile(19, "completeness_ledger"))

def select_fresh():
    used = set(read(pfile(19, "blind_bwsb_cadences")).source_id)
    for p in (20, 21):
        used.update(read(pfile(p, "fresh_blind_cadences")).source_id)
    l = ledger()
    d = l[l.bwsb_g18 & l.split.eq("BLIND") & ~l.cohort.str.contains("OCVS", na=False) & ~l.source_id.isin(used)].copy()
    d["_hash"] = [hashlib.sha256(f"{NS}:{s}".encode()).hexdigest() for s in d.source_id]
    d = d.sort_values("_hash")
    f = pd.concat([d[d.kmt_n_streams.gt(0)].head(24), d[d.kmt_n_streams.eq(0)].head(24)]).drop(columns="_hash")
    assert len(f) == 48 and not set(f.source_id) & used
    return f

def sha(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def verify_archive(p):
    root = ARCH / f"v0.{p}.0"
    for line in (root / f"SHA256SUMS_v0.{p}.0.txt").read_text().splitlines():
        digest, rel = line.split(maxsplit=1)
        if sha(root / rel.strip().lstrip("*")) != digest:
            raise ValueError(f"Archive checksum mismatch: {rel}")

def _ingest(args):
    work, rec = args
    W = Path(work)
    D = W / "01_data/phase19"
    old = W / "01_data/phase18"
    sid = rec["source_id"]
    od = D / "derived_ogle" / f"{sid}.csv"
    ga = D / "derived_gaia" / sid / "astrometry_transit.csv"
    if not od.exists() or not ga.exists():
        stat = E19.process_gaia_p19(sid, old / "raw_gaia", D / "derived_gaia", min_transits=25)
        if stat["status"] != "ok":
            raise ValueError(stat)
        errcorr = E19.load_errcorr_table(old / "metadata/errcorr-OIV-BLG-I.dat")
        ec = errcorr.get(rec["subfield"]) if rec["catalogue"] == "OGLE_EWS" else None
        off = 2450000.0 if rec["catalogue"] == "OCVS_GD_LPV" else 0.0
        df, _ = E19.read_ogle_phot_p19(old / "raw_ogle" / f"{rec['event']}.dat", float(rec["ra"]), float(rec["dec"]), errcorr_coeff=ec, hjd_offset=off, t0_hjd=rec["t0_hjd"] if pd.notna(rec["t0_hjd"]) else None, tau=rec["tau"] if pd.notna(rec["tau"]) else None)
        od.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(od, index=False)
    jd = B19.load_real_joint(W, rec)
    return sid, len(jd.ta), len(jd.streams)

def prepare(work, sources, workers=8):
    W = Path(work).resolve()
    W.mkdir(parents=True, exist_ok=True)
    rows = ledger()
    rows = rows[rows.source_id.isin(sources)]
    if set(rows.source_id) != set(sources):
        raise ValueError("Cadence source missing from ledger")
    events = {f"{e}.dat" for e in rows.event}
    for p in (18, 19):
        verify_archive(p)
    for zpath in sorted((ARCH / "v0.18.0").glob("Phase18_*Raw*.zip")) + sorted((ARCH / "v0.19.0").glob("Phase19_*Derived.zip")) + sorted((ARCH / "v0.19.0").glob("Phase19_KMTNet*Receipts*.zip")):
        with ZipFile(zpath) as z:
            for n in z.namelist():
                parts = n.split("/")
                if len(parts) < 4:
                    continue
                take = (parts[1] == "phase18" and ((parts[2] == "raw_gaia" and len(parts)>3 and parts[3] in sources) or (parts[2] == "raw_ogle" and Path(n).name in events) or n.endswith("errcorr-OIV-BLG-I.dat"))) or (parts[1] == "phase19" and parts[2] in ("derived_gaia", "derived_kmtnet", "derived_ogle") and len(parts)>3 and (parts[3] in sources or Path(parts[3]).stem in sources))
                if take and not n.endswith("/"):
                    z.extract(n, W)
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for i, item in enumerate(ex.map(_ingest, [(str(W), r) for r in rows.to_dict("records")]), 1):
            if i % 25 == 0 or i == len(rows):
                print(f"Ingested {i}/{len(rows)}", flush=True)
    print(f"Prepared {len(rows)} real cadences (no candidate scoring)", flush=True)

def unpack_injections(p, work):
    verify_archive(p)
    root = ARCH / f"v0.{p}.0"
    paths = sorted(root.glob(f"Phase{p}_BLIND*Arrays*.zip"))
    if not paths:
        raise ValueError(f"No arrays for {p}")
    w = Path(work)
    for zpath in paths:
        with ZipFile(zpath) as z:
            z.extractall(w)
