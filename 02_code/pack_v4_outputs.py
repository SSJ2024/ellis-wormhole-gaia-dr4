"""Archive finished Phase 22 run with per-source scores, all raw arrays and manifests.
No archive/release is represented as complete with missing trials."""
import argparse, hashlib, json, shutil
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import phase22_inputs as I
import phase22_runner as R

def pack(work, lock, archive, logs):
    L,A=Path(lock),Path(archive);A.mkdir(parents=True,exist_ok=True)
    R.verify(work,L)
    verdict=R.report(L)
    sky=json.loads((L/"real_sky_status.json").read_text())
    s=I.read(L/"scores.csv");q=I.read(L/"summary.csv")
    assert len(s)==1339 and len(list((L/"injections").glob("*.npz")))==1339
    # Preserve all shards even on errors, but refuse to call incomplete fit arrays complete.
    if len(list((L/"fits").glob("*.npz")))!=1339:
        raise ValueError("Missing fit arrays; preserve work artifact and investigate before release")
    src=s.groupby(["source_id","suite","data_domain"]).agg(trials=("candidate","size"),flags=("candidate","sum"),errors=("status",lambda x:int(x.ne("evaluated").sum()))).reset_index()
    src.to_csv(L/"per_source_scores.csv",index=False)
    for p in sorted(L.glob("*")):
        if p.is_file():shutil.copy2(p,A/p.name)
    for p in sorted(Path(logs).glob("*.log")):shutil.copy2(p,A/p.name)
    for name in ("injections","fits","evidence","shards","real_fits","real_evidence","real_shards"):
        files=sorted((L/name).rglob("*"))
        files=[p for p in files if p.is_file()]
        if not files:continue
        part=1;size=0;z=None
        try:
            for p in files:
                if z is None or size+p.stat().st_size>40_000_000:
                    if z:z.close()
                    z=ZipFile(A/f"{name}_part{part:02d}.zip","w",compression=ZIP_DEFLATED,compresslevel=3);part+=1;size=0
                z.write(p,p.relative_to(L));size+=p.stat().st_size
        finally:
            if z:z.close()
    for p in (I.ROOT/"03_validation/phase22/audit").glob("*"):
        if p.is_file() and p.suffix in (".json",".gz",".csv") and p.name!="per_injection_audit.csv":
            shutil.copy2(p,A/p.name)
    shutil.copy2(I.ROOT/"03_validation/phase22/PREREGISTRATION.md",A/"PREREGISTRATION.md")
    shutil.copy2(R.CONFIG,A/"phase22_config.json")
    fig,ax=plt.subplots(figsize=(10,5))
    x=q[~q.subset.str.startswith("explicit_null")].copy()
    ax.barh(x.subset,100*x.rate,color="#2f607e")
    ax.set(xlabel="Simulated recovery (%)",xlim=(0,100),title="Detector v4 frozen validation")
    for i,r in enumerate(x.itertuples()):ax.text(min(98,100*r.rate+1),i,f"{r.flags}/{r.n}",va="center")
    fig.tight_layout();fig.savefig(A/"simulated_recovery.png",dpi=180);plt.close(fig)
    status="YES" if verdict["survey_ready"] else "NO"
    report=["# Phase 22 — Detector v4","",f"**Survey-ready: {status}.** No wormhole detection claimed.","","| Subset | Flags / trials | Rate | Errors |","|---|---:|---:|---:|"]
    for r in q.itertuples():report.append(f"| {r.subset} | {r.flags}/{r.n} | {r.rate:.2%} | {r.errors} |")
    report+=["","Positive subsets are simulated injections; OCVS is reused real-sky variable control. Null totals mix these distinct categories. Confidence intervals are descriptive IID; source dependence limits interpretation.","",f"Real-sky search: {sky}.","","Gates: "+str(verdict["gates"]),"","Original 64 were historical replay. No prior real sky outcomes were used for tuning. AGIS noise model was retained; independent confirmation required for any real survivor."]
    (A/"Phase22_REPORT.md").write_text("\n".join(report)+"\n")
    files=[p for p in sorted(A.iterdir()) if p.is_file() and not p.name.startswith(("SHA256SUMS","ARTEFACT_MANIFEST"))]
    manifest=[{"name":p.name,"bytes":p.stat().st_size,"sha256":I.sha(p)} for p in files]
    (A/"ARTEFACT_MANIFEST_v0.22.0.json").write_text(json.dumps(manifest,indent=2)+"\n")
    files.append(A/"ARTEFACT_MANIFEST_v0.22.0.json")
    (A/"SHA256SUMS_v0.22.0.txt").write_text("".join(f"{I.sha(p)}  {p.name}\n" for p in files))
    for entry in manifest:assert I.sha(A/entry["name"])==entry["sha256"]
    for f in A.glob("*.zip"):
        with ZipFile(f) as z:assert z.testzip() is None
    print(f"Packed and verified {len(files)} files in {A}",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--work",required=True);p.add_argument("--lock",required=True);p.add_argument("--archive",required=True);p.add_argument("--logs",required=True);a=p.parse_args();pack(a.work,a.lock,a.archive,a.logs)
