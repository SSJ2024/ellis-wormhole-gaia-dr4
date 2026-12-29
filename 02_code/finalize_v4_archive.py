"""Update docs only from complete checksum-verified Phase 22 output."""
from pathlib import Path
import hashlib,json,csv
ROOT=Path(__file__).resolve().parents[1]
A=ROOT/"archives/v0.22.0"
def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
for line in (A/"SHA256SUMS_v0.22.0.txt").read_text().splitlines():
    sha,name=line.split(maxsplit=1)
    assert digest(A/name.strip())==sha,name
v=json.loads((A/"verdict.json").read_text())
sky=json.loads((A/"real_sky_status.json").read_text())
rows={r["subset"]:r for r in csv.DictReader((A/"summary.csv").open())}
assert int(rows["explicit_null_all"]["n"])==891
assert int(rows["fresh_benchmark"]["n"])==96
assert int(rows["orig_p19_benchmark_64"]["n"])==64
assert v["gates"]["complete"] and v["gates"]["all_arrays"], "Incomplete run; no finalization"
if v["survey_ready"]:assert sky["status"]=="COMPLETE" and sky["primary_n"]==613 and sky["extended_n"]==884
else: assert sky["status"]=="NOT_RUN"
status="YES" if v["survey_ready"] else "NO"
table=["| Subset | Flags / trials | Rate | Errors |","|---|---:|---:|---:|"]
for r in rows.values():table.append(f"| {r['subset']} | {r['flags']}/{r['n']} | {float(r['rate']):.2%} | {r['errors']} |")
body="\n".join([f"## Phase 22 — Detector v4 (archive v0.22.0; release pending merge)","","**Survey-ready: "+status+".** No wormhole detection claimed.","","[Preregistration](03_validation/phase22/PREREGISTRATION.md) · [Complete checksummed archive](archives/v0.22.0/) · [Report](archives/v0.22.0/Phase22_REPORT.md)","","Positive trials are simulated; the original 64 are a historical replay. OCVS is reused real-sky variable control; all other explicit nulls are simulated on survey cadences.","",*table,"","Real sky: "+json.dumps(sky),"","Gate outcomes: "+json.dumps(v["gates"]),"","Historical audit and frozen protocol are unchanged. No tuning on real outcomes. Confidence intervals in archive are IID descriptive; finite and clustered controls do not prove zero false-alarm probability.",""])
p=ROOT/"README.md";s=p.read_text();i=s.index("## Phase 22 —");j=s.index("## Phase 20 —",i);p.write_text(s[:i]+body+"\n"+s[j:])
p=ROOT/"CHANGELOG.md";s=p.read_text();i=s.index("## Unreleased — Phase 22");j=s.index("## v0.21.0",i);p.write_text(s[:i]+body.replace("## Phase 22 —","## v0.22.0 —",1)+"\n"+s[j:])
print("Docs updated from verified complete archive; release still pending merge.")
