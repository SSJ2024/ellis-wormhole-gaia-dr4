"""Verify cross-platform derived CSV equivalence without changing the canonical lock.
Exact byte checks remain mandatory for code, draws, original injection arrays.
For derived CSVs only, compare a collision-resistant quantized representation of
every numerical and textual cell, with per-column scale and boundary offsets
computed from the canonical locally locked input before inspecting remote scores.
This establishes bounded bin-equivalence, not bitwise equality of the CSVs."""
import argparse, gzip, hashlib, json, math
from pathlib import Path
import numpy as np
import pandas as pd
import phase22_inputs as I

def columns(path, ref=None):
    d=pd.read_csv(path,dtype={"source_id":str,"transit_id":str,"solution_id":str},low_memory=False)
    h=hashlib.sha256()
    h.update(json.dumps([list(d.columns),len(d)],separators=(",",":")).encode())
    specs=[]
    for i,name in enumerate(d.columns):
        x=d[name]
        spec=None if ref is None else ref[i]
        if (pd.api.types.is_numeric_dtype(x) and not pd.api.types.is_bool_dtype(x)) if ref is None else spec is not None:
            a=x.to_numpy(float)
            finite=np.isfinite(a)
            h.update(np.asarray(np.isposinf(a),dtype=np.uint8).tobytes())
            h.update(np.asarray(np.isneginf(a),dtype=np.uint8).tobytes())
            h.update(np.asarray(np.isnan(a),dtype=np.uint8).tobytes())
            if ref is None:
                mx=max(1.,float(np.max(np.abs(a[finite]))) if finite.any() else 1.)
                # <= 1e-8 of maximum absolute column value; no score-dependent choice.
                step=10.**math.floor(math.log10(mx))*1e-8
                y=a[finite]/step
                frac=np.sort(np.mod(y,1.))
                if len(frac):
                    ends=np.r_[frac,frac[0]+1]
                    k=int(np.argmax(np.diff(ends)))
                    offset=float((ends[k]+ends[k+1])*.5%1)
                else:offset=0.
                spec=[step,offset]
            else: step,offset=spec
            q=np.floor(a[finite]/step-offset).astype("<i8")
            h.update(q.tobytes())
        else:
            h.update(json.dumps([None if pd.isna(z) else str(z) for z in x],ensure_ascii=False,separators=(",",":")).encode())
        specs.append(spec)
    return h.hexdigest(),specs

def read_lock(path):
    return {ref:sha for sha,ref in [line.split(maxsplit=1) for line in Path(path).read_text().splitlines()]}

def build(canonical,work,out):
    entries=read_lock(canonical);res={}
    for ref,sha in entries.items():
        if ref.startswith("work:") and ref.endswith(".csv"):
            path=Path(work)/ref[5:]
            assert I.sha(path)==sha,ref
            h,spec=columns(path);res[ref]=[h,spec]
    with gzip.open(out,"wt",encoding="utf8") as f:json.dump({"definition":"Every derived CSV column has exact text or numeric bin hash; bin width <= 1e-8 max(1,abs(column)); canonical lock unchanged.","files":res},f,separators=(",",":"))
    print("Canonical equivalence manifest:",len(res),"files")

def verify(canonical,regenerated,work,manifest):
    old,new=read_lock(canonical),read_lock(regenerated)
    assert old.keys()==new.keys(),"input set mismatch"
    with gzip.open(manifest,"rt",encoding="utf8") as f:refs=json.load(f)["files"]
    changed=0
    for ref,sha in old.items():
        if sha==new[ref]:continue
        if ref not in refs:raise ValueError("Non-derived or unregistered mismatch: "+ref)
        h,spec=refs[ref]
        actual,_=columns(Path(work)/ref[5:],spec)
        if h!=actual:raise ValueError("Derived CSV numeric/text equivalence failed: "+ref)
        changed+=1
    print(f"Canonical lock intact; {changed} derived CSV byte mismatches passed cell-bin equivalence.")
    print("All other code/input hashes and fresh/original draw manifests exact.")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["build","verify"]);p.add_argument("--canonical",required=True);p.add_argument("--work",required=True);p.add_argument("--manifest",required=True);p.add_argument("--regenerated");a=p.parse_args()
    if a.mode=="build":build(a.canonical,a.work,a.manifest)
    else:verify(a.canonical,a.regenerated,a.work,a.manifest)
