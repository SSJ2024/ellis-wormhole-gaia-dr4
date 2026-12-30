"""IRSA ZTF DR24 HATS indexed light-curve transport; never evaluates signal values."""
from __future__ import annotations
import csv
import io
import json
import math
from importlib.metadata import version
from typing import Callable

BUCKET='ipac-irsa-ztf'
PREFIX='ztf/enhanced/dr24/lc/hats'
URI=f's3://{BUCKET}/{PREFIX}'
COLUMNS=['objectid','objra','objdec','lightcurve']


def exact_query_ids(object_ids):
    ids=[str(x) for x in object_ids]
    if len(ids)!=len(set(ids)) or any(not x.isdigit() for x in ids):
        raise ValueError('object IDs must be unique exact digits')
    numbers=[int(x) for x in ids]
    if any(x>2**63-1 for x in numbers):raise ValueError('object ID exceeds HATS int64 index')
    return ids,numbers


def fetch_by_oid(object_ids):
    """Read only requested IDs via HATS' objectid index (public anonymous S3)."""
    ids,query_ids=exact_query_ids(object_ids)
    import lsdb
    catalog=lsdb.open_catalog(URI,columns=COLUMNS)
    indexes=list(catalog.hc_collection.all_indexes)
    if indexes.count('objectid')!=1:
        raise ValueError(f'unexpected HATS ID indexes: {indexes}')
    selected=catalog.id_search(values={'objectid':query_ids})
    frame=selected.compute(progress_bar=False)
    result={}
    for _,row in frame.iterrows():
        oid=str(row['objectid'])
        if oid not in set(ids) or oid in result:
            raise ValueError(f'foreign/duplicate HATS ID {oid}')
        lc=row['lightcurve']
        if hasattr(lc,'to_pandas'):lc=lc.to_pandas()
        if hasattr(lc,'to_dict'):lc=lc.to_dict(orient='records')
        if not isinstance(lc,list):raise ValueError(f'unexpected lightcurve for {oid}')
        clean=[]
        for e in lc:
            if not {'hmjd','mag','magerr','catflags'}<=set(e):raise ValueError('HATS LC schema changed')
            clean.append({k:e[k].item() if hasattr(e[k],'item') else e[k] for k in ('hmjd','mag','magerr','catflags')})
        result[oid]=dict(objectid=oid,objra=float(row['objra']),objdec=float(row['objdec']),lightcurve=clean)
    return result


def hmjd_to_mjd(hmjd,ra,dec):
    """Invert IRSA HMJD=HJD-2400000.5 to geocentric UTC MJD using Astropy's helio correction."""
    from astropy import units as u
    from astropy.coordinates import EarthLocation,SkyCoord
    from astropy.time import Time
    pos=SkyCoord(ra=float(ra)*u.deg,dec=float(dec)*u.deg,frame='icrs')
    geocentre=EarthLocation.from_geocentric(0*u.m,0*u.m,0*u.m)
    t=Time(float(hmjd)+2400000.5,format='jd',scale='utc',location=geocentre)
    correction=t.light_travel_time(pos,kind='heliocentric')
    return float(hmjd-correction.to_value(u.day))


def materialize_source(records,oid_meta,converter:Callable=hmjd_to_mjd):
    """Create Stage-B compatible opaque source bytes; raw nested HATS rows stay archived separately."""
    out=io.StringIO(newline='')
    fields=['oid','expid','hjd','mjd','mag','magerr','catflags','filtercode','ra','dec','limitmag']
    w=csv.DictWriter(out,fieldnames=fields,lineterminator='\n');w.writeheader()
    n=0
    for oid,meta in oid_meta.items():
        obj=records.get(oid)
        if obj is None:raise ValueError(f'HATS missing exact OID {oid}')
        if str(meta['filtercode']) not in ('zg','zr','zi'):raise ValueError('unsupported ZTF filter')
        if not (math.isfinite(obj['objra']) and math.isfinite(obj['objdec'])):raise ValueError('invalid HATS position')
        ora=float(meta.get('ra',meta.get('objra',obj['objra'])));odec=float(meta.get('dec',meta.get('objdec',obj['objdec'])))
        dra=(obj['objra']-ora)*math.cos(math.radians((obj['objdec']+odec)/2))*3600
        ddec=(obj['objdec']-odec)*3600
        if math.hypot(dra,ddec)>2.00005:raise ValueError(f'HATS/TAP position mismatch for OID {oid}')
        for i,e in enumerate(obj['lightcurve']):
            try:
                hmjd=float(e['hmjd'])
                mjd=converter(hmjd,obj['objra'],obj['objdec'])
                hjd_text=f'{hmjd+2400000.5:.8f}';mjd_text=f'{mjd:.10f}'
            except (ValueError,TypeError,KeyError):
                hjd_text='';mjd_text=''
            try:mag_text=str(float(e['mag']))
            except (ValueError,TypeError,KeyError):mag_text=''
            try:me_text=str(float(e['magerr']))
            except (ValueError,TypeError,KeyError):me_text=''
            try:cf_text=str(int(e['catflags']))
            except (ValueError,TypeError,KeyError):cf_text=''
            w.writerow(dict(oid=oid,expid=f'HATS:{oid}:{i}',hjd=hjd_text,mjd=mjd_text,mag=mag_text,magerr=me_text,catflags=cf_text,filtercode=meta['filtercode'],ra=f'{obj["objra"]:.10f}',dec=f'{obj["objdec"]:.10f}',limitmag=''))
            n+=1
    return out.getvalue().encode(),n


def raw_payload(records,requested):
    if not set(records)<=set(map(str,requested)):
        raise ValueError('HATS contains foreign object IDs')
    def json_value(value):
        if hasattr(value,'item'):value=value.item()
        if isinstance(value,float) and not math.isfinite(value):return None
        if isinstance(value,dict):return {str(k):json_value(v) for k,v in value.items()}
        if isinstance(value,(list,tuple)):return [json_value(v) for v in value]
        return value
    versions={}
    for name in ('lsdb','pyarrow','pandas'):
        try:versions[name]=version(name)
        except Exception:versions[name]='NOT_INSTALLED_IN_TEST_ENVIRONMENT'
    return json.dumps(json_value(dict(uri=URI,catalog='DR24 HATS',index='objectid',requested=list(map(str,requested)),records=records,versions=versions)),sort_keys=True,separators=(',',':'),allow_nan=False).encode()+b'\n'
