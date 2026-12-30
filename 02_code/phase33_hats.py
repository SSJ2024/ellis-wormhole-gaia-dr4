"""IRSA ZTF DR24 HATS indexed light-curve transport; never evaluates signal values."""
from __future__ import annotations
import csv
import io
import json
import math
import threading
from numbers import Integral
from importlib.metadata import version
from typing import Callable

BUCKET='ipac-irsa-ztf'
PREFIX='ztf/enhanced/dr24/lc/hats'
URI=f's3://{BUCKET}/{PREFIX}'
OBJECT_URI=f's3://{BUCKET}/ztf/enhanced/dr24/objects/hats'
OBJECT_COLUMNS=['oid','ra','dec','filtercode']
COLUMNS=['objectid','objra','objdec','filterid','nepochs','lightcurve']
BAND_BY_FILTER={1:'zg',2:'zr',3:'zi'}

_META_LOCK=threading.Lock()
_FS_LOCAL=threading.local()
_PARTITIONS_CACHE:dict[str,tuple[int,list[dict]]]= {}
_STEM_FILES_CACHE:dict[str,list[str]]={}
_FILE_INFO_CACHE:dict[str,dict]={}


def _get_fs():
    import s3fs
    fs=getattr(_FS_LOCAL,'fs',None)
    if fs is None:
        fs=s3fs.S3FileSystem(anon=True)
        _FS_LOCAL.fs=fs
    return fs


def _cached_info(fs,name):
    with _META_LOCK:
        info=_FILE_INFO_CACHE.get(name)
    if info is None:
        info=fs.info(name)
        with _META_LOCK:
            _FILE_INFO_CACHE[name]=info
    return info


def exact_id(value):
    if isinstance(value,bool) or not isinstance(value,(Integral,str)):
        raise ValueError('non-exact HATS object ID')
    oid=str(value)
    exact_query_ids([oid])
    return oid


def separation_arcsec(ra1,dec1,ra2,dec2):
    ra1,dec1,ra2,dec2=map(math.radians,(ra1,dec1,ra2,dec2))
    a=math.sin((dec2-dec1)/2)**2+math.cos(dec1)*math.cos(dec2)*math.sin((ra2-ra1)/2)**2
    return math.degrees(2*math.asin(min(1.,math.sqrt(max(0.,a)))))*3600


def objects_in_cone(ra,dec,radius_arcsec=2.):
    """Independent DR24 object-table cone. No TAP, light curves or signal summaries."""
    import pyarrow.parquet as pq,numpy as np
    radius_arcsec=float(radius_arcsec);ra=float(ra);dec=float(dec)
    if not (0<=ra<360 and -90<=dec<=90 and radius_arcsec==2.):
        raise ValueError('invalid locked 2-arcsec coordinate request')
    fs=_get_fs();base=f'{BUCKET}/ztf/enhanced/dr24/objects/hats/ztf_dr24_objects-hats'
    result=[];seen=set();bound=(radius_arcsec+0.00005)/3600
    ra_bound=bound/max(1e-12,math.cos(math.radians(min(90.,abs(dec)+bound))))
    for name in cone_files(fs,base,ra,dec,radius_arcsec):
        info=_cached_info(fs,name)
        with fs.open(name,'rb',block_size=1024*1024,cache_type='none') as f:
            pf=pq.ParquetFile(f,pre_buffer=False)
            for rg in range(pf.num_row_groups):
                for batch in pf.iter_batches(batch_size=65536,row_groups=[rg],columns=OBJECT_COLUMNS,use_threads=False):
                    ras=batch.column(batch.schema.get_field_index('ra')).to_numpy(zero_copy_only=False).astype(float)
                    decs=batch.column(batch.schema.get_field_index('dec')).to_numpy(zero_copy_only=False).astype(float)
                    coarse=(np.abs(decs-dec)<=bound)&(np.abs((ras-ra+180)%360-180)<=ra_bound)
                    if not coarse.any():continue
                    for row in batch.filter(coarse).to_pylist():
                        ora=float(row['ra']);odec=float(row['dec'])
                        if separation_arcsec(ra,dec,ora,odec)>radius_arcsec+0.00005:continue
                        oid=exact_id(row['oid']);band=str(row['filtercode'])
                        if oid in seen or band not in BAND_BY_FILTER.values():raise ValueError('duplicate or invalid HATS object metadata')
                        seen.add(oid);result.append(dict(oid=oid,ra=ora,dec=odec,filtercode=band,parquet_parent=dict(path=name,row_group=rg,etag=info.get('ETag'),size=info.get('size'))))
    return sorted(result,key=lambda row:int(row['oid']))


def object_payload(rows,ra,dec,radius_arcsec=2.):
    return json.dumps(dict(uri=OBJECT_URI,columns=OBJECT_COLUMNS,
        query=dict(ra=float(ra),dec=float(dec),radius_arcsec=float(radius_arcsec)),
        row_count=len(rows),records=rows,lsdb=version('lsdb')),
        sort_keys=True,separators=(',',':'),allow_nan=False).encode()+b'\n'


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
    return records_from_frame(selected.compute(progress_bar=False),ids)


def cone_files(fs,base,ra,dec,radius_arcsec):
    """Enumerate all parquet files in HATS pixels intersecting the fixed cone."""
    from astropy import units as u
    from astropy.coordinates import Longitude,Latitude
    import cdshealpix
    with _META_LOCK:
        cached=_PARTITIONS_CACHE.get(base)
    if cached is None:
        with fs.open(base+'/partition_info.csv','rb') as f:
            partitions=list(csv.DictReader(io.StringIO(f.read().decode())))
        depth=max(int(p['Norder']) for p in partitions)
        with _META_LOCK:
            _PARTITIONS_CACHE[base]=(depth,partitions)
    else:
        depth,partitions=cached
    pixels,_,_=cdshealpix.cone_search(Longitude(ra*u.deg),Latitude(dec*u.deg),radius_arcsec*u.arcsec,depth,flat=True)
    selected=[p for p in partitions if any(int(pixel)>>(2*(depth-int(p['Norder'])))==int(p['Npix']) for pixel in pixels)]
    for partition in selected:
        stem=f"{base}/dataset/Norder={partition['Norder']}/Dir={partition['Dir']}/Npix={partition['Npix']}"
        with _META_LOCK:
            files=_STEM_FILES_CACHE.get(stem)
        if files is None:
            files=sorted(name for name in fs.find(stem) if name.endswith('.parquet'))
            if not files:raise ValueError(f'HATS partition unavailable: {stem}')
            with _META_LOCK:
                _STEM_FILES_CACHE[stem]=files
        yield from files


def fetch_in_cone(ra,dec,object_ids,radius_arcsec=2.):
    """Read only matching Parquet row groups and bounded batches, never whole LC partitions."""
    ids,_=exact_query_ids(object_ids)
    ra=float(ra);dec=float(dec);radius_arcsec=float(radius_arcsec)
    if not (0<=ra<360 and -90<=dec<=90 and radius_arcsec==2.):
        raise ValueError('invalid locked 2-arcsec coordinate request')
    if not ids:return {}
    import pyarrow as pa,pyarrow.compute as pc,pyarrow.parquet as pq
    fs=_get_fs();base=f'{BUCKET}/{PREFIX}/ztf_dr24_lc-hats'
    wanted=pa.array([int(oid) for oid in ids],type=pa.int64());result={}
    for name in cone_files(fs,base,ra,dec,radius_arcsec):
            info=_cached_info(fs,name)
            with fs.open(name,'rb',block_size=1024*1024,cache_type='none') as f:
                pf=pq.ParquetFile(f,pre_buffer=False)
                for rg in range(pf.num_row_groups):
                    oid_col=pf.read_row_group(rg,columns=['objectid'],use_threads=False)['objectid']
                    match=oid_col.filter(pc.is_in(oid_col,value_set=wanted)).to_pylist()
                    if not match:continue
                    if len(match)!=len(set(match)):raise ValueError('duplicate HATS OID in row group')
                    remaining=set(match)
                    for batch in pf.iter_batches(batch_size=1024,row_groups=[rg],columns=COLUMNS,use_threads=False):
                        hit=batch.filter(pc.is_in(batch.column(batch.schema.get_field_index('objectid')),value_set=wanted))
                        for row in hit.to_pylist():
                            oid=exact_id(row['objectid'])
                            if oid in result:raise ValueError(f'duplicate HATS OID {oid}')
                            nested=row['lightcurve']
                            names=('hmjd','mag','magerr','catflags')
                            if not isinstance(nested,dict) or not all(k in nested for k in names) or len({len(nested[k]) for k in names})!=1:
                                raise ValueError(f'HATS nested schema/count mismatch {oid}')
                            row['lightcurve']=[dict(zip(names,v)) for v in zip(*(nested[k] for k in names))]
                            record=checked_record(row,ids)
                            record['parquet_parent']=dict(path=name,row_group=rg,etag=info.get('ETag'),size=info.get('size'))
                            result[oid]=record;remaining.remove(int(oid))
                        if not remaining:break
                    if remaining:raise ValueError('HATS metadata/lightcurve row group mismatch')
    return result


def objects_in_cones(stars,radius_arcsec=2.):
    """Scan each unique HATS object Parquet file once across a batch of locked 2-arcsec cones."""
    import pyarrow.parquet as pq,numpy as np
    radius_arcsec=float(radius_arcsec)
    if radius_arcsec!=2.:raise ValueError('invalid locked 2-arcsec coordinate request')
    fs=_get_fs();base=f'{BUCKET}/ztf/enhanced/dr24/objects/hats/ztf_dr24_objects-hats'
    bound=(radius_arcsec+0.00005)/3600
    by_file:dict[str,list[tuple[str,float,float,float]]]={}
    results={str(sid):[] for sid,_,_ in stars}
    seen={str(sid):set() for sid,_,_ in stars}
    failed:dict[str,Exception]={}
    for sid,ra,dec in stars:
        sid=str(sid);ra=float(ra);dec=float(dec)
        if not (0<=ra<360 and -90<=dec<=90):
            failed[sid]=ValueError('invalid locked coordinate');continue
        ra_bound=bound/max(1e-12,math.cos(math.radians(min(90.,abs(dec)+bound))))
        try:
            for name in cone_files(fs,base,ra,dec,radius_arcsec):
                by_file.setdefault(name,[]).append((sid,ra,dec,ra_bound))
        except Exception as exc:
            failed[sid]=exc
    for name in sorted(by_file):
        targets=[t for t in by_file[name] if t[0] not in failed]
        if not targets:continue
        dec_lo=min(d-bound for _,_,d,_ in targets);dec_hi=max(d+bound for _,_,d,_ in targets)
        try:
            info=_cached_info(fs,name)
            with fs.open(name,'rb',block_size=1024*1024,cache_type='none') as f:
                pf=pq.ParquetFile(f,pre_buffer=False)
                for rg in range(pf.num_row_groups):
                    for batch in pf.iter_batches(batch_size=65536,row_groups=[rg],columns=OBJECT_COLUMNS,use_threads=False):
                        decs=batch.column(batch.schema.get_field_index('dec')).to_numpy(zero_copy_only=False).astype(float)
                        dec_mask=(decs>=dec_lo)&(decs<=dec_hi)
                        if not dec_mask.any():continue
                        sub=batch.filter(dec_mask)
                        sub_ras=sub.column(sub.schema.get_field_index('ra')).to_numpy(zero_copy_only=False).astype(float)
                        sub_decs=sub.column(sub.schema.get_field_index('dec')).to_numpy(zero_copy_only=False).astype(float)
                        for sid,ra,dec,ra_bound in targets:
                            coarse=(np.abs(sub_decs-dec)<=bound)&(np.abs((sub_ras-ra+180)%360-180)<=ra_bound)
                            if not coarse.any():continue
                            for row in sub.filter(coarse).to_pylist():
                                ora=float(row['ra']);odec=float(row['dec'])
                                if separation_arcsec(ra,dec,ora,odec)>radius_arcsec+0.00005:continue
                                oid=exact_id(row['oid']);band=str(row['filtercode'])
                                if oid in seen[sid] or band not in BAND_BY_FILTER.values():
                                    raise ValueError(f'duplicate or invalid HATS object metadata for {sid}')
                                seen[sid].add(oid)
                                results[sid].append(dict(oid=oid,ra=ora,dec=odec,filtercode=band,parquet_parent=dict(path=name,row_group=rg,etag=info.get('ETag'),size=info.get('size'))))
        except Exception as exc:
            for sid,_,_,_ in targets:failed[sid]=exc
    out={sid:sorted(rows,key=lambda r:int(r['oid'])) for sid,rows in results.items() if sid not in failed}
    return out,failed


def fetch_in_cones(targets,radius_arcsec=2.):
    """Scan each unique HATS light-curve Parquet file once across a batch of locked cones."""
    radius_arcsec=float(radius_arcsec)
    if radius_arcsec!=2.:raise ValueError('invalid locked 2-arcsec coordinate request')
    import pyarrow as pa,pyarrow.compute as pc,pyarrow.parquet as pq
    fs=_get_fs();base=f'{BUCKET}/{PREFIX}/ztf_dr24_lc-hats'
    by_file:dict[str,list[tuple[str,list[str]]]]={}
    results={str(sid):{} for sid,_,_,_ in targets}
    failed:dict[str,Exception]={}
    oid_owner:dict[str,str]={}
    for sid,ra,dec,object_ids in targets:
        sid=str(sid);ra=float(ra);dec=float(dec)
        try:
            ids,_=exact_query_ids(object_ids)
            if not ids:continue
            for oid in ids:
                if oid in oid_owner and oid_owner[oid]!=sid:
                    raise ValueError(f'ambiguous OID {oid} across sources')
                oid_owner[oid]=sid
            for name in cone_files(fs,base,ra,dec,radius_arcsec):
                by_file.setdefault(name,[]).append((sid,ids))
        except Exception as exc:
            failed[sid]=exc
    for name in sorted(by_file):
        file_targets=[(sid,ids) for sid,ids in by_file[name] if sid not in failed]
        if not file_targets:continue
        file_oids={oid:sid for sid,ids in file_targets for oid in ids}
        wanted=pa.array([int(oid) for oid in sorted(file_oids,key=int)],type=pa.int64())
        try:
            info=_cached_info(fs,name)
            with fs.open(name,'rb',block_size=1024*1024,cache_type='none') as f:
                pf=pq.ParquetFile(f,pre_buffer=False)
                for rg in range(pf.num_row_groups):
                    oid_col=pf.read_row_group(rg,columns=['objectid'],use_threads=False)['objectid']
                    match=oid_col.filter(pc.is_in(oid_col,value_set=wanted)).to_pylist()
                    if not match:continue
                    if len(match)!=len(set(match)):raise ValueError('duplicate HATS OID in row group')
                    remaining=set(match)
                    for batch in pf.iter_batches(batch_size=1024,row_groups=[rg],columns=COLUMNS,use_threads=False):
                        hit=batch.filter(pc.is_in(batch.column(batch.schema.get_field_index('objectid')),value_set=wanted))
                        for row in hit.to_pylist():
                            oid=exact_id(row['objectid'])
                            sid=file_oids[oid]
                            if oid in results[sid]:raise ValueError(f'duplicate HATS OID {oid}')
                            nested=row['lightcurve']
                            names=('hmjd','mag','magerr','catflags')
                            if not isinstance(nested,dict) or not all(k in nested for k in names) or len({len(nested[k]) for k in names})!=1:
                                raise ValueError(f'HATS nested schema/count mismatch {oid}')
                            row['lightcurve']=[dict(zip(names,v)) for v in zip(*(nested[k] for k in names))]
                            record=checked_record(row,[oid])
                            record['parquet_parent']=dict(path=name,row_group=rg,etag=info.get('ETag'),size=info.get('size'))
                            results[sid][oid]=record;remaining.remove(int(oid))
                        if not remaining:break
                    if remaining:raise ValueError('HATS metadata/lightcurve row group mismatch')
        except Exception as exc:
            for sid,_ in file_targets:failed[sid]=exc
    out={sid:recs for sid,recs in results.items() if sid not in failed}
    return out,failed


def records_from_frame(frame,ids):
    """Check exact IDs, band and nested epoch counts before materialization."""
    result={}
    for _,row in frame.iterrows():
        oid=exact_id(row['objectid'])
        if oid in result:raise ValueError(f'duplicate HATS ID {oid}')
        result[oid]=checked_record(row,ids)
    return result


def checked_record(row,ids):
        oid=exact_id(row['objectid'])
        if oid not in set(ids):raise ValueError(f'foreign HATS ID {oid}')
        lc=row['lightcurve']
        if hasattr(lc,'to_pandas'):lc=lc.to_pandas()
        if hasattr(lc,'to_dict'):lc=lc.to_dict(orient='records')
        if not isinstance(lc,list):raise ValueError(f'unexpected lightcurve for {oid}')
        clean=[]
        for e in lc:
            if not {'hmjd','mag','magerr','catflags'}<=set(e):raise ValueError('HATS LC schema changed')
            clean.append({k:e[k].item() if hasattr(e[k],'item') else e[k] for k in ('hmjd','mag','magerr','catflags')})
        filterid=row['filterid'];nepochs=row['nepochs']
        if (isinstance(filterid,bool) or not isinstance(filterid,Integral)
                or int(filterid) not in BAND_BY_FILTER or isinstance(nepochs,bool)
                or not isinstance(nepochs,Integral) or int(nepochs)!=len(clean)):
            raise ValueError(f'HATS filter/epoch count not reconciled for {oid}')
        return dict(objectid=oid,objra=float(row['objra']),objdec=float(row['objdec']),
                         filterid=int(filterid),nepochs=int(nepochs),lightcurve=clean)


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


def hmjd_to_mjd_array(hmjds,ra,dec):
    """Vectorized Astropy HMJD->UTC MJD conversion, matching scalar hmjd_to_mjd."""
    from astropy import units as u
    from astropy.coordinates import EarthLocation,SkyCoord
    from astropy.time import Time
    import numpy as np
    arr=np.asarray(hmjds,dtype=float)
    pos=SkyCoord(ra=float(ra)*u.deg,dec=float(dec)*u.deg,frame='icrs')
    geocentre=EarthLocation.from_geocentric(0*u.m,0*u.m,0*u.m)
    t=Time(arr+2400000.5,format='jd',scale='utc',location=geocentre)
    correction=t.light_travel_time(pos,kind='heliocentric')
    return (arr-correction.to_value(u.day)).tolist()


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
        if 'filterid' in obj and BAND_BY_FILTER.get(obj['filterid'])!=str(meta['filtercode']):
            raise ValueError(f'HATS light curve/object-table filter mismatch for OID {oid}')
        if 'nepochs' in obj and obj['nepochs']!=len(obj['lightcurve']):
            raise ValueError(f'HATS epoch count mismatch for OID {oid}')
        if not (math.isfinite(obj['objra']) and math.isfinite(obj['objdec'])):raise ValueError('invalid HATS position')
        ora=float(meta.get('ra',meta.get('objra',obj['objra'])));odec=float(meta.get('dec',meta.get('objdec',obj['objdec'])))
        dra=(obj['objra']-ora)*math.cos(math.radians((obj['objdec']+odec)/2))*3600
        ddec=(obj['objdec']-odec)*3600
        if math.hypot(dra,ddec)>2.00005:raise ValueError(f'HATS/TAP position mismatch for OID {oid}')
        lc=obj['lightcurve']
        mjd_vec=None
        if converter is hmjd_to_mjd and lc:
            valid_idx=[];valid_hmjd=[]
            for i,e in enumerate(lc):
                try:
                    hv=float(e['hmjd'])
                    if math.isfinite(hv):valid_idx.append(i);valid_hmjd.append(hv)
                except (ValueError,TypeError,KeyError):
                    pass
            if valid_hmjd:
                mjd_vec={i:(h,m) for i,h,m in zip(valid_idx,valid_hmjd,hmjd_to_mjd_array(valid_hmjd,obj['objra'],obj['objdec']))}
        for i,e in enumerate(lc):
            if mjd_vec is not None and i in mjd_vec:
                hmjd,mjd=mjd_vec[i]
                hjd_text=f'{hmjd+2400000.5:.8f}';mjd_text=f'{mjd:.10f}'
            else:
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

