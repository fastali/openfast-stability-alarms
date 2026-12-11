#!/usr/bin/env python3
import argparse, concurrent.futures as cf, datetime as dt, fcntl, hashlib, json, os, re, shutil, struct, subprocess, time, traceback
from pathlib import Path
from typing import TypedDict
import numpy as np
from scipy import signal

FS, TMAX, WARM = 40, 680, 80
ROOT = Path('/opt/experiment')
ENGINE = Path('/opt/engine')
NC = ['NcIMUTAg'+s+'s' for s in 'xyz']
TOP = ['YawBrTAg'+s+'p' for s in 'xyz']
MID = ['TwHt1ALg'+s+'t' for s in 'xyz']
ABS = ['NcIMUTA'+s+'s' for s in 'xyz']
CHANNELS = NC+TOP+MID+ABS+['Azimuth','RotSpeed','BldPitch1','Wind1VelX','Wind1VelY','Wind1VelZ']
SPEEDS = (8,14)
MASS = (0,20,80)
REGIMES = {'natural_u':-.05,'natural_n':0.,'natural_s':.05,'iec_n':0.,'matched_u':-.05,'matched_n':0.,'matched_s':.05}
PILOT_SEED = 984217
G = 9.80665
SOS = signal.butter(8,4.0,fs=FS,output='sos')


def iso(): return dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')

def dump(path,obj):
    tmp=path.with_name(path.name+'.tmp'); tmp.write_text(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+'\n'); tmp.replace(path)

def load(path): return json.loads(path.read_text())

def sha(path):
    with path.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

class Field(TypedDict):
    id: str
    split: str
    speed: int
    regime: str
    ri: float | None
    seed: int
    masses: list[int]


def field_matrix(stage: str) -> list[Field]:
    def group(split,speed,reg,seed,masses, suffix='') -> Field:
        return dict(id=f'{split}_v{speed}_{reg}_{seed}{suffix}', split=split, speed=speed, regime=reg, ri=REGIMES.get(reg), seed=seed, masses=list(masses))
    if stage == 'pilot':
        return [group('pilot',v,r,PILOT_SEED,(0,80)) for v in SPEEDS for r in ('steady',*REGIMES)]+[group('pilot',8,'natural_n',PILOT_SEED,(0,80),'_repeat')]
    groups=[group('calibration',v,r,314159+7919*i,(0,)) for i in range(8) for v in SPEEDS for r in ('natural_n','iec_n','matched_n')]
    groups += [group('test',v,r,2718283+7919*i,MASS) for i in range(12) for v in SPEEDS for r in REGIMES]
    # Start with representative mixed, 3-case test groups, then interleave calibration/test.
    rng=np.random.default_rng(48200); rng.shuffle(groups)
    first=[next(g for g in groups if g['split']=='test' and g['speed']==v and g['regime']==r) for v in SPEEDS for r in REGIMES]
    picked={g['id'] for g in first}
    return first+[g for g in groups if g['id'] not in picked]


def edit(text, values):
    lines=text.splitlines()
    for key,value in values.items():
        # Only the first-value field and exact keyword; preserve inline comments.
        pat=re.compile(r'^\s*(?:"[^"]*"|[^\s"]+)\s+'+re.escape(key)+r'(?=\s|$)')
        hits=[i for i,line in enumerate(lines) if pat.match(line)]
        if len(hits)!=1: raise ValueError(f'{key}: found {len(hits)} parameters')
        i=hits[0]; m=pat.match(lines[i]); lines[i]=f'{value!s:<26} {key}'+lines[i][m.end():]
    return '\n'.join(lines)+'\n'


def outlist(text, names):
    lines=text.splitlines()
    start=next(i for i,l in enumerate(lines) if re.match(r'^\s*OutList\s+-',l))
    end=next(i for i in range(start+1,len(lines)) if lines[i].startswith('END'))
    return '\n'.join(lines[:start+1]+[f'"{n}"' for n in names]+lines[end:])+'\n'


def run(cmd,cwd,log,timeout):
    with log.open('wb') as f:
        p=subprocess.run(cmd,cwd=cwd,stdout=f,stderr=subprocess.STDOUT,timeout=timeout)
    suffix=log.read_bytes()[-16000:].decode(errors='replace')
    if p.returncode or re.search(r'abort(?:ed|ing)\b|^\s*FATAL(?:\s+ERROR)?\s*:',suffix,re.I|re.M):
        raise RuntimeError(f'{cmd[0]} exit={p.returncode}; {log}\n{suffix[-1600:]}')
    return suffix


def bts_stats(path):
    with path.open('rb') as f:
        code,nz,ny,ntwr,n,dz,dy,step,hub,zh,z0,*rest=struct.unpack('<h4i12fi',f.read(70))
        slope,offset=np.array(rest[:6]).reshape(3,2).T
        f.read(rest[-1]); pos=f.tell()
    if code not in (7,8) or min(nz,ny)<3 or n*step<TMAX+5 or np.any(slope==0): raise ValueError('invalid wind header')
    if path.stat().st_size!=pos+2*n*3*(ny*nz+ntwr): raise ValueError('wind file size mismatch')
    xx=np.memmap(path,dtype='<i2',mode='r',offset=pos,shape=(n,3*(ny*nz+ntwr)))
    yz=xx[:, :3*nz*ny].reshape(n,nz,ny,3)
    z=np.arange(nz)*dz+z0; h=int(np.argmin(abs(z-zh))); mid=ny//2
    x=(np.asarray(yz[:,h,mid,:],dtype=float)-offset)/slope
    u=x[:,0]; t=np.arange(n)*step
    zx=(np.asarray(yz[:,:,mid,:],dtype=float)-offset)/slope
    m=zx.mean(axis=0); indices=(z>=zh-57)&(z<=zh+57)
    freq,power=signal.welch(x,fs=1/step,nperseg=2048,axis=0)
    _,coh=signal.coherence(u,zx[:,np.argmin(abs(z-(zh+40))),0],fs=1/step,nperseg=2048)
    return {'hub_mean':float(u.mean()),'hub_ti':float(u.std(ddof=1)/u.mean()),'component_sd':x.std(0).tolist(),'profile_z':z.tolist(),'profile_uvw':m.tolist(),
            'shear_exp':float(np.polyfit(np.log(z[indices]/zh),np.log(m[indices,0]),1)[0]),
            'veer_deg':float(np.ptp(np.degrees(np.arctan2(m[indices,1],m[indices,0])))), 'freq':freq.tolist(),
            'component_psd':power.T.tolist(),'coh_u_hub_to_plus40m':coh.tolist(),'n':int(n),'step':float(step),'wind_sha256':sha(path),'wind_payload_sha256':hashlib.sha256(xx).hexdigest()}


def wind_input(g,ustar):
    reg=g['regime']
    params={'RandSeed1':g['seed'],'NumGrid_Z':15,'NumGrid_Y':15,'TimeStep':.05,'AnalysisTime':710,
            'UsableTime':690,'GridHeight':150,'GridWidth':150,'WrADTWR':'True','URef':g['speed'],
            'TurbModel':'"IECKAI"' if reg=='iec_n' else '"SMOOTH"','RICH_NO':g['ri'],'IECturbc':'"B"'}
    if reg!='iec_n': params.update(Z0=.03, ZI=800, Latitude=40)
    if reg.startswith('matched'): params.update(WindProfileType='"PL"',PLExp=.2,UStar=f'{ustar:.8f}')
    return edit((ENGINE/'TurbSim.inp').read_text(),params)


def make_wind(g, folder, tuned=None):
    folder.mkdir(parents=True,exist_ok=True)
    meta=folder/'wind.json'; bts=folder/'wind.bts'
    if meta.exists():
        result=load(meta)
        if result['wind_sha256']!=sha(bts): raise ValueError(f'wind cache SHA mismatch: {bts}')
        return result
    key=f"{g['speed']}:{g['regime']}"; matched=g['regime'].startswith('matched')
    start=time.monotonic()
    def simulate(us):
        if bts.exists(): bts.unlink()
        (folder/'wind.inp').write_text(wind_input(g,us)); run(['turbsim','wind.inp'],folder,folder/'turbsim.log',450)
        return bts_stats(bts)
    ustar=(tuned or {}).get(key,.32)
    result=simulate(ustar)
    if matched and tuned is None:
        # Wind-only pilot seed. For SMOOTH left fixed Ri/profile, longitudinal amplitudes scale with UStar.
        for j in range(2):
            ustar *= .11/result['hub_ti']; result=simulate(ustar)
            if abs(result['hub_ti']-.11)<.002: break
    result.update(g, wind_wall_s=time.monotonic()-start, ustar=ustar if matched else None)
    dump(meta,result); return result


def parse_outb(path):
    with path.open('rb') as f:
        def get(fmt): return struct.unpack('<'+fmt,f.read(struct.calcsize('<'+fmt)))
        file_id,=get('h')
        if file_id!=3: raise ValueError(f'Expected OpenFAST file ID 3, got {file_id}')
        n,rows=get('ii'); start,step=get('dd'); l,=get('i'); f.read(l)
        names=[f.read(10).decode().strip() for _ in range(n+1)]
        units=[f.read(10).decode().strip() for _ in range(n+1)]
        vals=np.fromfile(f,dtype='<f8')
    if len(vals)!=rows*n: raise ValueError('OpenFAST output size mismatch')
    if len(set(names))!=len(names): raise ValueError(f'Duplicate channels: {names}')
    result={'Time':start+np.arange(rows)*step}
    result.update(zip(names[1:],vals.reshape(rows,n).T)); return result,dict(zip(names,units))


def validate_case(out,units,speed):
    t=out['Time']; a=np.column_stack([out[k] for k in CHANNELS])
    if len(t)!=TMAX*FS+1 or t[0]!=0 or not np.allclose(np.diff(t),1/FS,rtol=0,atol=1e-9): raise ValueError('wrong output duration or cadence')
    if not np.isfinite(a).all() or any('m/s^2' not in units[k] for k in NC+TOP+MID+ABS): raise ValueError('non-finite or wrong acceleration units')
    sl=(t>=WARM)&(t<TMAX); rpm=out['RotSpeed'][sl]; f=abs(a[:, :9]); gdiff=np.linalg.norm(a[:, :3]-a[:,9:12],axis=1)
    if not np.allclose(gdiff,G,atol=.002) or f.max()>2*G or not (6<rpm.mean()<14 and rpm.max()<16 and rpm.min()>3):
        raise ValueError(f'nonphysical result: |a|={f.max()}, RPM={rpm.min(),rpm.max()}, gravity={gdiff.min(),gdiff.max()}')
    if np.min(a[sl,:9].std(0)) < 1e-8: raise ValueError('constant sensor channel')
    if abs(out['Wind1VelX'][sl].mean()-speed)>2.0: raise ValueError('mean hub speed out of range')
    return a,{'rpm_mean':float(rpm.mean()),'rpm_min':float(rpm.min()),'rpm_max':float(rpm.max()),'n_samples':len(t),'end_s':float(t[-1]),'gravity_vector_norm_max_err':float(np.max(abs(gdiff-G))), 'wind_achieved_mean':float(out['Wind1VelX'][sl].mean()),'wind_achieved_ti':float(out['Wind1VelX'][sl].std(ddof=1)/out['Wind1VelX'][sl].mean())}


def sensor(a,seed,multi=True):
    # OpenFAST with-g channels already calculate local a-g. No added gravity.
    ideal=signal.sosfiltfilt(SOS,a,axis=0)
    rng=np.random.default_rng(seed)
    # Typical white one-sided density, independent electronics; slow common mounting/thermal nuisance.
    t=np.arange(len(a))/FS; lsb=G/16384; std=.0004*G*np.sqrt(FS/2)
    shared=.004*np.sin(2*np.pi*t[:,None]/300+rng.uniform(0,2*np.pi,(1,3)))
    ns=16 if multi else 2
    units=[]
    for _ in range(ns):
        noisy=a+shared+rng.normal(0,.012,(1,3))+rng.normal(0,std,a.shape)
        filtered=signal.sosfiltfilt(SOS,noisy,axis=0)[::4]
        units.append(np.rint(np.clip(filtered,-2*G,2*G-lsb)/lsb)*lsb)
    ans={'high':a,'band40':ideal,'ideal10':ideal[::4],'mems10':units[0],'mems2':units[1]}
    if multi: ans.update(avg4=np.mean(units[:4],axis=0),avg16=np.mean(units,axis=0))
    return ans


def write_deck(folder,g,mass):
    model=ROOT/'model'; case=model/'5MW_Land_DLL_WTurb'; base=Path('/opt/experiment/model/5MW_Baseline')
    fst=next(case.glob('*.fst')); ed=next(case.glob('*_ElastoDyn.dat')); sv=next(case.glob('*_ServoDyn.dat')); aero=next(case.glob('*_AeroDyn.dat')); tw=next(case.glob('*_ElastoDyn_Tower.dat'))
    (folder/'case.fst').write_text(edit(fst.read_text(),{'Echo':'False','TMax':TMAX,'DT_Out':1/FS,'SttsTime':60,'EDFile':'"ed.dat"','InflowFile':'"ifw.dat"','AeroFile':'"aero.dat"','ServoFile':'"servo.dat"'}))
    rpm,pitch=(9.1,0) if g['speed']==8 else (12.1,8.0)
    updates={'TipMass(1)':mass,'RotSpeed':rpm, 'NTwGages':1,'TwrGagNd':10, 'TwrFile':f'"{tw}"',**{f'BlPitch({i})':pitch for i in range(1,4)},**{f'BldFile({i})':f'"{base}/NRELOffshrBsline5MW_Blade.dat"' for i in range(1,4)}}
    # TwrGagNd has an upstream multi-value list; replace its whole field.
    edtext=re.sub(r'^\s*[\d, ]+\s+(?=TwrGagNd\s)', '          10   ',ed.read_text(),flags=re.M)
    (folder/'ed.dat').write_text(outlist(edit(edtext,updates), NC+TOP+MID+ABS+['Azimuth','RotSpeed','BldPitch1']))
    (folder/'aero.dat').write_text(outlist(aero.read_text().replace('../5MW_Baseline/',f'{base}/'),[]))
    (folder/'servo.dat').write_text(outlist(edit(sv.read_text(),{'DLL_FileName':'"/opt/engine/DISCON.so"'}),[]))
    ifw=next(base.glob('*InflowWind*12mps*')); steady=g['regime']=='steady'
    (folder/'ifw.dat').write_text(edit(ifw.read_text(),{'FileName_BTS':'"../../wind/wind.bts"','WindType':1 if steady else 3,'HWindSpeed':g['speed'],'RefHt':90,'PLExp':0.0}))


def one_case(g,field,mass,wind):
    folder=field/'cases'/f'm{mass:03d}'; folder.mkdir(parents=True,exist_ok=True); met=folder/'case.json'; data=folder/'physical.npz'; raw=folder/'case.outb'
    if met.exists():
        check=load(met)
        if check['physical_sha256']!=sha(data): raise ValueError('physical cache SHA mismatch')
        return check
    if raw.exists(): raw.unlink()
    start=time.monotonic(); write_deck(folder,g,mass)
    text=run(['openfast','case.fst'],folder,folder/'openfast.log',600)
    if 'OpenFAST terminated normally' not in text: raise ValueError('missing normal OpenFAST termination marker')
    out,units=parse_outb(raw); a,meta=validate_case(out,units,g['speed'])
    data_tmp=folder/'physical.tmp.npz'; np.savez_compressed(data_tmp, values=a.astype(np.float32), channels=CHANNELS, fs=FS); data_tmp.replace(data)
    meta.update(g,mass_kg=mass,eccentricity_kg_m=mass*63,openfast_wall_s=time.monotonic()-start,physical_bytes=data.stat().st_size,physical_sha256=sha(data),wind_sha256=wind.get('wind_sha256'),ended=iso(),warnings=re.findall(r'[^\r\n]*warning[^\r\n]*',text,re.I)[-8:])
    dump(met,meta); raw.unlink(); return meta


def field_worker(args):
    g,root,tuned=args; start=time.monotonic(); folder=root/'fields'/g['id']; folder.mkdir(parents=True,exist_ok=True)
    (folder/'error.txt').unlink(missing_ok=True)
    meta=folder/'done.json'
    try:
        if meta.exists(): return load(meta)
        wind={} if g['regime']=='steady' else make_wind(g,folder/'wind',tuned)
        cases=[one_case(g,folder,m,wind) for m in g['masses']]
        meta_obj={'id':g['id'],'cases':cases,'wind_wall_s':wind.get('wind_wall_s',0),'field_wall_s':time.monotonic()-start}
        dump(meta,meta_obj); return meta_obj
    except Exception:
        (folder/'error.txt').write_text(traceback.format_exc()); raise


def budget(root):
    free=shutil.disk_usage(root).free; total=sum(s.stat().st_size for s in root.rglob('*') if s.is_file())
    if free < 100*10**9 or total>150*10**9: raise RuntimeError(f'Disk guard: free={free}, covered={total}')
    return total,free


def go(root,stage,workers):
    import functools
    root.mkdir(parents=True,exist_ok=True)
    lock=(root/'.lock').open('w'); fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    groups=field_matrix(stage); tuned=None
    if stage=='main':
        proof=load(root.parent/'pilot'/'pilot_report.json')
        if not proof['pass']: raise RuntimeError('Stage A not passed')
        tuned=proof['ustar']
    start=time.monotonic(); started=iso(); total=sum(len(g['masses']) for g in groups)
    manifest=dict(stage=stage,groups=groups,ustar=tuned,config_sha=sha(Path(__file__)),analysis_sha=sha(ROOT/'analysis_pipeline.py'),bins=(ENGINE/'binaries.sha256').read_text().splitlines(),model_hashes=(ROOT/'model.sha256').read_text().splitlines(),release='v4.2.1',r_test='6fda1b18fe6d720fdd47c6b18823b3a755cd004c',workers=workers,fs=FS,tmax=TMAX,warm=WARM)
    man=root/'manifest.json'; progress=root/'progress.json'
    if man.exists() and load(man)!=manifest: raise RuntimeError('Manifest does not match existing output directory')
    dump(man,manifest)
    done=[]; fail=[]
    def checkpoint(state):
        used,free=budget(root.parent)
        stats=[c for g in done for c in g['cases']]; n=len(stats); output=dict(state=state,updated_utc=iso(),started_utc=started,elapsed_s=time.monotonic()-start,workers=workers,cases_done=n,cases_total=total,fields_done=len(done),fields_total=len(groups),errors=fail,used_bytes=used,ssd_free_bytes=free)
        if n:
            of=float(np.mean([c['openfast_wall_s'] for c in stats])); overall=float(sum(g['field_wall_s'] for g in done)/n)
            output.update(mean_openfast_case_s=of,mean_effective_case_s=overall,min_openfast_case_s=min(c['openfast_wall_s'] for c in stats),max_openfast_case_s=max(c['openfast_wall_s'] for c in stats),eta_remaining_s=(total-n)*overall/workers)
        dump(progress,output); print(json.dumps(output),flush=True)
    checkpoint('running')
    pending=iter((g,root,tuned) for g in groups)
    with cf.ProcessPoolExecutor(max_workers=workers) as pool:
        active={}
        def enqueue():
            try: a=next(pending)
            except StopIteration: return
            active[pool.submit(field_worker,a)]=a[0]['id']
        for _ in range(workers): enqueue()
        while active:
            ready,_=cf.wait(active,return_when=cf.FIRST_COMPLETED)
            for fut in ready:
                ident=active.pop(fut)
                try: done.append(fut.result())
                except Exception as e: fail.append({'id':ident,'error':str(e)[-2000:]})
            checkpoint('running' if not fail else 'draining_after_error')
            if not fail:
                for _ in ready: enqueue()
    checkpoint('simulation_complete' if not fail else 'failed')
    if fail or len(done)!=len(groups): raise RuntimeError('Incomplete run: inspect progress.json and field error.txt')
    import analysis_pipeline as post
    if stage=='pilot': post.pilot(root,groups)
    else: post.analyze(root,groups)
    checkpoint('complete')


if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('stage',choices=['pilot','main']);p.add_argument('--root',type=Path,required=True);p.add_argument('--workers',type=int,default=12); a=p.parse_args();go(a.root,a.stage,a.workers)
