import csv, gzip, math
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy import signal
from experiment import FS, TMAX, WARM, NC, TOP, MID, ABS, dump, load, sensor, iso


def phys(root,g,m):
    with np.load(root/'fields'/g['id']/'cases'/f'm{m:03d}'/'physical.npz',allow_pickle=False) as a:
        return {k:a['values'][:,i].astype(float) for i,k in enumerate(a['channels'])}


def mat(z, ch): return np.column_stack([z[k] for k in ch])

def demod(x, ph):
    # Fit both quadratures and the nuisance trend jointly: a finite segment need
    # not contain whole cycles, and the four regressors need not be orthogonal.
    w = np.sqrt(signal.windows.hann(len(ph), sym=False))
    design = np.column_stack((np.cos(ph), np.sin(ph), np.ones(len(ph)), np.linspace(-1, 1, len(ph))))
    coef, _, rank, _ = np.linalg.lstsq(design*w[:, None], np.asarray(x)*w[:, None], rcond=None)
    if rank != 4:
        raise ValueError('rank-deficient order fit')
    return coef[0] - 1j*coef[1]


def telemetry_phase(rpm, seed, sigma=.05):
    """Hypothetical 1 Hz instantaneous RPM, 0.1 RPM resolution, sample-and-hold."""
    low = np.asarray(rpm)[::FS]
    low = np.rint((low + np.random.default_rng(seed).normal(0, sigma, len(low)))*10)/10
    omega = np.repeat(low*2*np.pi/(60*FS), FS)[:len(rpm)]
    return np.r_[0., np.cumsum(omega[:-1])], low


def fit_threshold(rows, feature, mode):
    if not rows or any(r['split'] != 'calibration' or r['mass_kg'] != 0 for r in rows):
        raise ValueError('threshold fitting requires only independent healthy calibration windows')
    y = np.array([r[feature] for r in rows]); x = np.array([r['mean_rpm'] for r in rows])
    if not np.isfinite(y).all() or not np.isfinite(x).all():
        raise ValueError('nonfinite calibration score or RPM')
    x0 = x.mean()
    slope = float(np.cov(x,y,ddof=0)[0,1]/x.var()) if mode == 'rpm' and x.std() > .05 else 0.
    threshold = float(np.quantile(y-slope*(x-x0), .95, method='higher'))
    return dict(threshold=threshold, slope=slope, rpm_center=float(x0), windows=len(y),
                exceeds=int(np.sum(y > threshold+slope*(x-x0))))


def run_summary(windows, healthy, expected_windows=(TMAX-WARM)//60):
    ordered = sorted(windows)
    if [w for w,_ in ordered] != list(range(expected_windows)):
        raise ValueError('incomplete or duplicate run windows')
    error = np.array([e for _,e in ordered], dtype=bool)
    alarm = error if healthy else ~error
    starts = alarm & ~np.r_[False, alarm[:-1]]
    at = np.flatnonzero(starts)
    return len(at), int((at[0]+1)*60) if len(at) else None


def boundary_limits(bootstrap_left, x):
    # Only use when the observed rates are unanimously at a boundary. An exact
    # upper bound on P(any exceptional window in a seed) also bounds its mean
    # exceptional-window fraction. Do not call this a two-sided bootstrap CI.
    if not np.all(bootstrap_left == x):
        return None, None
    tail = .05**(1/len(x))
    if np.all(x == 0): return 0., 1-tail
    if np.all(x == 1): return tail, 1.
    return None, None


def pilot(root, groups):
    rows=[]; ustar={}; fs=FS
    for g in groups:
        path=root/'fields'/g['id']; c0,c1=(phys(root,g,m) for m in g['masses']); sl=slice(WARM*fs,TMAX*fs)
        row={k:g[k] for k in ('id','regime','speed','ri')}
        for m,c in zip(g['masses'],(c0,c1)):
            phi=np.deg2rad(c['Azimuth'][sl]); x=mat(c,NC)[sl]; absolute=mat(c,ABS)[sl]
            one=demod(x,phi); oy=demod(absolute,phi); rpm=float(c['RotSpeed'][sl].mean())
            f,p=signal.welch(absolute,fs=fs,nperseg=4800,axis=0)
            def peak(band,axis):
                ids=np.flatnonzero((f>=band[0])&(f<=band[1])); return float(f[ids[np.argmax(p[ids,axis])]])
            row[str(m)]={'rpm_mean':rpm,'expected_1p_hz':rpm/60,'expected_3p_hz':rpm/20,
                'absolute_side_1p_peak_hz':peak((rpm/60-.025,rpm/60+.025),1),
                'absolute_3p_local_peak_hz':peak((rpm/20-.050,rpm/20+.050),0),
                'absolute_tower_band_local_peak_hz':peak((.275,.35),1),
                'specific_side_1p_m_s2_peak':float(abs(one[1])),'absolute_side_1p_m_s2_peak':float(abs(oy[1])),
                'absolute_side_1p_complex': [float(oy[1].real),float(oy[1].imag)]}
        if (path/'wind'/'wind.json').exists():
            w=load(path/'wind'/'wind.json')
            row.update({k:w[k] for k in ('hub_mean','hub_ti','shear_exp','veer_deg','ustar','wind_sha256','wind_payload_sha256')}); vv=np.array(w['component_psd'])[0]; ff=np.array(w['freq']); row['u_psd_0p05_to_0p5']=float(np.trapz(vv[(ff>=.05)&(ff<=.5)],ff[(ff>=.05)&(ff<=.5)]))
            if w['ustar'] is not None: ustar[f"{g['speed']}:{g['regime']}"]=w['ustar']
        rows.append(row)
    repeat_g=next(g for g in groups if g['id'].endswith('_repeat'))
    orig_g=next(g for g in groups if g['id']==repeat_g['id'].removesuffix('_repeat'))
    diff=max(float(np.max(abs(phys(root,repeat_g,m)[k]-phys(root,orig_g,m)[k]))) for m in (0,80) for k in NC+ABS)
    wind_repeat=next(r['wind_payload_sha256'] for r in rows if r['id']==repeat_g['id'])==next(r['wind_payload_sha256'] for r in rows if r['id']==orig_g['id'])
    obs={}
    for row in rows:
        if row['regime']=='steady':
            v0=row['0']; v1=row['80']; a0=v0['absolute_side_1p_m_s2_peak']; a1=v1['absolute_side_1p_m_s2_peak']; delta=float(np.linalg.norm(np.array(v1['absolute_side_1p_complex'])-v0['absolute_side_1p_complex']))
            obs[row['speed']]={'healthy':a0,'faulty':a1,'paired_phasor_delta':delta,'delta_over_omega_squared':delta/(2*np.pi*v1['expected_1p_hz'])**2,'passed':a1>a0+.001 and abs(v1['absolute_side_1p_peak_hz']-v1['expected_1p_hz'])<.014}
    distinct=True; matched=True
    for v in (8,14):
        subset={r['regime']:r for r in rows if r['speed']==v and not r['id'].endswith('_repeat')}; aa=[subset['natural_'+s] for s in 'uns']; mm=[subset['matched_'+s] for s in 'uns'];
        distinct &= (len({round(r['u_psd_0p05_to_0p5'],5) for r in aa})==3 and len({r['wind_sha256'] for r in aa})==3)
        matched &= all(abs(r['hub_ti']-.11)<.005 and abs(r['shear_exp']-.2)<.025 for r in mm)
    s=sensor(np.zeros((FS*180,3)),871); rms=lambda x: float(np.std(x[100:-100],axis=0).mean()); white=s['mems10']-s['ideal10']; noise=rms(signal.detrend(white,axis=0));
    report={'pass':bool(distinct and matched and diff<1e-5 and wind_repeat and all(v['passed'] for v in obs.values())), 'observable_steady':obs,'distinct_stability':bool(distinct),'matched_pass':bool(matched),'repeat_max_abs_diff':diff,'repeat_wind_sha_match':wind_repeat,'mpu_target_white_rms_m_s2':.0004*9.80665*np.sqrt(4),'mpu_example_chain_rms_m_s2_including_drift':noise,'ustar':ustar,'conditions':rows,'generated_utc':iso()}
    dump(root/'pilot_report.json',report)
    if not report['pass']: raise RuntimeError('Pilot gate failed: inspect pilot_report.json')


def rows_for_case(root,g,m):
    z=phys(root,g,m); items={}; angle=np.unwrap(np.deg2rad(z['Azimuth'])); omega=2*np.pi*z['RotSpeed']/60
    phase_sp=np.r_[0,np.cumsum((omega[1:]+omega[:-1])*.5/FS)]
    phase_rpm,_=telemetry_phase(z['RotSpeed'], np.random.SeedSequence([87345,g['seed'],g['speed']]))
    for pi,(place,ch) in enumerate((('nacelle',NC),('tower_top',TOP),('mid_tower',MID))):
        vals=mat(z,ch); versions=sensor(vals, g['seed']+73*pi+1831*g['speed'],multi=(pi==0));
        pair=versions.pop('mems2');
        for chain,a in versions.items():
            fs=FS if chain in ('high','band40') else 10; step=FS//fs; zero=a[WARM*fs].copy()
            for i in range((TMAX-WARM)//60):
                start=WARM+60*i; sl=slice(start*fs,(start+60)*fs); fast=slice(start*FS,(start+60)*FS,step);
                x=a[sl]; pp=angle[fast]; ps=phase_sp[fast]; rms=np.sqrt(np.mean((x-zero)**2,axis=0));
                of=demod(x,pp); os=demod(x,ps)
                features={'rms':float(rms.mean()),'rms_x':rms[0],'rms_y':rms[1],'rms_z':rms[2], 'one_p_oracle':abs(of[1]),'one_p_speed':abs(os[1]), 'one_p_rpm1hz':abs(demod(x,phase_rpm[fast])[1])}
                if chain=='mems10' and place=='nacelle':
                    # Welch-style projected cross-power at speed-referenced 1P across four subsegments.
                    cx=[(demod(w,q)[1]*np.conj(demod(b,q)[1])).real for w,b,q in zip(np.array_split(x,4),np.array_split(pair[sl],4),np.array_split(ps,4))]
                    features['one_p_cross']=math.sqrt(max(0,float(np.mean(cx))))
                items[(place,chain,i)]={**features,'mean_rpm':float(z['RotSpeed'][fast].mean()),'mean_hub_u':float(z['Wind1VelX'][fast].mean())}
    result=[]
    for (place,chain,i),feat in items.items():
        row={'field_id':g['id'],'split':g['split'],'seed':g['seed'],'speed':g['speed'],'regime':g['regime'],'mass_kg':m,'eccentricity_kg_m':63*m,'window':i,'start_s':WARM+60*i,'place':place,'chain':chain,**feat}
        result.append(row)
    return result


def write_csv(p, rows):
    assert rows
    tmp=p.with_name(p.name+'.tmp'); keys=list(dict.fromkeys(k for r in rows for k in r)); op=gzip.open if p.suffix=='.gz' else open
    with op(tmp,'wt',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=keys); wr.writeheader(); wr.writerows(rows)
    tmp.replace(p)


def select_spatial(root, output):
    # Stage A is disjoint from both Stage B calibration and test. Rank by pairwise
    # neutral pilot separation only; this is a development choice, not validation of recall.
    from experiment import field_matrix
    pilot_root=root.parent/'pilot'
    v=[r for g in field_matrix('pilot') if g['regime']=='natural_n' and not g['id'].endswith('_repeat')
       for m in (0,80) for r in rows_for_case(pilot_root,g,m) if r['chain']=='mems10']
    grouped=defaultdict(list); by_window={}
    for r in v:
        by_window[(r['speed'],r['mass_kg'],r['window'],r['place'])]=r
        for f in ('rms','rms_x','rms_y','rms_z'):
            grouped[(r['place'],f,r['speed'],r['mass_kg'])].append(r[f])
    pair='nacelle_plus_tower_top'
    for (w,m,i,place),r in by_window.items():
        if place=='nacelle': grouped[(pair,'rms',w,m)].append(.5*(r['rms']+by_window[(w,m,i,'tower_top')]['rms']))
    def separation(h,f):
        # Rank using P(fault > healthy), with half credit for ties.
        d=np.asarray(f)[:,None]-np.asarray(h)[None,:]
        return float(np.mean(d>0)+.5*np.mean(d==0))
    table=[]
    for place,feature in sorted({(key[0],key[1]) for key in grouped}):
        by_speed={str(w):separation(grouped[(place,feature,w,0)],grouped[(place,feature,w,80)]) for w in (8,14)}
        table.append(dict(place=place,feature=feature,pilot_neutral_auc_by_speed=by_speed,mean_pilot_neutral_auc=float(np.mean(list(by_speed.values())))))
    def best(test): return sorted([row for row in table if test(row)],key=lambda r:(-r['mean_pilot_neutral_auc'],r['place'],r['feature']))[0]
    selection=dict(method='Stage A only; natural neutral; 0 versus 80 kg; rank by mean within-speed AUC; lexicographic ties',
                   best_one_axis=best(lambda r:r['feature']!='rms'), best_one_position=best(lambda r:r['feature']=='rms' and r['place']!=pair),
                   prespecified_two_positions=best(lambda r:r['place']==pair),candidates=table)
    dump(output/'spatial_selection.json',selection)
    return selection


def analyze(root,groups,output=None):
    output=root if output is None else output
    select_spatial(root, output)
    rr=[]; ww=[]
    for g in groups:
        field=root/'fields'/g['id']
        w=load(field/'wind'/'wind.json')
        healthy=load(field/'cases'/'m000'/'case.json')
        f=np.array(w['freq']); band=(f>=.05)&(f<=.5)
        ww.append({**{k:w[k] for k in ('id','split','seed','speed','regime','ri','hub_mean','hub_ti','shear_exp','veer_deg','wind_sha256','ustar')},
                   'case_hub_ti':healthy['wind_achieved_ti'], 'case_hub_mean':healthy['wind_achieved_mean'],
                   'u_band_variance_0p05_0p5':float(np.trapz(np.array(w['component_psd'])[0,band],f[band])),
                   'u_band_coherence_0p05_0p5':float(np.mean(np.array(w['coh_u_hub_to_plus40m'])[band]))})
        for m in g['masses']: rr.extend(rows_for_case(root,g,m))
    at={(r['field_id'],r['mass_kg'],r['window'],r['place'],r['chain']):r for r in rr}
    for r in tuple(rr):
        if r['place']=='nacelle' and r['chain']=='mems10':
            other=at[(r['field_id'],r['mass_kg'],r['window'],'tower_top','mems10')];
            rr.append({**r,'place':'nacelle_plus_tower_top','rms':(r['rms']+other['rms'])/2,'rms_x':None,'rms_y':None,'rms_z':None,'one_p_oracle':None,'one_p_speed':None,'one_p_rpm1hz':None,'one_p_cross':None})
    if len(at) + sum(r['place']=='nacelle_plus_tower_top' for r in rr) != len(rr):
        raise ValueError('duplicate window key')
    write_csv(output/'window_scores.csv.gz',rr); write_csv(output/'inflow_statistics.csv',ww)
    refs={'iec_transfer':'iec_n','smooth_natural':'natural_n','smooth_matched':'matched_n'}
    feats=('rms','rms_x','rms_y','rms_z','one_p_oracle','one_p_speed','one_p_rpm1hz','one_p_cross'); channels={(r['place'],r['chain']) for r in rr}; alarms=[]; params=[]
    for name,ref in refs.items():
        allowed={'natural_u','natural_n','natural_s'} if name=='smooth_natural' else ({'matched_u','matched_n','matched_s'} if name=='smooth_matched' else {'iec_n','natural_n'})
        for place,chain in sorted(channels):
            rs=[r for r in rr if (r['place'],r['chain'])==(place,chain)]
            cal=[r for r in rs if r['split']=='calibration' and r['regime']==ref]; test=[r for r in rs if r['split']=='test' and r['regime'] in allowed]
            if not cal or any(r['mass_kg'] != 0 for r in cal):
                raise ValueError('invalid healthy neutral calibration set')
            for f in feats:
                if cal[0].get(f) is None: continue
                modes = ('fixed','by_speed','rpm') if f=='rms' else (('fixed','by_speed') if f.startswith('one_p') else ('fixed',))
                for mode in modes:
                    fitted={v:fit_threshold([r for r in cal if mode!='by_speed' or r['speed']==v],f,mode) for v in ((8,14) if mode=='by_speed' else (0,))}
                    params.append({'contrast':name,'place':place,'chain':chain,'feature':f,'mode':mode,'params':fitted,'calibration_n':len(cal)})
                    for r in test:
                        fit=fitted[r['speed'] if mode=='by_speed' else 0]
                        if not np.isfinite(r[f]): raise ValueError('nonfinite test score')
                        alarm=int(r[f]>fit['threshold']+fit['slope']*(r['mean_rpm']-fit['rpm_center'])); alarms.append((name,place,chain,f,mode,r['speed'],r['regime'],r['mass_kg'],r['seed'],r['window'],alarm if r['mass_kg']==0 else 1-alarm))
    dump(output/'frozen_thresholds.json',params)
    cells=defaultdict(lambda: defaultdict(list)); runs=defaultdict(list)
    for *a,sd,w,e in alarms: cells[tuple(a)][sd].append(e); runs[(tuple(a),sd)].append((w,e))
    results=[]; contrasts=[]; seed_rows=[]
    expected_seeds=sorted({g['seed'] for g in groups if g['split']=='test'})
    rng=np.random.default_rng(845193); n=len(expected_seeds); same_draw=rng.integers(0,n,(10000,n))
    if n != 12: raise ValueError('expected twelve test seeds')
    def ci(series):
        if np.all(series==series[0]): return [None,None]
        return [float(x) for x in np.quantile(series[same_draw].mean(axis=1),[.025,.975])]
    bases={'smooth_natural':'natural_n','smooth_matched':'matched_n','iec_transfer':'iec_n'}
    keys=('contrast','place','chain','detector','mode','speed','regime','mass_kg')
    for key,by_seed in sorted(cells.items()):
        name,place,chain,f,mode,speed,reg,m=key; seeds=sorted(by_seed)
        if seeds != expected_seeds: raise ValueError(f'incomplete test seed set for {key}')
        x=np.array([np.mean(by_seed[s]) for s in seeds]); lo,hi=ci(x); per_run=[]; events=0
        bound_lo,bound_hi=boundary_limits(x,x)
        item=dict(zip(keys,key),metric='FPR' if m==0 else 'FNR')
        for sd in seeds:
            count,delay=run_summary(runs[(key,sd)], healthy=m==0)
            errors=sum(by_seed[sd]); windows=len(by_seed[sd]); events+=count; per_run.append(delay)
            seed_rows.append({**item,'seed':sd,'errors':errors,'windows':windows,'alarm_events':count,'first_alarm_s':delay})
        det=[d for d in per_run if d is not None]; total=sum(map(len,by_seed.values()))
        item.update(estimate=float(x.mean()),ci_low=lo,ci_high=hi,bound_low=bound_lo,bound_high=bound_hi,
                    seeds=n,windows=total,error_windows=sum(sum(v) for v in by_seed.values()),eligible_hours=total/60,
                    runs_with_alarm=len(det),alarm_events=events)
        if m:
            item.update(detected_runs=len(det),censored_runs=n-len(det),detected_delay_median_s=float(np.median(det)) if det else None)
        else: item['alarms_per_healthy_hour']=events/item['eligible_hours']
        results.append(item)
        if reg!=bases[name]:
            base=key[:6]+(bases[name],m); by_base=cells[base]
            if sorted(by_base)!=seeds: raise ValueError(f'nonpaired seeds for {key}')
            d=x-np.array([np.mean(by_base[s]) for s in seeds]); dl,dh=ci(d)
            contrasts.append({**{k:item[k] for k in (*keys,'metric','seeds')},'baseline':bases[name],'delta':float(d.mean()),'delta_ci_low':dl,'delta_ci_high':dh,'constant_sample_delta':bool(np.all(d==d[0]))})
    write_csv(output/'alarm_rates.csv',results)
    write_csv(output/'paired_regime_deltas.csv',contrasts)
    write_csv(output/'seed_alarm_counts.csv.gz',seed_rows)
