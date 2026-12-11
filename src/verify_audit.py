#!/usr/bin/env python3
"""Check v2 threshold/label/count arithmetic from exported windows (no pipeline imports)."""
import argparse
from collections import defaultdict
from csv import DictReader, DictWriter
import gzip
import json
import math
from pathlib import Path
from statistics import mean
import numpy as np
from scipy import signal
from experiment import SOS, FS, sensor

KEY = ('contrast','place','chain','detector','mode','speed','regime','mass_kg')
WINDOW_KEY = ('field_id','mass_kg','window','place','chain')
CONTRAST = {'smooth_natural':('natural_n', {'natural_n','natural_u','natural_s'}),
            'smooth_matched':('matched_n', {'matched_n','matched_u','matched_s'}),
            'iec_transfer':('iec_n', {'iec_n','natural_n'})}


def read(path):
    op = gzip.open if path.suffix=='.gz' else open
    with op(path,'rt',newline='') as f:
        yield from DictReader(f)


def verify(old,out):
    windows=defaultdict(list); flat={}
    for r in read(out/'window_scores.csv.gz'):
        k=tuple(r[f] for f in WINDOW_KEY)
        assert k not in flat and int(r['start_s'])==80+60*int(r['window'])
        windows[r['place'],r['chain']].append(r); flat[k]=r
    assert len(flat)==82800
    rms_diff=0.; v1_amp_gap=0.; nold=0
    for r in read(old/'window_scores.csv.gz'):
        v2=flat[tuple(r[f] for f in WINDOW_KEY)]; nold+=1
        for col in ('rms','rms_x','rms_y','rms_z'):
            assert bool(r[col])==bool(v2[col])
            if r[col]: rms_diff=max(rms_diff,abs(float(r[col])-float(v2[col])))
        if r['one_p_oracle']: v1_amp_gap=max(v1_amp_gap,abs(float(r['one_p_oracle'])-float(r['one_p_speed'])))
    assert nold==len(flat) and rms_diff<1e-12
    rates={tuple(r[k] for k in KEY):r for r in read(out/'alarm_rates.csv')}
    old_rates={tuple(r[k] for k in KEY):r for r in read(old/'alarm_rates.csv')}
    for k,r in old_rates.items():
        if k[3].startswith('rms'): assert math.isclose(float(r['estimate']),float(rates[k]['estimate']),abs_tol=1e-12)
    v1_oracle_same=[float(r['estimate'])==float(old_rates[k[:3]+('one_p_speed',)+k[4:]]['estimate'])
                    for k,r in old_rates.items() if k[3]=='one_p_oracle']
    by_key=defaultdict(dict)
    for r in read(out/'seed_alarm_counts.csv.gz'):
        k=tuple(r[c] for c in KEY); assert r['seed'] not in by_key[k]; by_key[k][r['seed']]=r
    assert by_key.keys()==rates.keys()
    intended={k for k in rates}; classified=0
    params=json.loads((out/'frozen_thresholds.json').read_text())
    for p in params:
        name,place,chain,f,mode=(p[k] for k in ('contrast','place','chain','feature','mode'))
        baseline, allowed=CONTRAST[name]
        pred=defaultdict(list); cal=defaultdict(list)
        for r in windows[place,chain]:
            if r['regime'] not in allowed: continue
            b=r['speed'] if mode=='by_speed' else '0'; fit=p['params'][b]
            y=float(r[f]); x=float(r['mean_rpm']); alarm=y>fit['threshold']+fit['slope']*(x-fit['rpm_center'])
            if r['split']=='calibration' and r['regime']==baseline:
                assert r['mass_kg']=='0'; cal[b].append((y,x,alarm))
            elif r['split']=='test':
                pred[(r['speed'],r['regime'],r['mass_kg'],r['seed'])].append((int(r['window']),alarm))
        assert len(p['params'])==len(cal)
        for b,points in cal.items():
            ys,xs,flags=zip(*points); x0=mean(xs); fit=p['params'][b]
            slope=0.
            if mode=='rpm':
                assert fit['windows']==len(xs)
                dx=[x-x0 for x in xs]; ss=sum(x*x for x in dx); y0=mean(ys)
                if math.sqrt(ss/len(xs))>.05: slope=sum(x*(y-y0) for x,y in zip(dx,ys))/ss
            ref=sorted(y-slope*(x-x0) for x,y in zip(xs,ys))[math.ceil(.95*(len(xs)-1))]
            assert math.isclose(fit['threshold'],ref,abs_tol=1e-12) and math.isclose(fit['slope'],slope,abs_tol=1e-12)
            assert fit['windows']==len(ys) and fit['exceeds']==sum(flags)
        aggregated=defaultdict(list)
        for (speed,regime,mass,seed),z in pred.items():
            z=sorted(z); assert [i for i,a in z]==list(range(10))
            alarms=[i for i,a in z if a]; errors=len(alarms) if mass=='0' else 10-len(alarms)
            events=sum(i-1 not in alarms for i in alarms); first=(alarms[0]+1)*60 if alarms else None
            k=(name,place,chain,f,mode,speed,regime,mass); r=by_key[k][seed]
            assert (int(r['errors']),int(r['windows']),int(r['alarm_events']),r['first_alarm_s'])==(errors,10,events,str(first or ''))
            aggregated[k].append((errors,events,first)); classified+=10
        for k,values in aggregated.items():
            row=rates[k]; detected=sum(v[2] is not None for v in values); num=sum(v[0] for v in values)
            assert len(values)==12 and int(row['runs_with_alarm'])==detected and int(row['alarm_events'])==sum(v[1] for v in values)
            assert int(row['error_windows'])==num and math.isclose(float(row['estimate']),num/120,abs_tol=1e-12)
            assert (row['detected_runs']==row['censored_runs']=='') if k[-1]=='0' else (int(row['detected_runs'])==detected and int(row['censored_runs'])==12-detected)
            intended.remove(k)
    assert not intended
    checked=0
    for r in read(out/'paired_regime_deltas.csv'):
        k=tuple(r[c] for c in KEY); ref=k[:6]+(r['baseline'],k[-1]); a,b=by_key[k],by_key[ref]
        assert a.keys()==b.keys() and len(a)==12
        assert math.isclose(float(r['delta']),mean((int(a[s]['errors'])-int(b[s]['errors']))/10 for s in a),abs_tol=1e-12)
        checked+=1
    f,h=signal.sosfreqz(SOS,worN=16384,fs=FS)
    bw=float(np.trapz(abs(h)**4,f)); z=sensor(np.zeros((680*FS,3)),871)
    diag=dict(enu_bw_hz=bw, expected_filtered_white_rms_m_s2=.0004*9.80665*math.sqrt(bw),
              v1_max_oracle_speed_score_gap=v1_amp_gap,v1_oracle_speed_cell_estimates_equal=sum(v1_oracle_same),
              v1_oracle_speed_cells=len(v1_oracle_same),v1_v2_max_rms_score_gap=rms_diff,
              checked_windows=len(flat),checked_predicted_labels=classified,checked_rate_cells=len(rates),checked_paired_deltas=checked)
    for chain in ('mems10','avg4','avg16'):
        x=signal.detrend(z[chain][800:6800],axis=0)
        diag[f'zero_input_{chain}_rms_including_drift_m_s2']=float(np.sqrt(np.mean(x*x)))
    with (out/'audit_crosscheck.csv').open('w',newline='') as f:
        w=DictWriter(f,fieldnames=list(diag)); w.writeheader(); w.writerow(diag)
    print(diag)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('original',type=Path); p.add_argument('out',type=Path)
    a=p.parse_args(); verify(a.original,a.out)
