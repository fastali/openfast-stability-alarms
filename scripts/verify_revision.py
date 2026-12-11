#!/usr/bin/env python3
"""Independent score-only acceptance checks for the manuscript headline counts."""
from collections import defaultdict
from csv import DictReader
import gzip
import json
import math
from pathlib import Path
from statistics import mean
import sys


def verify(archive, revised):
    keys = ('contrast','place','chain','detector','mode','speed','regime','mass_kg')
    families = {'smooth_natural':('natural_n', {'natural_n','natural_u','natural_s'}),
                'smooth_matched':('matched_n', {'matched_n','matched_u','matched_s'}),
                'iec_transfer':('iec_n', {'iec_n','natural_n'})}
    windows=defaultdict(list)
    for r in DictReader(gzip.open(archive/'window_scores.csv.gz','rt')):
        windows[r['place'],r['chain']].append(r)
    assert sum(map(len,windows.values()))==82800
    with (archive/'alarm_rates.csv').open() as f: rates={tuple(r[k] for k in keys):r for r in DictReader(f)}
    with gzip.open(archive/'seed_alarm_counts.csv.gz','rt') as f: by_seed={tuple(r[k] for k in keys)+(r['seed'],):r for r in DictReader(f)}
    seen=set(); n_labels=0; computed={}; flags0={}
    for fit in json.loads((archive/'frozen_thresholds.json').read_text()):
        fam,p,ch,d,policy=(fit[k] for k in ('contrast','place','chain','feature','mode'))
        neutral,allowed=families[fam]
        cal=defaultdict(list); groups=defaultdict(list)
        for r in windows[p,ch]:
            s=(r['speed'],r['regime'],r['mass_kg'],r['seed']); speed,reg,mass,seed=s
            if reg not in allowed: continue
            b=speed if policy=='by_speed' else '0'; q=fit['params'][b]
            y,x=float(r[d]),float(r['mean_rpm'])
            alarm=y>q['threshold']+q['slope']*(x-q['rpm_center'])
            if r['split']=='calibration' and reg==neutral:
                assert mass=='0'; cal[b].append((y,x,alarm))
            elif r['split']=='test': groups[s].append((int(r['window']),alarm))
        for b,blocks in cal.items():
            q=fit['params'][b]; y,x,aa=zip(*blocks); cx=mean(x); cy=mean(y)
            xx=sum((a-cx)**2 for a in x); slope=sum((a-cx)*(v-cy) for a,v in zip(x,y))/xx if policy=='rpm' and (xx/len(x))**.5>.05 else 0.
            rank = math.ceil(.95*(len(x)-1)); cut=sorted(v-slope*(a-cx) for a,v in zip(x,y))[rank]
            assert math.isclose(cut,q['threshold'],abs_tol=1e-12,rel_tol=0) and math.isclose(slope,q['slope'],abs_tol=1e-12,rel_tol=0)
            assert (len(aa),sum(aa))==(q['windows'],q['exceeds'])
        ls=defaultdict(list)
        for (v,reg,m,seed),seq in groups.items():
            seq=sorted(seq); assert [i for i,_ in seq]==list(range(10)); a=[i for i,z in seq if z]; n=len(a)
            changes=sum(i-1 not in a for i in a); delay=60*(a[0]+1) if a else 0; errors=n if m=='0' else 10-n
            k=(fam,p,ch,d,policy,v,reg,m); old=by_seed[(*k,seed)]
            assert (errors,changes,delay)==(int(old['errors']),int(old['alarm_events']),int(old['first_alarm_s'] or '0'))
            ls[k].append((errors,changes,delay)); n_labels+=10
            computed[(*k,seed)]=errors
        for k,rows in ls.items():
            seen.add(k); old=rates[k]
            assert len(rows)==12
            assert [sum(r[0] for r in rows),sum(r[1] for r in rows),sum(r[2]>0 for r in rows)]==[int(old['error_windows']),int(old['alarm_events']),int(old['runs_with_alarm'])]
            assert math.isclose(sum(r[0] for r in rows)/120,float(old['estimate']),abs_tol=1e-14)
    assert seen==set(rates) and len(computed)==len(by_seed)
    deltas=0
    with (archive/'paired_regime_deltas.csv').open() as f:
        for r in DictReader(f):
            k=tuple(r[key] for key in keys); baseline=k[:6]+(r['baseline'],k[-1]);
            assert math.isclose((int(rates[k]['error_windows'])-int(rates[baseline]['error_windows']))/120,float(r['delta']),abs_tol=1e-14)
            deltas+=1
    with (revised/'policy_counts.csv').open() as f: policy={(r['family'],r['score'],r['mode'],r['speed'],r['regime'],r['mass']):r for r in DictReader(f)}
    def nn(score,mode,v,reg,m): return policy['natural',score,mode,str(v),'natural_'+reg,str(m)]
    assert [int(nn('rms','fixed',14,r,0)['errors']) for r in 'ns']==[12,31]
    assert [int(nn('rms',p,8,'s',0)['errors']) for p in ('fixed','by_speed','rpm')]==[0,53,43]
    assert [int(nn('one_p_rpm1hz',p,8,'n',20)['errors']) for p in ('fixed','by_speed')]==[116,78]
    for h,events,detection in [('rms',3,3),('one_p_rpm1hz',17,12)]:
        assert [int(nn(h,'fixed',14,'n',0)[j]) for j in ('any_alarm','episodes')]==[detection,events]
        assert int(nn(h,'fixed',14,'n',80)['any_alarm'])==detection
    assert int(nn('one_p_rpm1hz','fixed',14,'n',80)['first_60'])==12
    with (revised/'roc.csv').open() as f: ro=list(DictReader(f))
    grouped=defaultdict(list)
    for r in windows['nacelle','mems10']:
        if r['split']=='test': grouped[r['regime'],r['speed'],r['mass_kg']].append(r)
    for r in ro:
        name=r['score']; h,f=(grouped[r['regime'],r['speed'],m] for m in ('0',r['mass']))
        def score(row): return (sum(float(row['rms_'+j])**2 for j in 'xyz')/3)**.5 if name=='vector_rms' else float(row[name])
        hv,fv=[score(z) for z in h],[score(z) for z in f]
        auc=sum(1 if s>t else .5 if s==t else 0 for s in fv for t in hv)/(len(h)*len(f))
        assert math.isclose(auc,float(r['auc']),abs_tol=1e-12)
    print(f'{n_labels} archived test labels, {len(rates)} archived rate cells, {deltas} paired contrasts, {len(ro)} independent rank AUC checks; headline counts pass')


if __name__=='__main__': verify(*(Path(x) for x in sys.argv[1:]))
