#!/usr/bin/env python3
"""Replay the revision from archived summaries and window scores. Never starts a simulator."""
import argparse
from itertools import product
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

FAMILIES = {'natural': ['u','n','s'], 'matched': ['u','n','s'], 'iec': ['n']}
SCORES = ['rms', 'rms_y', 'vector_rms', 'one_p_rpm1hz']
NAMES = ['Reference RMS', 'Lateral RMS', 'Vector RMS', 'Lateral 1P']
COLORS = ['#444444', '#bb4411', '#8662a5', '#006889']
STYLES = ['--', ':', '-.', '-']
MARKERS = ['o','^','x','s']
B = 10000


def slope(y, x):
    z = x-x.mean()
    return np.dot(z, y-y.mean())/np.dot(z,z) if x.std() > .05 else 0.


def boot_ci(values):
    return np.percentile(values, [2.5,97.5]).tolist()


def roc_blocks(h, f, weights):
    """Tie-correct trapezoidal ROC, clustered resampling; truncate at FPR .05."""
    stack = np.stack([h, f], axis=-1)
    levels = np.unique(stack)[::-1]
    index = {v:i for i,v in enumerate(levels)}
    counts = np.zeros((len(h),len(levels),2), dtype=int)
    for i,j,k in product(range(len(h)),range(h.shape[1]),range(2)):
        counts[i,index[stack[i,j,k]],k] += 1
    tp = np.c_[np.zeros(len(weights)), np.cumsum(weights @ counts[:,:,1], axis=1)]/120
    fp = np.c_[np.zeros(len(weights)), np.cumsum(weights @ counts[:,:,0], axis=1)]/120
    dx = np.diff(fp, axis=1)
    area = np.sum(dx*(tp[:,1:]+tp[:,:-1])/2, axis=1)
    clip = np.maximum(0, np.minimum(fp[:,1:], .05)-fp[:,:-1])
    frac = np.divide(clip, dx, out=np.zeros_like(clip), where=dx>0)
    partial = np.sum(clip*(tp[:,:-1]+frac*(tp[:,1:]-tp[:,:-1])/2),axis=1)/.05
    return area, partial, fp[0], tp[0]


def run(data, out):
    out.mkdir(parents=True, exist_ok=True)
    (out/'figures').mkdir(exist_ok=True)
    s = pd.read_csv(data/'window_scores.csv.gz', float_precision='round_trip')
    s = s[(s.place=='nacelle') & (s.chain=='mems10')].copy()
    s['vector_rms'] = np.sqrt(sum(s[f'rms_{axis}']**2 for axis in 'xyz')/3)
    t,c = s[s.split=='test'],s[s.split=='calibration']
    seeds, cseeds = sorted(t.seed.unique()), sorted(c.seed.unique())
    assert len(seeds)==12 and len(cseeds)==8 and not set(seeds)&set(cseeds)
    assert sorted(c.mass_kg.unique())==[0]
    rng = np.random.default_rng(845193)
    b = rng.integers(0,12,(B,12))
    cb = np.random.default_rng(62731).integers(0,8,(B,8))
    weights = np.vstack([np.ones((1,12),int), (b[:,:,None]==np.arange(12)).sum(1)])

    def mat(df,v,reg,m,col):
        sub=df[(df.speed==v)&(df.regime==reg)&(df.mass_kg==m)].sort_values(['seed','window'])
        n=len(seeds if df is t else cseeds)
        assert sub.shape[0]==n*10 and (sub.window.to_numpy().reshape(n,10)==np.arange(10)).all()
        assert list(sub.seed.iloc[::10]) == (seeds if df is t else cseeds)
        return sub[col].to_numpy().reshape(n,10)

    saved={(r['contrast'],r['feature'],r['mode']):r['params'] for r in json.loads((data/'frozen_thresholds.json').read_text()) if r['place']=='nacelle' and r['chain']=='mems10'}
    rates = pd.read_csv(data/'alarm_rates.csv')
    rates = rates[(rates.place=='nacelle')&(rates.chain=='mems10')].set_index(['contrast','detector','mode','speed','regime','mass_kg'])
    archive_seeds = pd.read_csv(data/'seed_alarm_counts.csv.gz')
    archive_seeds = archive_seeds[(archive_seeds.place=='nacelle')&(archive_seeds.chain=='mems10')].set_index(['contrast','detector','mode','speed','regime','mass_kg','seed'])
    fits, policies, blocks, roc, curves, ads, contrasts, rpms = [],[],[],[],{},[],[],[]
    verify = 0

    for fam, feature in product(FAMILIES,SCORES):
        contrast = 'iec_transfer' if fam=='iec' else 'smooth_'+fam
        reg0 = fam+'_n'
        test_regs = [fam+'_'+r for r in FAMILIES[fam]] + (['natural_n'] if fam=='iec' else [])
        ca = np.stack([mat(c,v,reg0,0,feature) for v in (8,14)])
        cr = np.stack([mat(c,v,reg0,0,'mean_rpm') for v in (8,14)])
        center = cr.mean()
        for mode in (['fixed','by_speed','rpm'] if feature=='rms' else ['fixed','by_speed']):
            sl = slope(ca.ravel(),cr.ravel()) if mode=='rpm' else 0.
            adj = ca - sl*(cr-center)
            for j,v in enumerate((8,14)):
                thresh = np.quantile(adj[j] if mode=='by_speed' else adj, .95, method='higher')
                n_exc = int(np.sum(ca[j]>thresh+sl*(cr[j]-center)))
                fits.append(dict(family=fam,score=feature,mode=mode,speed=v,threshold=thresh,slope=sl,center=center,exceeds=n_exc,cal_windows=80))
                if (contrast,feature,mode) in saved:
                    old=saved[contrast,feature,mode][str(v if mode=='by_speed' else 0)]
                    assert np.isclose(thresh,old['threshold'],rtol=0,atol=1e-12) and np.isclose(sl,old['slope'],rtol=0,atol=1e-12)
                    # Use exact stored parameters after checking the independent refit.
                    thresh, sl, x0 = (old[k] for k in ['threshold','slope','rpm_center'])
                else:
                    x0 = center
                for reg,m in product(test_regs,(0,20,80)):
                    vals = mat(t,v,reg,m,feature)
                    rpm = mat(t,v,reg,m,'mean_rpm')
                    a = vals>thresh+sl*(rpm-x0)
                    errors = (a if m==0 else ~a).sum(1)
                    ev = (a & ~np.c_[np.zeros(12,dtype=bool), a[:,:-1]]).sum(1)
                    first = np.where(a.any(1), (1+np.argmax(a,axis=1))*60, 0)
                    lo,hi = boot_ci(errors[b].mean(1)/10) if errors.sum() not in (0,120) else (None,None)
                    row = dict(family=fam,score=feature,mode=mode,speed=v,regime=reg,mass=m,errors=int(errors.sum()),windows=120,seed_groups=12,
                               rate=errors.sum()/120,lo=lo,hi=hi,any_alarm=int((first>0).sum()),episodes=int(ev.sum()),first_60=int((first==60).sum()))
                    policies.append(row)
                    key = (contrast,feature,mode,v,reg,m)
                    for i,seed in enumerate(seeds):
                        blocks.append(dict(family=fam,score=feature,mode=mode,speed=v,regime=reg,mass=m,seed=seed,errors=int(errors[i]),windows=10,episodes=int(ev[i]),first_s=int(first[i]) or None))
                        if (contrast,feature,mode) in saved:
                            r = archive_seeds.loc[(*key,seed)]
                            assert (r.errors,r.alarm_events,0 if pd.isna(r.first_alarm_s) else r.first_alarm_s)==(errors[i],ev[i],first[i])
                            verify += 10
                    if (contrast,feature,mode) in saved:
                        old = rates.loc[key]
                        assert (old.error_windows,old.runs_with_alarm,old.alarm_events)==(row['errors'],row['any_alarm'],row['episodes'])
        for v,m,reg in product((8,14),(20,80),test_regs if fam=='iec' else test_regs):
            if fam=='iec' and reg!='iec_n':
                continue # AUC for natural-neutral was already evaluated.
            area,pa,fp,tp=roc_blocks(mat(t,v,reg,0,feature),mat(t,v,reg,m,feature),weights)
            al,ah=boot_ci(area[1:]); pl,ph=boot_ci(pa[1:]);
            roc.append(dict(regime=reg,speed=v,mass=m,score=feature,auc=area[0],auc_lo=al,auc_hi=ah,pauc05=pa[0],pauc05_lo=pl,pauc05_hi=ph,seed_groups=12,windows_per_state=120))
            if reg=='natural_n':
                curves[v,m,feature] = fp,tp
                ads.append((v,m,feature,area,pa))
    for v,reg,m in product((8,14),t.regime.unique(),(0,20,80)):
        vals=mat(t,v,reg,m,'mean_rpm').ravel()
        rpms.append(dict(speed=v,regime=reg,mass=m,n=len(vals),min=vals.min(),q05=np.quantile(vals,.05),median=np.median(vals),q95=np.quantile(vals,.95),max=vals.max()))
    for feature in ('rms','one_p_rpm1hz'):
        thresholds, resamples = {}, {}
        for fam in ('natural','matched'):
            cal = np.stack([mat(c,v,fam+'_n',0,feature) for v in (8,14)],axis=1)
            thresholds[fam] = np.quantile(cal,.95,method='higher')
            resamples[fam] = np.quantile(cal[cb].reshape(B,160), .95, axis=1, method='higher')
        for tf in ('family-specific','natural','matched'):
            dv, dvr = {},{}
            for fam in ('natural','matched'):
                fit = fam if tf=='family-specific' else tf
                for reg in ('s','u'):
                    a,n=(mat(t,14,fam+'_'+x,0,feature) for x in (reg,'n'))
                    dv[fam,reg] = (a>thresholds[fit]).mean(1)-(n>thresholds[fit]).mean(1)
                    dvr[fam,reg] = ((a[None,:,:]>resamples[fit][:,None,None]).mean(2)-(n[None,:,:]>resamples[fit][:,None,None]).mean(2))[np.arange(B)[:,None],b].mean(1)
            for name in ('natural','matched','matched_minus_natural'):
                for reg in ('s','u'):
                    d = dv[name,reg] if name!='matched_minus_natural' else dv['matched',reg]-dv['natural',reg]
                    ref = dvr[name,reg] if name!='matched_minus_natural' else dvr['matched',reg]-dvr['natural',reg]
                    lo,hi=boot_ci(d[b].mean(1)); rl,rh=boot_ci(ref)
                    contrasts.append(dict(score=feature,fit=tf,speed=14,family=name,test_minus_neutral=reg,delta=d.mean(),lo=lo,hi=hi,refit_lo=rl,refit_hi=rh,
                        leave_one_min=min((d.sum()-d)/11),leave_one_max=max((d.sum()-d)/11),seed_delta_windows=json.dumps(np.rint(d*10).astype(int).tolist())))
    ds = {(v,m,f):(a,p) for v,m,f,a,p in ads}
    roc_deltas = []
    for v,m,f in product((8,14),(20,80),SCORES[:-1]):
        for metric,i in [('auc',0),('pauc05',1)]:
            d = ds[v,m,'one_p_rpm1hz'][i]-ds[v,m,f][i]; lo,hi=boot_ci(d[1:]); roc_deltas.append(dict(speed=v,mass=m,baseline=f,metric=metric,delta=d[0],lo=lo,hi=hi))
    for file,rows in [('policy_counts',policies),('seed_counts',blocks),('calibration',fits),('roc',roc),('contrasts',contrasts),('rpm',rpms),('roc_deltas',roc_deltas)]:
        pd.DataFrame(rows).to_csv(out/f'{file}.csv',index=False)
    (out/'verification.json').write_text(json.dumps(dict(test_seeds=[int(x) for x in seeds],calibration_seeds=[int(x) for x in cseeds],archived_labels_reconstructed=verify,policy_cells=len(policies),roc_cells=len(roc),seed_rows=len(blocks),bootstrap_draws=B),indent=2)+'\n')
    p = pd.DataFrame(policies)
    pd.DataFrame({f'{v} m/s': t[t.speed==v].mean_rpm.describe(percentiles=[.05,.5,.95]) for v in (8,14)}).to_csv(out/'rpm_speed_summary.csv')
    save_figures(p,curves,seeds,contrasts,data,out)
    print(f'{verify} archived test labels checked, {len(policies)} policy cells, {len(roc)} ROC cells')


def save_figure(fig, name, figures):
    figures.mkdir(parents=True, exist_ok=True)
    for ext in ('png','pdf','svg'):
        fig.savefig(figures/f'{name}.{ext}',bbox_inches='tight',dpi=300)
    plt.close(fig)


def save_inflow_figure(data, figures):
    plt.rcParams.update({'font.size':10,'svg.fonttype':'none','pdf.fonttype':42})
    inf=pd.read_csv(data/'inflow_statistics.csv'); inf=inf[inf.split=='test']
    fig,axes=plt.subplots(1,3,figsize=(7.05,2.05),layout='constrained')
    for ax,(col,label) in zip(axes,[('hub_ti','Hub TI (%)'),('shear_exp','Shear exponent'),('u_band_variance_0p05_0p5','Hub band variance (m²/s²)')]):
        for i,(v,fam) in enumerate(product((8,14),('natural','matched'))):
            vals = [inf[(inf.speed==v)&(inf.regime==fam+'_'+r)].sort_values('seed')[col]*(100 if col=='hub_ti' else 1) for r in 'uns']
            x = np.arange(3)+(i-1.5)*.10
            ax.plot(x,[np.mean(y) for y in vals],STYLES[i],marker=MARKERS[i],color=COLORS[i],label=f'{v} • {fam}',linewidth=1.2,markersize=3.8,zorder=3)
            for x0,y in zip(x,vals): ax.scatter(x0+np.linspace(-.03,.03,len(y)),y,s=5,color=COLORS[i],alpha=.3,zorder=2)
        ax.set(xticks=[0,1,2],xticklabels=['U','N','S'],ylabel=label,xlim=(-.27,2.27)); ax.grid(axis='y',alpha=.18)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='outside lower center',ncol=4,frameon=False,fontsize=8)
    save_figure(fig,'v3_inflow',figures)


def save_figures(p,curves,seeds,contrasts,data,out):
    figures=out/'figures'
    save_inflow_figure(data,figures)
    def save(fig,name):
        save_figure(fig,name,figures)
    fig, axes=plt.subplots(2,4,figsize=(7.02,3.3),layout='constrained',sharex=True,sharey=True)
    for j,(v,fam) in enumerate(product((8,14),('natural','matched'))):
        for i,(m,label) in enumerate([(0,'Healthy FPR (%)'),(80,'80 kg FNR (%)')]):
            ax=axes[i,j]
            for k,f in enumerate(('rms','one_p_rpm1hz')):
                sub=p[(p.speed==v)&(p.family==fam)&(p['mode']=='fixed')&(p.score==f)&(p.mass==m)].set_index('regime')
                x=np.arange(3)+(k-.5)*.13; rows=sub.loc[[fam+'_'+r for r in 'uns']]
                co, mk = COLORS[k*3], MARKERS[k*3]
                ax.plot(x,rows.rate*100,linestyle=STYLES[k*3],linewidth=1,color=co)
                for x0,(_,r) in zip(x,rows.iterrows()):
                    y=r.rate*100
                    if r.errors in (0,120):
                        lim=100*(1-.05**(1/12)); ax.vlines(x0, min(y,100-lim) if y else 0,100 if y else lim,linestyle=':',color=co,alpha=.74)
                        ax.scatter(x0,y,marker=mk,facecolors='white',edgecolors=co,s=22,zorder=4)
                    else:
                        ax.vlines(x0,r.lo*100,r.hi*100,color=co,linewidth=.9); ax.scatter(x0,y,marker=mk,color=co,s=18,zorder=4)
            ax.set(xlim=(-.23,2.23),ylim=(-6,106),xticks=[0,1,2],xticklabels=list('UNS'))
            if j==0: ax.set_ylabel(label)
            if i==0: ax.set_title(f'{v} • {fam}',fontsize=9); ax.axhline(5,color='#999999',linestyle='--',linewidth=.7)
            ax.grid(axis='y',alpha=.18)
    from matplotlib.lines import Line2D
    fig.legend([Line2D([],[],color=COLORS[i],marker=MARKERS[i],linestyle=STYLES[i]) for i in (0,3)],[NAMES[i] for i in (0,3)],loc='outside lower center',ncol=2,frameon=False)
    save(fig,'v3_transfer')
    fig, axes=plt.subplots(1,4,figsize=(7.04,2.12),layout='constrained',sharey=True)
    for ax,(v,m) in zip(axes,product((8,14),(20,80))):
        for i,f in enumerate(SCORES): ax.plot(*curves[v,m,f],STYLES[i],color=COLORS[i],label=NAMES[i],linewidth=1.45)
        ax.set(title=f'{v} m/s • {m} kg',xlim=(0,.15),ylim=(-.025,1.025),xticks=[0,.05,.10,.15]); ax.grid(alpha=.2)
        ax.axvline(.05,color='#999999',linewidth=.7)
    axes[0].set_ylabel('True-positive fraction'); fig.supxlabel('False-positive fraction (descriptive ROC)',fontsize=9)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='outside upper center',ncol=4,frameon=False,fontsize=8)
    save(fig,'v3_roc')
    fig,ax=plt.subplots(figsize=(3.25,1.62),layout='constrained')
    d=next(x for x in contrasts if (x['score'],x['fit'],x['family'],x['test_minus_neutral'])==('rms','family-specific','natural','s'))
    vals=json.loads(d['seed_delta_windows']); xx=np.arange(1,13)
    ax.stem(xx,vals,linefmt='#006889',markerfmt='s',basefmt='#444444'); ax.set(xlabel='Test seed group (ascending ID)',ylabel='Excess alarms\n(out of 10)',xticks=xx,yticks=[0,2,4,6,8],ylim=(-.65,8.9)); ax.grid(axis='y',alpha=.2)
    save(fig,'v3_seed')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__); cli.add_argument('archive',type=Path); cli.add_argument('out',type=Path); a=cli.parse_args(); run(a.archive,a.out)
