#!/usr/bin/env python3
"""Make paper figures and reviewer tables from the audited CSVs."""
import argparse
from collections import defaultdict
from csv import DictReader, DictWriter
import gzip
from pathlib import Path
from statistics import mean, stdev
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

COLORS = ['#0072B2','#E69F00','#009E73','#CC79A7','#444444']


def read(p):
    op=gzip.open if p.suffix=='.gz' else open
    with op(p,'rt',newline='') as f: return list(DictReader(f))


def write(p, rows):
    with p.open('w',newline='') as f:
        w=DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def make(data):
    figures=data/'figures'; figures.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    def save(fig, filename):
        fig.savefig(figures/f'{filename}.png',dpi=300,bbox_inches='tight')
        fig.savefig(figures/f'{filename}.pdf',bbox_inches='tight')
        plt.close(fig)
    def error(ax, x, r, color, marker):
        y=100*float(r['estimate']); lo=r['ci_low']; hi=r['ci_high']
        if lo:
            ax.vlines(x,100*float(lo),100*float(hi),color=color,lw=1.25)
        elif r['bound_low']:
            ax.vlines(x,100*float(r['bound_low']),100*float(r['bound_high']),color=color,lw=1.25,linestyle=':')
        ax.plot(x,y,color=color,marker=marker,ms=5,ls='none',mfc=color if lo else 'white')
    wind=read(data/'inflow_statistics.csv'); groups=defaultdict(list)
    for r in wind: groups[r['split'],r['speed'],r['regime']].append(r)
    stats=[]
    features=('hub_mean','hub_ti','case_hub_ti','shear_exp','veer_deg','u_band_variance_0p05_0p5','u_band_coherence_0p05_0p5')
    for (split,speed,reg), rows in sorted(groups.items()):
        d=dict(split=split,speed=speed,regime=reg,seeds=len(rows))
        for k in features:
            v=[float(x[k]) for x in rows]; d.update({k+'_mean':mean(v),k+'_sd':stdev(v),k+'_min':min(v),k+'_max':max(v)})
        stats.append(d)
    write(data/'inflow_summary.csv',stats)
    fig,axes=plt.subplots(1,2,figsize=(7.2,2.9),layout='constrained')
    for ax,col,label in zip(axes,('hub_ti','shear_exp'),('Hub turbulence intensity (%)','Realized power-law exponent')):
        for i,(family, speed) in enumerate((('natural',8),('matched',8),('natural',14),('matched',14))):
            x=np.arange(3)+(i-1.5)*.10; color=COLORS[i]; rows=[groups['test',str(speed),family+'_'+r] for r in 'uns']
            scale=100 if col=='hub_ti' else 1
            for j,field_rows in enumerate(rows):
                y=[scale*float(r[col]) for r in field_rows]
                ax.scatter(np.full(len(y),x[j]),y,s=8,color=color,alpha=.35,linewidths=0)
            ax.plot(x,[scale*mean(float(r[col]) for r in row) for row in rows],marker='o',ms=4,color=color,label=f'{family.capitalize()}, {speed} m/s')
        ax.set_xticks(range(3),('Unstable','Neutral','Stable')); ax.set_ylabel(label); ax.grid(axis='y',alpha=.18)
        if col=='hub_ti': ax.axhline(11,color='.55',ls=':',lw=1)
        else: ax.axhline(.20,color='.55',ls=':',lw=1)
    axes[0].legend(frameon=False,fontsize=7)
    save(fig,'figure1_inflow')

    allrates=read(data/'alarm_rates.csv'); key=('contrast','place','chain','detector','mode','speed','regime','mass_kg')
    rates={tuple(r[k] for k in key):r for r in allrates}
    def row(family,speed,reg,mass,det='rms',chain='mems10',mode='fixed',place='nacelle'):
        return rates[family,place,chain,det,mode,str(speed),reg,str(mass)]
    fig,axes=plt.subplots(2,2,figsize=(7.2,5.0),sharex=True,sharey=True)
    for j,family in enumerate(('natural','matched')):
        for i,v in enumerate((8,14)):
            ax=axes[i,j]; ax.set_title(f'{family.capitalize()} SMOOTH · {v} m/s',loc='left',fontweight='bold')
            for k,(det,m,color,mark) in enumerate((('rms',0,COLORS[0],'o'),('rms',80,COLORS[1],'s'),('one_p_rpm1hz',0,COLORS[2],'o'),('one_p_rpm1hz',80,COLORS[3],'s'))):
                for x,r in enumerate('uns'):
                    error(ax,x+(k-1.5)*.13,row('smooth_'+family,v,family+'_'+r,m,det),color,mark)
            ax.axhline(5,color='.55',ls='--',lw=.8); ax.grid(axis='y',alpha=.18)
            ax.set_xlim(-.38,2.38); ax.set_ylim(-4,104); ax.set_xticks(range(3),('Unstable','Neutral','Stable'))
            if not j: ax.set_ylabel('Window error (%)')
    from matplotlib.lines import Line2D
    handles=[Line2D([],[],color=c,marker=m,ls='none',label=l,ms=5) for c,m,l in zip(COLORS,'osos',('RMS: false alarms','RMS: 80 kg misses','1 Hz RPM 1P: false alarms','1 Hz RPM 1P: 80 kg misses'))]
    fig.legend(handles=handles,ncol=2,loc='lower center',frameon=False,fontsize=8)
    fig.tight_layout(rect=(0,.10,1,1))
    save(fig,'figure2_alarm_transfer')

    fig,axes=plt.subplots(1,2,figsize=(7.2,2.9),sharey=True)
    chains=('high','band40','ideal10','mems10','avg4','avg16'); labels=('40 Hz\nfull','40 Hz\nband','10 Hz\nideal','10 Hz\nMEMS','4\nunits','16\nunits')
    for ax,v in zip(axes,(8,14)):
        ax.set_title(f'{v} m/s · natural neutral',loc='left',fontweight='bold')
        for i,chain in enumerate(chains):
            for j,m in enumerate((0,20,80)):
                error(ax,i+(j-1)*.21,row('smooth_natural',v,'natural_n',m,'one_p_rpm1hz',chain),COLORS[j],'o^s'[j])
        ax.set_xticks(range(len(chains)),labels); ax.set_xlim(-.5,5.5); ax.set_ylim(-4,104); ax.grid(axis='y',alpha=.18)
    axes[0].set_ylabel('Window error (%)')
    fig.legend(handles=[Line2D([],[],color=COLORS[j],marker='o^s'[j],ls='none',label=l) for j,l in enumerate(('False alarms','20 kg misses','80 kg misses'))],ncol=3,loc='lower center',frameon=False,fontsize=8)
    fig.tight_layout(rect=(0,.12,1,1))
    save(fig,'figure3_sensor_chain')

    # Independently paired change for the most relevant hardware/detector comparisons.
    seed=defaultdict(dict)
    for r in read(data/'seed_alarm_counts.csv.gz'):
        seed[tuple(r[k] for k in key)][r['seed']]=int(r['errors'])/int(r['windows'])
    boot=np.random.default_rng(845193).integers(0,12,(10000,12)); pairs=[]
    for family,regimes in (('smooth_natural',('natural_u','natural_n','natural_s')),('smooth_matched',('matched_u','matched_n','matched_s'))):
        for v in (8,14):
            for reg in regimes:
                for m in (0,20,80):
                    for target,baseline in ((('mems10','one_p_rpm1hz'),('mems10','rms')),
                                            (('avg4','one_p_rpm1hz'),('mems10','one_p_rpm1hz')),
                                            (('avg16','one_p_rpm1hz'),('mems10','one_p_rpm1hz'))):
                        args=(family,'nacelle'); end=('fixed',str(v),reg,str(m)); a=seed[args+target+end]; b=seed[args+baseline+end]
                        assert set(a)==set(b) and len(a)==12
                        d=np.array([a[s]-b[s] for s in sorted(a)]); lo,hi=(None,None) if np.all(d==d[0]) else np.quantile(d[boot].mean(axis=1),[.025,.975])
                        pairs.append(dict(contrast=family,speed=v,regime=reg,mass_kg=m,metric='FPR' if not m else 'FNR',variant='/'.join(target),baseline='/'.join(baseline),delta=mean(d),ci_low=lo,ci_high=hi))
    write(data/'paired_method_deltas.csv',pairs)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('data',type=Path); a=p.parse_args(); make(a.data)
