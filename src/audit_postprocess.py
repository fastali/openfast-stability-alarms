#!/usr/bin/env python3
"""Verify immutable Stage A/B inputs and replay analysis into a new directory."""
import argparse
from collections import Counter
from pathlib import Path
import platform
import numpy as np
import scipy
import matplotlib
from analysis_pipeline import analyze
from experiment import CHANNELS, FS, TMAX, WARM, field_matrix, load, dump, sha


def verify(root, stage):
    def require(ok, context):
        if not ok:
            raise ValueError(f'{stage} verification failed: {context}')
    manifest = load(root/'manifest.json')
    groups = manifest['groups']
    progress = load(root/'progress.json')
    require(groups == field_matrix(stage), 'manifest matrix')
    require((manifest['fs'], manifest['tmax'], manifest['warm']) == (FS, TMAX, WARM), 'cadence')
    expected = sum(len(g['masses']) for g in groups)
    require(progress['state']=='complete' and progress['cases_done']==expected and not progress['errors'], 'completion')
    require({p.name for p in (root/'fields').iterdir()} == {g['id'] for g in groups}, 'field set')
    counts = Counter()
    max_gravity = 0.
    for g in groups:
        field = root/'fields'/g['id']
        done = load(field/'done.json')
        require(done['id']==g['id'] and not (field/'error.txt').exists(), field)
        require({p.name for p in (field/'cases').iterdir()} == {f'm{m:03d}' for m in g['masses']}, field/'cases')
        wind_digest = None
        if g['regime'] != 'steady':
            wind = load(field/'wind'/'wind.json')
            wind_digest = wind['wind_sha256']
            require(all(wind[k]==v for k,v in g.items()), field/'wind/wind.json')
            require(wind_digest==sha(field/'wind'/'wind.bts'), field/'wind/wind.bts')
            counts['wind_sha_verified'] += 1
            if stage=='main' and g['regime'].startswith('matched'):
                require(wind['ustar']==manifest['ustar'][f"{g['speed']}:{g['regime']}"], 'frozen UStar')
        for i, mass in enumerate(g['masses']):
            case = field/'cases'/f'm{mass:03d}'
            meta = load(case/'case.json')
            require(meta==done['cases'][i] and all(meta[k]==v for k,v in g.items()), case)
            require(meta['mass_kg']==mass and meta['wind_sha256']==wind_digest and meta['end_s']==TMAX, case)
            require(meta['physical_sha256']==sha(case/'physical.npz'), case/'physical.npz')
            require('OpenFAST terminated normally' in (case/'openfast.log').read_bytes()[-16000:].decode(errors='replace'), case/'openfast.log')
            with np.load(case/'physical.npz', allow_pickle=False) as a:
                x = a['values']
                require(a['fs']==FS and list(a['channels'])==CHANNELS and x.shape==(TMAX*FS+1,len(CHANNELS)) and np.isfinite(x).all(), case)
                gravity = np.max(np.abs(np.linalg.norm(x[:,:3].astype(float)-x[:,9:12],axis=1)-9.80665))
                require(gravity<.002, case)
                max_gravity = max(max_gravity,float(gravity))
            counts['physical_sha_verified'] += 1
            counts[f"{g['split']}_cases"] += 1
    require(counts['physical_sha_verified']==expected, 'case count')
    return groups, dict(counts, fields=len(groups), max_gravity_norm_error_m_s2=max_gravity,
                        manifest_sha256=sha(root/'manifest.json'), archived_analysis_sha256=manifest.get('analysis_sha'),
                        archived_sim_config_sha256=manifest['config_sha'])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('main',type=Path); p.add_argument('output',type=Path)
    a=p.parse_args(); root=a.main.resolve(); out=a.output.resolve()
    if out.exists() or out.parent!=root:
        p.error('output must be a new, direct child of the main data directory')
    here=Path(__file__).resolve().parent
    pilot=root.parent/'pilot'
    pg, pilot_checks=verify(pilot,'pilot')
    groups, main_checks=verify(root,'main')
    original=load(root/'manifest.json')
    if sha(here/'experiment.py')!=original['config_sha']:
        raise ValueError('simulation/sensor source changed relative to the archived manifest')
    if load(pilot/'pilot_report.json')['ustar']!=original['ustar'] or not load(pilot/'pilot_report.json')['pass']:
        raise ValueError('the pilot gate or its frozen UStar values do not match')
    pilot_seeds={g['seed'] for g in pg}; cal={g['seed'] for g in groups if g['split']=='calibration'}; test={g['seed'] for g in groups if g['split']=='test'}
    if (len(pilot_seeds),len(cal),len(test)) != (1,8,12) or (pilot_seeds&cal or pilot_seeds&test or cal&test):
        raise ValueError('unexpected seed overlap or count')
    out.mkdir()
    dump(out/'provenance.json', dict(main=main_checks,pilot=pilot_checks,
         source_sha256={k:sha(here/k) for k in ('experiment.py','analysis_pipeline.py','audit_postprocess.py')},
         versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__),
         pilot_seeds=sorted(pilot_seeds),calibration_seeds=sorted(cal),test_seeds=sorted(test),
         bootstrap_seed=845193,bootstrap_draws=10000,window_s=60,
         telemetry=dict(rate_hz=1,resolution_rpm=.1,noise_sd_rpm=.05,interpolation='sample-and-hold')))
    print('Verified physical and wind archives:', main_checks, pilot_checks, flush=True)
    analyze(root,groups,out)
    print(f'Processed {len(groups)} groups to {out}',flush=True)


if __name__=='__main__':
    main()
