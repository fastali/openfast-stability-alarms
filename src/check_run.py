#!/usr/bin/env python3
"""Summarize actual checkpoint timings without waiting for a whole wind group."""
import datetime as dt
import json, statistics, sys
from collections import defaultdict
from pathlib import Path
from zoneinfo import ZoneInfo


def load(p): return json.loads(p.read_text())


def measure(root):
    progress=load(root/'progress.json'); manifest=load(root/'manifest.json')
    cases={ (d['id'],d['mass_kg']):d for d in map(load,root.glob('fields/*/cases/*/case.json')) }
    winds={d['id']:d for d in map(load,root.glob('fields/*/wind/wind.json'))}
    sims=defaultdict(list); ws=defaultdict(list)
    def stratum(g): return (g['speed'],g['regime'])
    for d in cases.values(): sims[stratum(d)].append(d['openfast_wall_s'])
    for d in winds.values(): ws[stratum(d)].append(d['wind_wall_s'])
    errs={str(p.parent.name):p.read_text()[-900:] for p in root.glob('fields/*/error.txt')}
    a=list(d['openfast_wall_s'] for d in cases.values()); b=list(d['wind_wall_s'] for d in winds.values())
    now=dt.datetime.now(dt.timezone.utc)
    result={**progress,'observed_cases':len(a),'observed_winds':len(b),'case_strata_seen':len(sims),'errors_on_disk':errs,'observed_utc':now.isoformat()}
    if a:
        result.update(case_seconds_min=min(a),case_seconds_mean=statistics.mean(a),case_seconds_max=max(a))
    if a and b and manifest['stage']=='main':
        total=manifest['groups']; mu_a=statistics.mean(a); mu_w=statistics.mean(b)
        # Pending tasks have no measured completion yet; treating any in-flight work
        # as outstanding slightly overestimates the time left in first-wave checks.
        sim_remaining=sum(sum((g['id'],m) not in cases for m in g['masses'])*statistics.mean(sims.get(stratum(g),[mu_a])) for g in total)
        wind_remaining=sum(statistics.mean(ws.get(stratum(g),[mu_w])) for g in total if g['id'] not in winds)
        expected=sum(len(g['masses'])*statistics.mean(sims.get(stratum(g),[mu_a]))+statistics.mean(ws.get(stratum(g),[mu_w])) for g in total)
        workers=manifest['workers']; eta=(sim_remaining+wind_remaining)/workers; end=now+dt.timedelta(seconds=eta)
        post_s=360 # display as separate allowance, not measured unless replaced by pilot profiling
        result.update(wind_seconds_mean=mu_w,expected_cases_per_hour=progress['cases_total']*workers*3600/expected,
                      simulator_hours_remaining=eta/3600,estimated_finish_utc=end.isoformat(),estimated_finish_istanbul=end.astimezone(ZoneInfo('Europe/Istanbul')).isoformat(),
                      finish_utc_plus_postprocess_allowance=(end+dt.timedelta(seconds=post_s)).isoformat(),finish_istanbul_plus_postprocess_allowance=(end+dt.timedelta(seconds=post_s)).astimezone(ZoneInfo('Europe/Istanbul')).isoformat(),
                      allowance_for_postprocess_s=post_s,expected_data_GB=(statistics.mean(d['physical_bytes'] for d in cases.values())*progress['cases_total']+20e6*len(total))/1e9)
    return result

if __name__=='__main__': print(json.dumps(measure(Path(sys.argv[1])),indent=2))
