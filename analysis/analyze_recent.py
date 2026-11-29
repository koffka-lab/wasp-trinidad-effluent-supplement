import sys, math, statistics
from collections import defaultdict, Counter
from datetime import date
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from extract_recent import CURRENT,BASE,extract_summary
import numpy as np
import statsmodels.api as sm
from scipy.stats import theilslopes

ELIGIBLE_START=date(2021,1,1); ELIGIBLE_END=date(2025,12,1)

def severity(param,x,limit):
    if param=='pH':
        return math.log(10)*max(0.0,6-x,x-9)/3.0
    if param=='DO':
        return math.log(max(1.0,4.0/max(x,0.1)))
    if not limit or limit[1] is None: return None
    L=float(limit[1])
    return math.log(max(1.0,x/L))

def build_series(fac,rec,limits):
    rec=[r for r in rec if ELIGIBLE_START<=r['date']<=ELIGIBLE_END and r['parameter']!='Flow']
    # station/date/param severity
    sdp={}
    for r in rec:
        s=severity(r['parameter'],r['value'],limits.get(r['parameter']))
        if s is not None: sdp[(r['date'],r['station'],r['parameter'])]=s
    dates=sorted(set(d for d,st,p in sdp))
    params=sorted(set(p for d,st,p in sdp))
    # presence at facility-month: any station
    present=Counter()
    for d in dates:
        ps=set(p for dd,st,p in sdp if dd==d)
        for p in ps: present[p]+=1
    panel=[p for p in params if present[p]/len(dates)>=0.70]
    # station-month ERBI only stable panel; require at least half stable panel measured per station-month
    by_ds=defaultdict(dict)
    for (d,st,p),s in sdp.items():
        if p in panel: by_ds[(d,st)][p]=s
    fac_series=[]
    for d in dates:
        vals=[]
        for (dd,st),ps in by_ds.items():
            if dd==d and len(ps)>=math.ceil(len(panel)/2):
                vals.append(statistics.fmean(ps.values()))
        if vals:
            fac_series.append((d,statistics.median(vals)))
    return panel,fac_series

def hac_fit(series):
    dates=[d for d,y in series]; y=np.array([y for d,y in series],float)
    t=np.array([((d.year*12+d.month)-(dates[0].year*12+dates[0].month))/12 for d in dates],float)
    m=np.array([d.month for d in dates],float)
    X=np.column_stack([np.ones(len(y)),t,np.sin(2*np.pi*m/12),np.cos(2*np.pi*m/12)])
    fit=sm.OLS(y,X).fit(cov_type='HAC',cov_kwds={'maxlags':3,'use_correction':True})
    return {'slope':fit.params[1],'se':fit.bse[1],'p':fit.pvalues[1],'lo':fit.conf_int()[1,0],'hi':fit.conf_int()[1,1],
            'n':len(y),'resid':fit.resid,'t':t,'y':y}

def bh(pvals):
    n=len(pvals); order=sorted(range(n),key=lambda i:pvals[i]); q=[None]*n; prev=1
    for rank_i in range(n-1,-1,-1):
        i=order[rank_i]; rank=rank_i+1; val=min(prev,pvals[i]*n/rank); q[i]=val;prev=val
    return q

if __name__=='__main__':
    rows=[]
    for fac,fn in CURRENT.items():
        rec,lims,_=extract_summary(fac,BASE/fn)
        panel,series=build_series(fac,rec,lims)
        print(fac,'panel',panel,'n',len(series),'range',series[0][0] if series else None,series[-1][0] if series else None)
        if len(series)>=18:
            h=hac_fit(series); ts=theilslopes(h['y'],h['t'],0.95)
            # raw lag1 correlation on y
            ac=np.corrcoef(h['y'][:-1],h['y'][1:])[0,1] if len(h['y'])>2 else np.nan
            rows.append({'facility':fac,'panel':panel,'series':series,**h,'ts_slope':ts.slope,'ac1':ac})
            print('  HAC',h['slope'],h['lo'],h['hi'],'p',h['p'],'TS',ts.slope,'ac1',ac)
    qs=bh([r['p'] for r in rows])
    print('\nFDR')
    for r,q in zip(rows,qs):
        r['q']=q
        print(r['facility'],r['slope'],r['p'],q)
