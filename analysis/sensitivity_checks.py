#!/usr/bin/env python3
from __future__ import annotations
import csv, math
from collections import defaultdict
from datetime import date, datetime
from pathlib import Path
from typing import Sequence

import numpy as np
import statsmodels.api as sm
from scipy.stats import norm
from statsmodels.gam.api import GLMGam
from statsmodels.gam.smooth_basis import GenericSmoothers, UnivariateBSplines, UnivariateCubicCyclicSplines

ROOT = Path(__file__).resolve().parents[1]
DER = ROOT / 'derived'
FIG = ROOT / 'manuscript' / 'figures'
FIG.mkdir(parents=True, exist_ok=True)


def bh(pvals: Sequence[float]) -> list[float]:
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [1.0] * n
    prev = 1.0
    for pos in range(n - 1, -1, -1):
        i = order[pos]
        rank = pos + 1
        val = min(prev, pvals[i] * n / rank)
        q[i] = val
        prev = val
    return q


def month_time(d: date, origin: date) -> float:
    return ((d.year * 12 + d.month) - (origin.year * 12 + origin.month)) / 12.0


def read_series() -> dict[str, list[tuple[date, float]]]:
    by = defaultdict(list)
    with (DER / 'erbi_facility_month_series.csv').open(newline='', encoding='utf-8') as f:
        for r in csv.DictReader(f):
            d = datetime.strptime(r['date'], '%Y-%m-%d').date()
            by[r['facility']].append((d, float(r['erbi'])))
    return {k: sorted(v) for k, v in by.items()}


def hac(series: Sequence[tuple[date, float]], lag: int) -> dict:
    dates = [d for d, _ in series]
    y = np.asarray([v for _, v in series], float)
    t = np.asarray([month_time(d, dates[0]) for d in dates], float)
    m = np.asarray([d.month for d in dates], float)
    X = np.column_stack([np.ones(len(y)), t, np.sin(2*np.pi*m/12), np.cos(2*np.pi*m/12)])
    fit = sm.OLS(y, X).fit(cov_type='HAC', cov_kwds={'maxlags': lag, 'use_correction': True})
    ci = fit.conf_int()[1]
    return {'slope': float(fit.params[1]), 'lo': float(ci[0]), 'hi': float(ci[1]), 'p': float(fit.pvalues[1])}


def make_smoother(t: np.ndarray, month: np.ndarray, time_df: int):
    time_s = UnivariateBSplines(t, df=time_df, degree=3, include_intercept=False,
                                constraints='center', variable_name='time')
    month_s = UnivariateCubicCyclicSplines(month, df=4, constraints='center', variable_name='month')
    return GenericSmoothers(np.column_stack([t, month]), [time_s, month_s])


def fit_gam(series: Sequence[tuple[date, float]], time_df: int = 4) -> dict:
    vals = sorted(series)
    dates = [d for d, _ in vals]
    y = np.asarray([v for _, v in vals], float)
    t = np.asarray([month_time(d, dates[0]) for d in dates], float)
    month = np.asarray([d.month for d in dates], float)
    smoother = make_smoother(t, month, time_df)
    grid = [0.0, 0.001, 0.01, 0.1, 1.0, 10.0, 100.0]
    candidates = []
    for at in grid:
        for am in grid:
            try:
                model = GLMGam(y, exog=np.ones((len(y), 1)), smoother=smoother,
                               alpha=[at, am], family=sm.families.Gaussian())
                res = model.fit(cov_type='HAC', cov_kwds={'maxlags': 3, 'use_correction': True}, maxiter=1000)
                k_eff = float(np.sum(res.edf))
                aic = float(res.aic)
                den = len(y) - k_eff - 1
                aicc = aic + 2*k_eff*(k_eff+1)/den if den > 0 else math.inf
                if np.isfinite(aicc):
                    candidates.append((aicc, at, am, res, k_eff, smoother, t, month, y, dates))
            except Exception:
                pass
    if not candidates:
        raise RuntimeError('No GAM converged')
    aicc, at, am, res, edf, smoother, t, month, y, dates = min(candidates, key=lambda x: x[0])
    design_by_time = []
    for tt in t:
        new_x = np.column_stack([np.full(12, tt), np.arange(1,13,dtype=float)])
        basis = smoother.transform(new_x)
        design_by_time.append(np.concatenate([[1.0], np.mean(basis, axis=0)]))
    design_by_time = np.asarray(design_by_time)
    window = 6 if len(y) < 24 else 12
    contrast = np.mean(design_by_time[-window:], axis=0) - np.mean(design_by_time[:window], axis=0)
    span = float(np.mean(t[-window:]) - np.mean(t[:window]))
    beta = np.asarray(res.params, float)
    cov = np.asarray(res.cov_params(), float)
    diff = float(contrast @ beta)
    sed = float(np.sqrt(max(0.0, contrast @ cov @ contrast)))
    annual = diff/span if span > 0 else math.nan
    se = sed/span if span > 0 else math.nan
    z = annual/se if se > 0 else 0.0
    p = float(2*norm.sf(abs(z)))
    nt = int(smoother.smoothers[0].dim_basis)
    R = np.zeros((nt, len(beta)))
    R[:,1:1+nt] = np.eye(nt)
    joint_p = float(res.wald_test(R, scalar=True).pvalue)
    return {'annual': annual, 'se': se, 'lo': annual-1.96*se, 'hi': annual+1.96*se,
            'p': p, 'joint_p': joint_p, 'aicc': aicc, 'alpha_time': at, 'alpha_month': am,
            'edf': edf, 'res': res, 'smoother': smoother, 't': t, 'month': month, 'y': y,
            'dates': dates, 'time_df': time_df}


def cls(effect: float, q: float) -> str:
    if q < 0.05:
        return 'decline' if effect < 0 else 'increase'
    return 'no supported trend'


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader(); w.writerows(rows)


def design_season_avg(gam: dict, grid_t: np.ndarray) -> np.ndarray:
    smoother = gam['smoother']
    out=[]
    for tt in grid_t:
        new_x=np.column_stack([np.full(12,tt),np.arange(1,13,dtype=float)])
        basis=smoother.transform(new_x)
        out.append(np.concatenate([[1.0],np.mean(basis,axis=0)]))
    return np.asarray(out)


def safe_mvnorm(beta: np.ndarray, cov: np.ndarray, draws: int, seed: int=20260620) -> np.ndarray:
    cov=(cov+cov.T)/2
    vals, vecs=np.linalg.eigh(cov)
    vals=np.clip(vals,0,None)
    L=vecs @ np.diag(np.sqrt(vals))
    rng=np.random.default_rng(seed)
    z=rng.normal(size=(draws,len(beta)))
    return beta + z @ L.T


def make_drinks_figures(gam: dict):
    import matplotlib.pyplot as plt
    dates=gam['dates']; t=gam['t']; y=gam['y']
    grid_t=np.linspace(float(t.min()),float(t.max()),180)
    D=design_season_avg(gam,grid_t)
    beta=np.asarray(gam['res'].params,float); cov=np.asarray(gam['res'].cov_params(),float)
    fit=D@beta
    se=np.sqrt(np.maximum(0,np.einsum('ij,jk,ik->i',D,cov,D)))
    draws=safe_mvnorm(beta,cov,8000)
    pred_draws=draws@D.T
    zstd=(pred_draws-fit)/np.where(se>1e-12,se,1.0)
    crit=float(np.quantile(np.max(np.abs(zstd),axis=1),0.95))
    lo=fit-crit*se; hi=fit+crit*se
    origin=dates[0]
    def dfrom(tt):
        months=int(round(tt*12)); yr=origin.year+(origin.month-1+months)//12; mo=(origin.month-1+months)%12+1
        return date(yr,mo,1)
    grid_dates=[dfrom(tt) for tt in grid_t]
    fig,ax=plt.subplots(figsize=(9.2,5.1))
    ax.scatter(dates,y,s=24,label='Observed facility-month ERBI')
    ax.plot(grid_dates,fit,linewidth=2,label='Season-averaged penalised GAM')
    ax.fill_between(grid_dates,lo,hi,alpha=0.2,label='Simultaneous 95% band')
    ax.set_xlabel('Month'); ax.set_ylabel('ERBI')
    ax.set_title('Drinks facility: fitted temporal shape')
    ax.legend(frameon=False); fig.tight_layout()
    fig.savefig(FIG/'figureS1_drinks_gam.pdf',bbox_inches='tight')
    fig.savefig(FIG/'figureS1_drinks_gam.png',dpi=300,bbox_inches='tight')
    plt.close(fig)

    # central finite-difference derivative per year; keep evaluation inside spline knots.
    h=1/120.0
    grid_td=np.linspace(float(t.min())+h,float(t.max())-h,176)
    grid_dates_d=[dfrom(tt) for tt in grid_td]
    Dp=design_season_avg(gam,grid_td+h); Dm=design_season_avg(gam,grid_td-h)
    G=(Dp-Dm)/(2*h)
    der=G@beta
    se_d=np.sqrt(np.maximum(0,np.einsum('ij,jk,ik->i',G,cov,G)))
    der_draws=draws@G.T
    zstd=(der_draws-der)/np.where(se_d>1e-12,se_d,1.0)
    crit_d=float(np.quantile(np.max(np.abs(zstd),axis=1),0.95))
    dlo=der-crit_d*se_d; dhi=der+crit_d*se_d
    fig,ax=plt.subplots(figsize=(9.2,5.1))
    ax.axhline(0,linewidth=1,linestyle='--')
    ax.plot(grid_dates_d,der,linewidth=2,label='Derivative of season-averaged fit')
    ax.fill_between(grid_dates_d,dlo,dhi,alpha=0.2,label='Simultaneous 95% band')
    ax.set_xlabel('Month'); ax.set_ylabel('Change in ERBI per year')
    ax.set_title('Drinks facility: derivative of fitted temporal shape')
    ax.legend(frameon=False); fig.tight_layout()
    fig.savefig(FIG/'figureS2_drinks_gam_derivative.pdf',bbox_inches='tight')
    fig.savefig(FIG/'figureS2_drinks_gam_derivative.png',dpi=300,bbox_inches='tight')
    plt.close(fig)
    return crit,crit_d


def make_figure2(rows: list[dict]):
    import matplotlib.pyplot as plt
    order=['Quarry','Bread/cake','Cigarette','Poultry','Catering','Drinks','Biscuit','WWTP']
    rd={r['facility']:r for r in rows}
    labels={
        'Quarry':'no supported direction','Bread/cake':'no supported direction',
        'Cigarette':'concordant decline','Poultry':'no supported direction',
        'Catering':'primary HAC decline; provisional','Drinks':'definition-sensitive; nonlinear GAM',
        'Biscuit':'concordant decline','WWTP':'concordant decline'
    }
    x=np.array([float(rd[f]['hac_effect']) for f in order])
    lo=np.array([float(rd[f]['hac_lo']) for f in order]); hi=np.array([float(rd[f]['hac_hi']) for f in order])
    ypos=np.arange(len(order))
    fig,ax=plt.subplots(figsize=(7.25,4.8))
    ax.axvline(0,linestyle='--',linewidth=1)
    for i,f in enumerate(order):
        ax.errorbar(x[i],i,xerr=[[x[i]-lo[i]],[hi[i]-x[i]]],fmt='o',capsize=3)
    ax.set_yticks(ypos,order); ax.invert_yaxis()
    ax.set_xlabel('Seasonally adjusted annual ERBI change (HAC 95% CI)')
    ax.set_title('Primary trends and model-agreement status')
    ax.set_xlim(-1.10,0.88)
    for i,f in enumerate(order):
        ax.text(0.09,i,labels[f],va='center',fontsize=7.7)
    ax.grid(axis='x',alpha=0.28)
    fig.tight_layout()
    fig.savefig(FIG/'figure2.pdf',bbox_inches='tight')
    fig.savefig(FIG/'figure2.png',dpi=320,bbox_inches='tight')
    plt.close(fig)


def make_figure4():
    """Create the full-width EMPCPF diagram with a shared feedback loop."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
    from matplotlib.path import Path as MplPath

    fig, ax = plt.subplots(figsize=(8.2, 4.35))
    ax.set_xlim(0, 16)
    ax.set_ylim(0, 8.2)
    ax.axis('off')

    def box(x, y, w, h, title, body, head=7.4, body_size=6.2, align='left'):
        ax.add_patch(FancyBboxPatch(
            (x, y), w, h,
            boxstyle='round,pad=0.035,rounding_size=0.03',
            fill=False, linewidth=0.85
        ))
        ha = 'center' if align == 'center' else 'left'
        tx = x + w / 2 if align == 'center' else x + 0.22
        ax.text(tx, y + h - 0.28, title, ha=ha, va='top',
                fontsize=head, fontweight='bold')
        ax.text(tx, y + h - 0.72, body, ha=ha, va='top',
                fontsize=body_size, linespacing=1.12)

    # Four decision modules.
    top_y, top_h, top_w = 5.30, 2.28, 3.45
    top_x = [0.40, 4.30, 8.20, 12.10]
    box(top_x[0], top_y, top_w, top_h, '1. Evidence-quality gate',
        'Recency and continuity\nStation identity; IMS context\nFlow, QA/QC, censoring\nPanel stability')
    box(top_x[1], top_y, top_w, top_h, '2. Source-pressure evidence',
        'Exceedance frequency; ERBI\nEstimated nominal loads\nTrend and seasonality\nModel agreement')
    box(top_x[2], top_y, top_w, top_h, '3. Pathway screen',
        'Microbial / WASH\nOxygen-demand pathways\nSolids / nutrients\nChemical stressors\nNot a health-risk score')
    box(top_x[3], top_y, top_w, top_h, '4. Regulatory response',
        'Source-control assessment\nParameter/load verification\nEvidence remediation\nand follow-up')

    for i in range(3):
        ax.add_patch(FancyArrowPatch(
            (top_x[i] + top_w, top_y + top_h / 2),
            (top_x[i + 1], top_y + top_h / 2),
            arrowstyle='->', mutation_scale=9, linewidth=0.80,
            shrinkA=0, shrinkB=0
        ))

    # Facility-level regulatory response categories.
    resp_y, resp_h, resp_w = 2.55, 1.48, 4.10
    resp_x = [0.75, 5.95, 11.15]
    box(resp_x[0], resp_y, resp_w, resp_h, 'Source-control assessment',
        'Bread/cake, poultry, biscuit, catering', head=7.2, body_size=6.4)
    box(resp_x[1], resp_y, resp_w, resp_h, 'Parameter/load verification',
        'Drinks, WWTP, cigarette, quarry', head=7.2, body_size=6.4)
    box(resp_x[2], resp_y, resp_w, resp_h, 'Evidence remediation',
        'WTP and concrete', head=7.2, body_size=6.4)

    # One regulatory-response module branches to all three response categories.
    branch_start = (top_x[3] + top_w / 2, top_y)
    targets = [(x + resp_w / 2, resp_y + resp_h) for x in resp_x]
    for target in targets:
        ax.add_patch(FancyArrowPatch(
            branch_start, target,
            arrowstyle='->', mutation_scale=9, linewidth=0.78,
            shrinkA=1.5, shrinkB=1.5
        ))

    # Shared feedback bus: all three response pathways produce new evidence.
    bus_y = 1.78
    centers = [x + resp_w / 2 for x in resp_x]
    for cx in centers:
        ax.plot([cx, cx], [resp_y, bus_y], linestyle=(0, (4, 3)),
                linewidth=0.78, color='black')
    ax.plot([0.36, centers[-1]], [bus_y, bus_y],
            linestyle=(0, (4, 3)), linewidth=0.78, color='black')

    # Curved return arrow from the shared bus to the evidence-quality gate.
    feedback_path = MplPath(
        [
            (0.36, bus_y),
            (0.30, 2.85),
            (0.35, 4.82),
            (top_x[0] + 1.50, top_y),
        ],
        [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4]
    )
    ax.add_patch(FancyArrowPatch(
        path=feedback_path,
        arrowstyle='-|>', mutation_scale=9, linewidth=0.82,
        linestyle=(0, (4, 3)), color='black'
    ))
    ax.text(0.11, 3.82, 'Monitoring feedback\nand reassessment',
            rotation=90, ha='center', va='center', fontsize=7.2)

    # SDG framing layer.
    ax.add_patch(FancyBboxPatch(
        (1.65, 0.22), 12.70, 0.86,
        boxstyle='round,pad=0.035,rounding_size=0.03',
        fill=False, linestyle=(0, (4, 3)), linewidth=0.82
    ))
    ax.text(8.0, 0.77,
            'SDG 6.3 pollution-control layer; SDG 3.9 upstream-health linkage',
            ha='center', va='center', fontsize=8.2, fontweight='bold')
    ax.text(8.0, 0.43,
            'Prioritises source control and evidence generation; does not estimate exposure or illness',
            ha='center', va='center', fontsize=7.0)

    fig.subplots_adjust(left=0.015, right=0.995, top=0.985, bottom=0.025)
    fig.savefig(FIG / 'figure4.pdf', bbox_inches='tight', pad_inches=0.03)
    fig.savefig(FIG / 'figure4.png', dpi=600, bbox_inches='tight', pad_inches=0.03)
    plt.close(fig)

def main():
    series=read_series(); eligible=[f for f,s in series.items() if len(s)>=18]
    # HAC observation-lag sensitivity
    lag_rows=[]
    for lag in [1,3,6,12]:
        current=[]
        for f in eligible:
            n=len(series[f])
            if lag==12 and n<36: continue
            r=hac(series[f],lag); current.append({'facility':f,'n':n,'lag':lag,**r})
        q=bh([r['p'] for r in current])
        for r,qq in zip(current,q): r['q']=qq; r['class']=cls(r['slope'],qq)
        lag_rows.extend(current)
    write_csv(DER/'hac_lag_sensitivity.csv',lag_rows,['facility','n','lag','slope','lo','hi','p','q','class'])

    # GAM basis sensitivity, all facilities, df 4 and 5
    gam_rows=[]; gamfits={}
    for df in [4,5]:
        cur=[]
        for f in eligible:
            g=fit_gam(series[f],df); gamfits[(f,df)]=g
            cur.append({'facility':f,'n':len(series[f]),'time_df':df,'effect':g['annual'],'lo':g['lo'],'hi':g['hi'],'p':g['p'],'joint_p':g['joint_p'],'edf':g['edf'],'alpha_time':g['alpha_time'],'alpha_month':g['alpha_month'],'aicc':g['aicc']})
        q=bh([r['p'] for r in cur]); jq=bh([r['joint_p'] for r in cur])
        for r,qq,jqq in zip(cur,q,jq):
            r['q']=qq; r['joint_q']=jqq; r['class']=cls(r['effect'],qq)
            if r['class']=='no supported trend' and jqq<0.05: r['class']='non-monotonic'
        gam_rows.extend(cur)
    write_csv(DER/'gam_basis_sensitivity.csv',gam_rows,['facility','n','time_df','effect','lo','hi','p','q','class','joint_p','joint_q','edf','alpha_time','alpha_month','aicc'])

    # figure 2 from benchmark CSV
    with (DER/'erbi_model_benchmark.csv').open(newline='',encoding='utf-8') as f: bm=list(csv.DictReader(f))
    make_figure2([r for r in bm if r['facility'] in eligible])
    crit,critd=make_drinks_figures(gamfits[('Drinks',4)])
    make_figure4()
    print('HAC observation-lag sensitivity')
    for r in lag_rows: print(r)
    print('\nGAM basis sensitivity')
    for r in gam_rows: print(r)
    print('simultaneous critical values',crit,critd)

if __name__=='__main__': main()
