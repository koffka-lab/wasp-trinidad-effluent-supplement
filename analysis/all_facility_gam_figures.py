"""Reproduce Figures S1-S2 for all eight eligible facilities from saved CSVs.

Uses the archived sensitivity_checks fit, penalty selection and HAC(3) covariance.
Bands are simultaneous over each plotted grid separately, not across facilities
or the two figures. Original benchmark files are never overwritten.
"""
from pathlib import Path
import csv, json, argparse, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, FormatStrFormatter
from sensitivity_checks import read_series, fit_gam, design_season_avg, safe_mvnorm

ROOT=Path(__file__).resolve().parents[1]
ORDER=['Biscuit','Bread/cake','Cigarette','Catering','Drinks','Poultry','Quarry','WWTP']

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--output',type=Path,default=ROOT/'reproduced_all_facility_figures');args=parser.parse_args()
    out=args.output;out.mkdir(parents=True,exist_ok=True)
    series=read_series();eligible={f for f,s in series.items() if len(s)>=18};assert eligible==set(ORDER)
    with (ROOT/'derived/gam_basis_sensitivity.csv').open() as f:archive={r['facility']:r for r in csv.DictReader(f) if int(r['time_df'])==4}
    plt.rcParams.update({'font.size':9,'axes.titlesize':10,'axes.labelsize':9,'pdf.fonttype':42,'ps.fonttype':42})
    figs=[plt.subplots(4,2,figsize=(7.2,9.1)) for _ in range(2)]
    rows=[];checks=[]
    for idx,facility in enumerate(ORDER):
        g=fit_gam(series[facility],4);res=g['res'];beta=np.asarray(res.params);cov=np.asarray(res.cov_params());t=g['t']
        for key,field in [('annual','effect'),('lo','lo'),('hi','hi'),('p','p'),('joint_p','joint_p'),('edf','edf'),('aicc','aicc'),('alpha_time','alpha_time'),('alpha_month','alpha_month')]:
            assert np.isclose(g[key],float(archive[facility][field]),rtol=1e-7,atol=1e-10),(facility,key,g[key],archive[facility][field])
        draws=safe_mvnorm(beta,cov,8000,seed=20260620)
        origin=g['dates'][0].year+(g['dates'][0].month-1)/12
        summary={'facility':facility,'n':len(t),'archived_model_match':True,'alpha_time':g['alpha_time'],'alpha_month':g['alpha_month'],'min_covariance_eigenvalue':float(np.linalg.eigvalsh((cov+cov.T)/2).min())}
        for kind,(fig,axes) in enumerate(figs):
            if kind==0:
                grid=np.linspace(t.min(),t.max(),180);D=design_season_avg(g,grid)
            else:
                h=1/120.;grid=np.linspace(t.min()+h,t.max()-h,176)
                D=(design_season_avg(g,grid+h)-design_season_avg(g,grid-h))/(2*h)
            y=D@beta;se=np.sqrt(np.maximum(0,np.einsum('ij,jk,ik->i',D,cov,D)))
            z=(draws@D.T-y)/np.where(se>1e-12,se,1.)
            crit=float(np.quantile(np.max(np.abs(z),axis=1),.95));lo=y-crit*se;hi=y+crit*se
            assert np.all(np.isfinite([y,lo,hi])) and np.all(lo<=y) and np.all(y<=hi)
            label='fit' if kind==0 else 'derivative';summary[label+'_critical_value']=crit
            ax=axes.flat[idx];x=origin+grid
            ax.fill_between(x,lo,hi,color='#367ea6',alpha=.22,lw=0)
            ax.plot(x,y,color='#155477',lw=1.5)
            if kind==0:
                ax.scatter(origin+t,g['y'],s=12,c='#333333',alpha=.8,zorder=3)
            else:ax.axhline(0,color='#555555',lw=.7,ls='--')
            ax.set_title(f'{chr(65+idx)}  {facility} (n = {len(t)})',loc='left')
            ax.set_xlabel('Calendar year');ax.set_ylabel('ERBI' if kind==0 else 'ERBI change per year')
            ax.xaxis.set_major_locator(MaxNLocator(nbins=4,integer=True));ax.xaxis.set_major_formatter(FormatStrFormatter('%d'))
            ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.16)
            for tt,xx,yy,ll,hh,ss in zip(grid,x,y,lo,hi,se):rows.append({'facility':facility,'quantity':label,'elapsed_years':float(tt),'calendar_year':float(xx),'estimate':float(yy),'lower_95':float(ll),'upper_95':float(hh),'standard_error':float(ss),'simultaneous_critical_value':crit})
        checks.append(summary);print(f'{facility}: n={len(t)}, archived model verified',flush=True)
    for kind,(fig,axes) in enumerate(figs):
        title='Season-averaged GAM fits for all eligible facilities' if kind==0 else 'Derivatives of season-averaged GAM fits'
        fig.suptitle(title,fontsize=12,y=.995)
        fig.text(.5,.013,'Shading: within-facility simultaneous 95% band; axis ranges vary by panel.',ha='center',fontsize=8)
        fig.tight_layout(rect=(0,.035,1,.975),h_pad=1.5,w_pad=1.2)
        stem='figureS1_all_facilities_gam' if kind==0 else 'figureS2_all_facilities_derivative'
        fig.savefig(out/(stem+'.pdf'),metadata={'CreationDate':None,'ModDate':None});fig.savefig(out/(stem+'.png'),dpi=180);plt.close(fig)
    with (out/'all_facility_gam_plot_data.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    result={'facilities':checks,'total_observations':sum(len(series[f]) for f in ORDER),'draws':8000,'seed':20260620,'fit_grid_points':180,'derivative_grid_points':176,'central_difference_step_years':1/120,'band_scope':'within each facility and quantity over its plotted grid; not simultaneous across facilities or figures','conditioning':'selected four-basis model and AICc penalties; no penalty-selection uncertainty','excluded':{'WTP':'12 observations, below the 18-observation threshold','Concrete':'no 2021–2025 series'},'python':sys.version.split()[0]}
    (out/'all_facility_gam_verification.json').write_text(json.dumps(result,indent=2))

if __name__=='__main__':main()
