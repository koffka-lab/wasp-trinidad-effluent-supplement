#!/usr/bin/env python3
"""Render the four-model main Figure 2 from archived results; no model refitting."""
from pathlib import Path
import argparse,csv,json,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[1]
ORDER=['Quarry','Bread/cake','Cigarette','Poultry','Catering','Drinks','Biscuit','WWTP']
MODELS=[('hac','a  Seasonal HAC','Linear slope; 95% interval'),('seasonal_mk','b  Seasonal MK/Sen','Within-month Sen slope'),('hamed_rao','c  Hamed–Rao/Sen','Sen slope'),('gam','d  Penalised GAM','Annualised early–late contrast')]
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,default=ROOT/'reproduced_model_comparison');args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=True)
 source=ROOT/'derived/erbi_model_benchmark.csv'
 data={r['facility']:r for r in csv.DictReader(source.open())}
 rows=[]
 for model,_,_ in MODELS:
  for facility in ORDER:
   r=data[facility];q=float(r[model+'_q']);e=float(r[model+'_effect'])
   rows.append(dict(facility=facility,n=int(r['n']),model=model,effect_erbi_per_year=e,ci95_lower=r.get(model+'_lo',''),ci95_upper=r.get(model+'_hi',''),direction_q=q,direction_supported=q<.05,archived_class=r[model+'_class'],gam_joint_q=r['gam_joint_q'] if model=='gam' else '',estimand='annualised early-late contrast' if model=='gam' else 'within-month Sen slope' if model=='seasonal_mk' else 'Sen slope' if model=='hamed_rao' else 'seasonal linear slope'))
 assert len(rows)==32 and sum(int(data[f]['n']) for f in ORDER)==296
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42,'ps.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
 fig,axs=plt.subplots(2,2,figsize=(7.08,5.45));fig.subplots_adjust(left=.15,right=.915,bottom=.14,top=.88,wspace=.7,hspace=.65)
 colors=['#205E83','#205E83','#205E83','#205E83']
 for ax,(model,title,subtitle),color in zip(axs.flat,MODELS,colors):
  selected=[r for r in rows if r['model']==model]
  for y,r in enumerate(selected):
   e=r['effect_erbi_per_year'];filled=r['direction_supported']
   if r['ci95_lower']!='':ax.plot([float(r['ci95_lower']),float(r['ci95_upper'])],[y,y],color=color,lw=1)
   ax.plot(e,y,'o',ms=4,mec=color,mfc=color if filled else 'white',mew=1,zorder=4)
   q=r['direction_q'];qlabel='<0.001' if q<.001 else f'{q:.3f}'
   ax.text(1.04,y,qlabel,transform=ax.get_yaxis_transform(),ha='left',va='center',fontsize=7)
  ax.text(1.04,1.02,'q',transform=ax.transAxes,ha='left',va='bottom',fontsize=8,fontstyle='italic')
  ax.set_yticks(range(8),ORDER);ax.tick_params(axis='y',length=0,labelsize=7.4)
  ax.set_xlim(-1.05,.12);ax.set_ylim(7.6,-.6);ax.set_xticks([-1,-.5,0]);ax.tick_params(axis='x',labelsize=7)
  ax.axvline(0,color='.5',lw=.65,ls='--');ax.grid(axis='x',color='.9',lw=.5)
  ax.set_title(title,loc='left',fontweight='bold',fontsize=9,pad=24)
  ax.text(0,1.065,subtitle,transform=ax.transAxes,fontsize=6.7,ha='left')
  ax.set_xlabel('ERBI units per year',fontsize=8)
 fig.legend(handles=[Line2D([],[],marker='o',color='none',markerfacecolor=colors[0],markeredgecolor=colors[0],label='Directional q < 0.05'),Line2D([],[],marker='o',color='none',markerfacecolor='white',markeredgecolor=colors[0],label='Directional q ≥ 0.05')],loc='lower center',bbox_to_anchor=(.5,.025),ncol=2,frameon=False,fontsize=8)
 for ext in ['pdf','eps','png']:fig.savefig(args.output/f'Main_Figure_2.{ext}',dpi=600 if ext=='png' else 300)
 plt.close(fig)
 with (args.output/'figure2_model_comparison.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 record={'source':'derived/erbi_model_benchmark.csv','source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'plotted_rows':32,'eligible_facilities':8,'observations':296,'models_refitted':False,'intervals':'Archived unadjusted 95% intervals only for HAC and GAM; rank-test intervals unavailable and not fabricated.','q_values':'Archived BH-adjusted directional q, corrected separately within each model across eight facilities. GAM joint smooth q is not encoded as directional support.','table_s3_values_changed':False}
 (args.output/'model_comparison_verification.json').write_text(json.dumps(record,indent=2)+'\n')
 print(json.dumps(record))
if __name__=='__main__':main()
