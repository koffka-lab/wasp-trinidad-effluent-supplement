from artifact_tool import Blob, SpreadsheetFile
from pathlib import Path
import os
from datetime import datetime, date, timedelta
from collections import defaultdict, Counter
import json, re, math, statistics

PACKAGE_ROOT = Path(__file__).resolve().parents[1]
BASE = Path(os.environ.get('WASP_SOURCE_DIR', PACKAGE_ROOT / 'data' / 'source_workbooks')).expanduser().resolve()
CURRENT={
 'Biscuit':'Biscuit Manufacturer.xlsx',
 'Bread/cake':'Bread and Cake Manufacturer.xlsx',
 'Cigarette':'Cigarette Manufacturer.xlsx',
 'Catering':'Commercial Catering Company.xlsx',
 'Concrete':'Concrete Products.xlsx',
 'Drinks':'Drinks Manufacturer.xlsx',
 'Poultry':'Poultry Processor.xlsx',
 'Quarry':'Quarry.xlsx',
 'WWTP':'Wastewater Treatment Plant.xlsx',
 'WTP':'Water Treatment Plant.xlsx',
}
MONTHS={'jan':1,'january':1,'feb':2,'february':2,'mar':3,'march':3,'apr':4,'april':4,'may':5,'jun':6,'june':6,'jul':7,'july':7,'aug':8,'august':8,'sep':9,'sept':9,'september':9,'oct':10,'october':10,'nov':11,'november':11,'dec':12,'december':12}

def canonical_param(v):
    if v is None: return None
    s=str(v).strip().lower().replace('\n',' ')
    s=re.sub(r'\s+',' ',s)
    if not s: return None
    if 'discharge' in s or ('flow' in s and ('rate' in s or s.strip()=='flow')): return 'Flow'
    if 'temperature' in s: return 'Temperature'
    if 'residual chlorine' in s or re.search(r'\btrc\b',s): return 'TRC'
    if 'chloride' in s: return 'Chloride'
    if 'petroleum hydrocarbon' in s or re.search(r'\btph\b',s): return 'TPH'
    if 'faecal' in s or 'fecal' in s or re.search(r'\bfc\b',s): return 'FC'
    if 'ammon' in s or 'nh3' in s or 'amm.' in s or re.search(r'\bamm\s+nitrogen\b',s): return 'NH3-N'
    if 'phosph' in s: return 'TP'
    if 'oil' in s and 'grease' in s: return 'O&G'
    if 'to&g' in s or 'tog(' in s or s.startswith('tog '): return 'O&G'
    if 'suspended solid' in s or re.search(r'\btss\b',s): return 'TSS'
    if 'biochemical oxygen' in s or re.search(r'\bbod\s*-?\s*5?\b',s) or 'bod5' in s: return 'BOD5'
    # COD after BOD
    if 'chemical oxygen' in s or re.search(r'\bcod\b',s): return 'COD'
    if 'dissolved oxygen' in s or re.search(r'(^|\W)do\s*\(',s): return 'DO'
    # pH but not phosphorus
    if re.search(r'(^|\W)ph\s*(\(|units|$)',s): return 'pH'
    if 'hexavalent chromium' in s or 'chromium vi' in s: return 'Cr(VI)'
    if re.search(r'\biron\b',s): return 'Iron'
    if re.search(r'\bzinc\b',s): return 'Zinc'
    if re.search(r'\blead\b',s): return 'Lead'
    return None

def parse_numeric(v):
    # returns value, censor flag: -1 left, +1 right, 0 none
    if v is None: return None,0
    if isinstance(v,(int,float)) and not isinstance(v,bool):
        if not math.isfinite(float(v)): return None,0
        return float(v),0
    s=str(v).strip()
    if not s: return None,0
    low=s.lower().strip()
    if low.startswith('#'): return None,0
    if any(x in low for x in ['no sampling','not sampled','not required','parameter not','no flow','data omitted','under query']): return None,0
    if low in {'nf','na','n/a','nd','not detected','-','—','m','q'}: return None,0
    # remove commas and common text
    s=s.replace(',','').replace('≥','>').replace('≤','<')
    m=re.search(r'([<>])\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)',s)
    if m:
        x=float(m.group(2)); return (x/2 if m.group(1)=='<' else x),(-1 if m.group(1)=='<' else 1)
    # numeric content only or with units
    m=re.search(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?',s)
    if m:
        try: return float(m.group()),0
        except: pass
    return None,0

def parse_limit(v,param):
    if param=='pH': return (6.0,9.0)
    if param=='DO': return ('lower',4.0)
    x,_=parse_numeric(v)
    if x is None:
        defaults={'Temperature':35,'BOD5':30,'COD':250,'TSS':50,'O&G':10,'NH3-N':10,'TP':5,'FC':400,'TRC':1,'Chloride':250,'TPH':25,
                  'Iron':1,'Zinc':0.3,'Cr(VI)':0.05,'Lead':0.1}
        x=defaults.get(param)
    return ('upper',x) if x is not None else None

def excel_date(x):
    return (datetime(1899,12,30)+timedelta(days=float(x))).date()

def month_from_text(s):
    low=str(s).lower()
    for key,m in MONTHS.items():
        if re.search(r'\b'+re.escape(key)+r'\b',low): return m
    return None

def date_from_row(row, date_cols, state):
    # state: year,last_month
    vals=[row[i] if i<len(row) else None for i in date_cols]
    # skip summary/labels
    joined=' '.join(str(v) for v in vals if v is not None).strip()
    low=joined.lower()
    if not joined or any(k in low for k in ['yearly average','annual average','total','sample date','average for','quarterly average']):
        return None
    # direct Excel serial or datetime
    for v in vals:
        if isinstance(v,(datetime,date)):
            d=v.date() if isinstance(v,datetime) else v
            state['year']=d.year; state['last_month']=d.month
            return date(d.year,d.month,1)
        if isinstance(v,(int,float)) and 20000<=float(v)<=60000:
            d=excel_date(v)
            # Annual summary sheets sometimes retain copied Excel serials from an earlier year.
            # Preserve the month but anchor the year to the sheet label.
            if state.get('annual_year'):
                ay=state['annual_year']
                yr=ay-1 if d.month>=10 and state.get('last_month') is None else ay
                if state.get('last_month') is not None and d.month < state['last_month'] and state['last_month']>=10:
                    yr=ay
                d=date(yr,d.month,1)
            state['year']=d.year; state['last_month']=d.month
            return date(d.year,d.month,1)
    # explicit year
    explicit=None
    for v in vals:
        if isinstance(v,(int,float)) and 1900<=int(v)<=2100: explicit=int(v); break
        if v is not None:
            mm=re.search(r'(?<!\d)(20\d{2}|19\d{2})(?!\d)',str(v))
            if mm: explicit=int(mm.group(1)); break
    if explicit is not None: state['year']=explicit
    mo=None
    for v in vals:
        if v is not None:
            mo=month_from_text(v)
            if mo: break
    if mo is None: return None
    yr=state.get('year')
    if yr is None:
        # infer from sheet seed
        yr=state.get('seed_year')
    if yr is None: return None
    # roll year if month wraps and no explicit year
    lm=state.get('last_month')
    if explicit is None and lm is not None and mo < lm and lm>=10 and mo<=3:
        yr += 1; state['year']=yr
    state['last_month']=mo
    return date(int(yr),int(mo),1)

def seed_year_from_sheet(name):
    ys=re.findall(r'(?<!\d)(20\d{2})(?!\d)',name)
    if ys: return int(ys[0])
    m=re.search(r'(?<!\d)(\d{2})\s*[-–]\s*(\d{2})(?!\d)',name)
    if m: return 2000+int(m.group(1))
    return None

def station_prefix(sheet_name):
    low=sheet_name.lower()
    if 'production' in low: return 'Production/'
    if 'sanitation' in low: return 'Sanitation/'
    return ''

def normalize_station(v,prefix=''):
    s=str(v).strip().replace('\n',' ')
    s=re.sub(r'\s+',' ',s)
    s=s.replace(' - ','-')
    if not s: return None
    if s.lower() in {'sample date','year','min','max','avg'}: return None
    return prefix+s

def extract_summary(facility, filepath, verbose=False):
    wb=SpreadsheetFile.import_xlsx(Blob.load(str(filepath)))
    sheets=[json.loads(x) for x in wb.inspect({'kind':'sheet','include':'id,name'}).ndjson.splitlines()]
    records=[]; limits_seen={}; diagnostics=[]
    for si in sheets:
        nm=si['name']
        if 'summary' not in nm.lower(): continue
        # use full used range
        end=si['range'].split(':')[1]
        vals=wb.worksheets.get_item(nm).get_range(si['range']).values
        header_rows=[]
        for ri,row in enumerate(vals):
            cps=[canonical_param(v) for v in row]
            if len(set(x for x in cps if x))>=3:
                header_rows.append(ri)
        if not header_rows:
            diagnostics.append((nm,'no parameter header'))
            continue
        for hidx,hr in enumerate(header_rows):
            next_hr=header_rows[hidx+1] if hidx+1<len(header_rows) else len(vals)
            # skip if too close (could duplicate weird rows)
            # limit row likely next row
            limrow=vals[hr+1] if hr+1<len(vals) else []
            # station row search next 1-4 rows, choose max nonempty among parameter columns and station-like strings
            # parameter map forward fill across columns
            param_by_col={}; cur=None
            for ci,v in enumerate(vals[hr]):
                cp=canonical_param(v)
                if cp: cur=cp
                if cur: param_by_col[ci]=cur
            station_row=None; best=-1
            for rr in range(hr+1,min(hr+6,next_hr)):
                score=0
                for ci,p in param_by_col.items():
                    v=vals[rr][ci] if ci<len(vals[rr]) else None
                    if v is not None and str(v).strip()!='':
                        sv=str(v).lower()
                        if 'sp' in sv or re.match(r'^l\d',sv) or 'station' in sv or 'sample date' in sv or 'effluent' in sv:
                            score+=2
                        else: score+=1
                if score>best: best=score; station_row=rr
            if station_row is None: continue
            prefix=station_prefix(nm)
            colmap=[]
            for ci,p in param_by_col.items():
                sv=vals[station_row][ci] if ci<len(vals[station_row]) else None
                st=normalize_station(sv,prefix) if sv is not None else None
                # Quarry summary sheets label concentration points L1--L3 and the
                # corresponding same-row discharge columns SP1--SP3. Harmonise
                # these paired labels before station-level load calculations.
                if facility=='Quarry' and p=='Flow' and st in {'SP1','SP2','SP3'}:
                    st='L'+st[-1]
                if st:
                    colmap.append((ci,p,st))
                    lv=limrow[ci] if ci<len(limrow) else None
                    limits_seen[p]=parse_limit(lv,p)
            if len(colmap)<2:
                diagnostics.append((nm,f'header {hr+1}: colmap {len(colmap)}'))
                continue
            mincol=min(ci for ci,_,_ in colmap)
            date_cols=list(range(0,mincol))
            seed=seed_year_from_sheet(nm)
            annual_year=seed if re.search(r'(?<!\d)20\d{2}(?![-–]\d)',nm) and not re.search(r'20\d{2}\s*[-–]',nm) else None
            state={'seed_year':seed,'year':seed,'annual_year':annual_year,'last_month':None}
            for rr in range(station_row+1,next_hr):
                row=vals[rr]
                d=date_from_row(row,date_cols,state)
                if d is None: continue
                by_station=defaultdict(dict); cens=defaultdict(dict)
                for ci,p,st in colmap:
                    v=row[ci] if ci<len(row) else None
                    x,c=parse_numeric(v)
                    if x is not None:
                        by_station[st][p]=x; cens[st][p]=c
                for st,pvals in by_station.items():
                    nonflow=[x for p,x in pvals.items() if p!='Flow']
                    # structural zero: all measured non-flow values are zero; require at least one nonflow
                    if not nonflow or all(x==0 for x in nonflow):
                        continue
                    for p,x in pvals.items():
                        records.append({'facility':facility,'date':d,'station':st,'parameter':p,'value':x,'censor':cens[st].get(p,0),'sheet':nm,'row':rr+1})
            diagnostics.append((nm,f'header {hr+1}, station {station_row+1}, cols {len(colmap)}'))
    # Workbook-level station review: bread/cake inference uses the two consistently monitored
    # end-of-pipe streams (production SP1 and sanitation SP1), not sparsely populated auxiliary SP2/SP3 columns.
    if facility=='Bread/cake':
        records=[r for r in records if r['station'] in {'Production/SP1','Sanitation/SP1'}]
    # deduplicate by facility/date/station/parameter: mean values; preserve censor if any
    groups=defaultdict(list)
    for r in records:
        groups[(r['facility'],r['date'],r['station'],r['parameter'])].append(r)
    out=[]
    for key,rs in groups.items():
        out.append({'facility':key[0],'date':key[1],'station':key[2],'parameter':key[3],
                    'value':statistics.fmean(r['value'] for r in rs),'censor':max((r['censor'] for r in rs),key=abs),
                    'n_source':len(rs)})
    if verbose:
        print(facility,'raw',len(records),'dedup',len(out),'coverage',min((r['date'] for r in out),default=None),max((r['date'] for r in out),default=None))
        print('  ',diagnostics)
        print('  params',Counter(r['parameter'] for r in out),'stations',Counter(r['station'] for r in out))
    return out,limits_seen,diagnostics

if __name__=='__main__':
    allrec=[]; all_limits={}
    for fac,fn in CURRENT.items():
        rec,lims,diag=extract_summary(fac,BASE/fn,verbose=True)
        allrec.extend(rec); all_limits[fac]=lims
    print('TOTAL',len(allrec))
