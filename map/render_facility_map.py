"""Render Figure 1 from author-supplied coordinates and retained coastline geometry.

Run: python Map_Source/render_facility_map.py
Dependencies: matplotlib, pyproj. Input CRS is assumed EPSG:32620 because
the coordinate workbook specifies eastings/northings but no datum or zone.
"""
from pathlib import Path
import csv,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon,Rectangle
from matplotlib.ticker import FuncFormatter
from pyproj import Transformer

DATA=Path(__file__).resolve().parent
OUT=DATA.parent
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none'})

def main():
    rows=list(csv.DictReader((DATA/'facility_locations.csv').open()))
    coast=json.loads((DATA/'coast_subset.geojson').read_text())
    project=Transformer.from_crs(4326,32620,always_xy=True).transform
    fig=plt.figure(figsize=(7.6,7.15))
    ax=fig.add_axes([.10,.50,.85,.415]);ax.set_aspect('equal')
    inset=fig.add_axes([.10,.09,.34,.335]);inset.set_aspect('equal')
    def land(a):
        a.set_facecolor('#edf4f7')
        for ft in coast['features']:
            g=ft['geometry'];polys=[g['coordinates']] if g['type']=='Polygon' else g['coordinates']
            for poly in polys:
                a.add_patch(Polygon([project(*c) for c in poly[0]],closed=True,facecolor='#faf9f3',edgecolor='#535b60',lw=.65,zorder=2))
    land(ax);land(inset)
    ax.set_xlim(660000,715000);ax.set_ylim(1157000,1185000)
    ax.set_xticks(range(660000,715001,10000));ax.set_yticks([1160000,1170000,1180000])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x/1000:.0f}'))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x/1000:.0f}'))
    ax.tick_params(labelsize=8);ax.grid(color='#c8d0d5',lw=.45,zorder=1)
    ax.set_xlabel('Easting (km)',fontsize=9,labelpad=5);ax.set_ylabel('Northing (km)',fontsize=9,labelpad=5)
    ax.set_title('a  Supplied facility monitoring locations',loc='left',fontsize=10,fontweight='bold',pad=10)
    offsets={'F01':(10,-25),'F02':(8,-8),'F03':(-8,12),'F04':(-30,-2),'F05':(12,-7),'F06':(0,15),'F07':(4,22),'F08':(-8,14),'F09':(-25,18),'F10':(-14,-28)}
    for r in rows:
        x,y=float(r['easting_m']),float(r['northing_m']);code=r['code'];dx,dy=offsets[code]
        ax.plot(x,y,'o',ms=5.2,mfc='#17577b',mec='white',mew=.8,zorder=5)
        ax.annotate(code,(x,y),xytext=(dx,dy),textcoords='offset points',ha='center',va='center',fontsize=8.5,fontweight='bold',color='#173444',bbox=dict(facecolor='white',edgecolor='none',pad=1.2),arrowprops=dict(arrowstyle='-',lw=.6,color='#46525a',shrinkA=1,shrinkB=4),zorder=6)
    ax.text(664000,1168500,'Gulf of\nParia',fontsize=9,fontstyle='italic',ha='center',color='#4c6675',zorder=4)
    ax.text(702000,1162500,'TRINIDAD',fontsize=11,color='#737570',ha='center',zorder=4)
    def scale(a,x,y,length,label,fontsize=8):
        a.plot([x,x+length],[y,y],color='black',lw=1.6,zorder=6)
        for xx in [x,x+length]:a.plot([xx,xx],[y-200,y+200],color='black',lw=.8,zorder=6)
        a.text(x,y-600,'0',fontsize=fontsize,ha='center',va='top',zorder=6)
        a.text(x+length,y-600,label,fontsize=fontsize,ha='center',va='top',zorder=6)
    scale(ax,703000,1159800,5000,'5 km')
    ax.annotate('N',xy=(712000,1182500),xytext=(712000,1179500),ha='center',fontsize=9,arrowprops={'arrowstyle':'-|>','lw':1},zorder=6)
    ll=project(-62.15,9.9);ur=project(-60.38,11.45)
    inset.set_xlim(ll[0],ur[0]);inset.set_ylim(ll[1],ur[1]);inset.set_xticks([]);inset.set_yticks([])
    inset.add_patch(Rectangle((660000,1157000),55000,28000,fill=False,ec='#17577b',lw=1.1,zorder=5))
    for r in rows:inset.plot(float(r['easting_m']),float(r['northing_m']),'.',color='#17577b',ms=2.5,zorder=6)
    inset.set_title('b  Island context',loc='left',fontsize=9,fontweight='bold',pad=7)
    for lon,lat,label,fs in [(-61.13,10.32,'Trinidad',8),(-60.62,11.34,'Tobago',8),(-61.75,11.16,'Caribbean Sea',6.5),(-60.72,10.72,'Atlantic\nOcean',6.5),(-61.93,10.10,'Venezuela',6.5)]:
        inset.text(*project(lon,lat),label,fontsize=fs,ha='center',va='center',zorder=5)
    fig.text(.50,.405,'Anonymous facility key',fontsize=10,fontweight='bold')
    labels=['Biscuit manufacture','Bread/cake manufacture','Cigarette manufacture','Commercial catering','Concrete products','Drinks manufacture','Poultry processing','Quarry','Wastewater treatment plant','Water treatment plant']
    for i,(r,lab) in enumerate(zip(rows,labels)):
        y=.376-i*.027
        fig.text(.50,y,r['code'],fontsize=9,fontweight='bold',color='#173444')
        fig.text(.56,y,lab,fontsize=9)
    fig.text(.10,.972,'Effluent monitoring locations in Trinidad',fontsize=13,fontweight='bold',va='top')
    fig.text(.10,.045,'One supplied location per facility; symbols do not encode pollution severity.',fontsize=8)
    fig.text(.10,.022,'Coordinate interpretation: WGS 84 / UTM 20N assumed. Coastlines: GSHHG 2.3.6.',fontsize=8)
    for ext in ['png','pdf','svg','eps']:fig.savefig(OUT/f'Fig1.{ext}',dpi=600 if ext=='png' else 300)
    plt.close(fig)
    print('Rendered 10 locations in Fig1.png/pdf/svg/eps')

if __name__=='__main__':main()
