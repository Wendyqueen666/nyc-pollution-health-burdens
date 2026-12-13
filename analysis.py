from pathlib import Path
import json,sys,urllib.request,hashlib
import numpy as np
import pandas as pd
from scipy.stats import t,spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
raw=root/'raw'
out=root/'results'
for f in [raw,out]: f.mkdir(exist_ok=True)
spec={'pm25':(2023,1425),'no2':(2025,1431),'bc':(2024,1428),'ed':(2380,1199),'visits':(2380,1197),'poverty':(103,221)}
base='https://raw.githubusercontent.com/nychealth/EHDP-data/production/'
files=['geography/GeoLookup.csv','geography/UHF42.geojson','indicators/metadata/TimePeriods.json','indicators/metadata/metadata.json','LICENSE']+sorted({f'indicators/data/{i}.json' for i,m in spec.values()})
manifest=[]
for f in files:
 p=raw/Path(f).name
 if '--refresh' in sys.argv or not p.exists():
  p.write_bytes(urllib.request.urlopen(base+f,timeout=60).read())
 manifest.append([p.name,base+f,hashlib.sha256(p.read_bytes()).hexdigest()])
pd.DataFrame(manifest,columns=['file','URL','sha256']).to_csv(out/'sources.csv',index=False)
def read(k):return json.loads((raw/(str(k)+'.json')).read_text())
geo=pd.read_csv(raw/'GeoLookup.csv').query("GeoType=='UHF42'").set_index('GeoID')[['Name','Borough']]
T={z['TimePeriodID']:z['TimePeriod'] for z in read('TimePeriods')}
poll=['pm25','no2','bc']
series=[]
for var,(i,m) in spec.items():
 a=pd.DataFrame(read(i)).query("GeoType=='UHF42' and MeasureID==@m").copy()
 a['year']=a.TimePeriodID.map(T).map(lambda s:2000+int(s[-2:]) if var=='poverty' else int(s))
 series.append(a[a.year.between(2016,2025)].set_index(['GeoID','year']).Value.rename(var))
d=pd.concat(series,axis=1).reset_index().join(geo,on='GeoID').sort_values(['year','GeoID'])
assert len(d)==420 and d[poll].notna().all().all() and not d[d.year<=2023].isna().any().any()
def score(z):
 z=z.copy()
 z['air']=z[poll].rank().mean(axis=1)*100/len(z)
 z['air_hi']=z.air>=z.air.quantile(.75)
 if z.ed.notna().all():
  z['ed_hi']=z.ed>=z.ed.quantile(.75)
  z['both']=z.air_hi&z.ed_hi
  z['group']=np.select([z.both,z.air_hi,z.ed_hi],['Both','Air only','Asthma only'],'Neither')
  z['poverty_hi']=z.poverty>=z.poverty.quantile(.75)
 return z
annual=pd.concat([score(z) for _,z in d.groupby('year')])
annual.to_csv(out/'annual.csv',index=False)
a=annual[annual.year<=2023].copy()
a['both']=a.both.astype(int)
def aggregate(a):
 z=score(a.groupby('GeoID')[poll+['ed','poverty']].mean().join(geo))
 z['visits']=a.groupby('GeoID').visits.sum()
 z['years_both']=a.groupby('GeoID').both.sum()
 return z
z=aggregate(a)
z['air_2025']=annual.query('year==2025').set_index('GeoID').air
z['high_2025']=annual.query('year==2025').set_index('GeoID').air_hi
z['review_order']=z.years_both.rank(method='min',ascending=False).astype(int)
z.sort_values(['review_order','poverty'],ascending=[True,False]).to_csv(out/'neighborhoods.csv')
z.groupby('group').agg(n=('ed','size'),mean_ed=('ed','mean'),mean_poverty=('poverty','mean'),total_visits=('visits','sum')).to_csv(out/'group_means.csv')
s=[]
for period,sub in [('all',a),('exclude2020_21',a[~a.year.isin([2020,2021])]),('early',a[a.year<2020]),('late',a[a.year>2021])]:
 v=aggregate(sub)
 for name,cols in [('index',poll),('pm25',['pm25']),('no2',['no2']),('bc',['bc']),('no_bc',poll[:2]),('no_pm',poll[1:]),('no_no2',poll[::2]),('zscore',poll)]:
  b=v[cols]
  r=((b-b.mean())/b.std()).mean(axis=1) if name=='zscore' else b.rank().mean(axis=1)
  for q in [.7,.75,.8]:
   A=r>=r.quantile(q)
   H=v.ed>=v.ed.quantile(q)
   s.append([period,name,q,A.sum(),H.sum(),(A&H).sum(),(H&~A).sum(),','.join(map(str,v.index[A&H]))])
S=pd.DataFrame(s,columns='period metric cutoff n_air n_ed overlap missed joint_IDs'.split())
S.to_csv(out/'sensitivity.csv',index=False)
# OLS on 42 area means with HC3 uncertainty and leave-one-area-out estimates
rows=[]
for cols in [['air'],['poverty'],['air','poverty']]:
 X=np.column_stack([np.ones(len(z)),z[cols]/10])
 Y=z.ed.to_numpy()
 B=np.linalg.inv(X.T@X)@X.T
 b=B@Y
 e=(Y-X@b)/(1-(X*B.T).sum(1))
 se=np.sqrt(((B*e)**2).sum(axis=1))
 loo=b[:,None]-B*e
 df=len(z)-X.shape[1]
 for j,k in enumerate(['intercept']+cols):
  w=t.ppf(.975,df)*se[j]
  rows.append(['+'.join(cols),k,b[j],se[j],b[j]-w,b[j]+w,2*t.sf(abs(b[j]/se[j]),df),loo[j].min(),loo[j].max()])
R=pd.DataFrame(rows,columns='model term coef HC3_se lo95 hi95 p loo_min loo_max'.split())
R.to_csv(out/'models.csv',index=False)
# Retrospective fixed budget check. No test-period data used to construct rankings.
early=aggregate(a[a.year<=2019])
late=aggregate(a[a.year>=2022])
check=early[['Name','air','poverty','ed']].copy()
check['late_ed']=late.ed
check['late_high']=late.ed_hi
check['combined']=(early.air.rank()+early.poverty.rank())/2
tests=[]
for k in ['air','poverty','combined','ed']:
 order=check.sort_values(k,ascending=False,kind='stable')
 for n in [8,11,14]:
  sub=order.head(n)
  if n==11:check['selected_'+k]=check.index.isin(sub.index)
  tests.append([k,n,sub.late_high.sum(),late.ed_hi.sum(),sub.late_ed.mean(),order.iloc[n-1][k]==order.iloc[n][k]])
C=pd.DataFrame(tests,columns='rule slots hits high_total mean_future_rate boundary_tie'.split())
check.to_csv(out/'screen_detail.csv')
C.to_csv(out/'screen_summary.csv',index=False)
navy='#132e45'
colors={'Both':'#7a3165','Air only':'#27818a','Asthma only':'#de753b','Neither':'#dce5eb'}
plt.rcParams.update({'text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,'font.size':11})
def heading(fig,t1,t2):
 fig.text(.05,.925,t1,weight='bold',fontsize=21)
 fig.text(.05,.865,t2,fontsize=12)
def save(fig,name):
 fig.savefig(out/(name+'.png'),dpi=185)
 plt.close(fig)
fig=plt.figure(figsize=(12,7))
heading(fig,'Where air pollution and asthma burdens overlap','NYC  /  42 neighborhoods  /  2016–2023 averages  /  High means at or above the 75th percentile')
ax=fig.add_axes([.01,.12,.47,.68])
ax.axis('off')
ax.set_aspect(1.32)
for feat in json.loads((raw/'UHF42.geojson').read_text())['features']:
 i=int(feat['properties']['GEOCODE'])
 if not i:continue
 shape=feat['geometry']
 for poly in ([shape['coordinates']] if shape['type']=='Polygon' else shape['coordinates']):
  for j,ring in enumerate(poly):
   ax.fill(*np.array(ring).T,fc='white' if j else colors[z.loc[i,'group']],ec='white',lw=.7)
ax=fig.add_axes([.55,.23,.405,.55])
ax.axvline(z.air.quantile(.75),ls='--',lw=1,c='#7d8b99')
ax.axhline(z.ed.quantile(.75),ls='--',lw=1,c='#7d8b99')
for i,row in z.iterrows():
 ax.scatter(row.air,row.ed,c=colors[row.group],s=77,edgecolor='white',lw=.8,zorder=3)
for i,label,xy in [(107,'Hunts Point – Mott Haven',(11,231)),(211,'Williamsburg – Bushwick',(5,154)),(303,'East Harlem',(19,201))]:
 ax.annotate(label,(z.loc[i,'air'],z.loc[i,'ed']),xytext=xy,fontsize=10,arrowprops=dict(arrowstyle='-',color=navy,lw=.7))
ax.set(xlim=(0,102),ylim=(0,245),xlabel='Three-pollutant score (0–100)',ylabel='Age-adjusted adult asthma ED visits per 10,000')
ax.spines[['top','right']].set_visible(False)
for pos,(k,col) in zip([.06,.25,.47,.73],colors.items()):
 fig.text(pos,.104,'■',color=col,fontsize=16)
 fig.text(pos+.024,.107,f'{k}  ({sum(z.group==k)})')
fig.text(.05,.042,'NYC Health  /  NYCCAS and SPARCS. The score averages neighborhood percentile ranks for PM₂.₅, NO₂ and black carbon.',size=10)
save(fig,'NYC_burden_map')
fig=plt.figure(figsize=(11,6))
heading(fig,'Which communities would an 11-place shortlist reach?','2016–2019 rankings compared with the 11 highest adult asthma ED rates in 2022–2023')
ax=fig.add_axes([.26,.23,.65,.55])
for j,(k,label) in enumerate(zip(['air','combined','poverty','ed'],['Pollution','Pollution + poverty','Poverty','Previous ED rate'])):
 v=int(C.query('rule==@k and slots==11').hits.iloc[0])
 ax.barh(j,11,color='#edf1f4',height=.6)
 ax.barh(j,v,color=['#27818a','#7a3165','#486581',navy][j],height=.6)
 ax.text(-.23,j,label,ha='right',va='center',fontsize=13)
 ax.text(11.2,j,f'{v}/11',va='center',weight='bold',fontsize=14)
ax.invert_yaxis()
ax.axis('off')
fig.text(.05,.13,'Each row uses the same number of places. The combined rule gives equal weight to pollution and poverty ranks.',size=11)
fig.text(.05,.055,'Source  /  NYC Health, NYCCAS, ACS and SPARCS. Retrospective comparison only. No intervention effects were estimated.',size=9.5)
save(fig,'NYC_screening')
fig=plt.figure(figsize=(12,6))
heading(fig,'Repeated overlap in two neighborhoods','Years in the top quarter for both pollution score and adult asthma ED rate  /  2016–2023')
ax=fig.add_axes([.33,.23,.57,.55])
sub=z[z.years_both>0].sort_values('years_both',ascending=False)
for j,(i,r) in enumerate(sub.iterrows()):
 ax.text(-.65,j,r.Name,ha='right',va='center')
 for x,val in enumerate(a[a.GeoID==i].both):
  ax.add_patch(plt.Rectangle((x-.46,j-.43),.92,.86,color=colors['Both'] if val else colors['Neither']))
 ax.text(7.85,j,str(r.years_both)+'/8',weight='bold',va='center')
ax.set(xlim=(-.5,7.5),ylim=(4.5,-.5),xticks=range(8),xticklabels=range(2016,2024),yticks=[])
ax.tick_params(length=0)
for spine in ax.spines.values():spine.set_visible(False)
fig.text(.05,.105,'Purple indicates joint high burden. The other 37 neighborhoods never met both cutoffs in the same year.',size=11)
fig.text(.05,.045,'Source  /  NYC Health, NYCCAS and SPARCS. Annual rankings can differ from rankings based on eight-year averages.',size=10)
save(fig,'NYC_persistence')
import scipy
(root/'requirements.txt').write_text(''.join(f'{m.__name__}=={m.__version__}\n' for m in [np,pd,scipy,matplotlib]))
