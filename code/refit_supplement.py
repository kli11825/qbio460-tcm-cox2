"""Descriptive curve fits; no claim that labelled replicate columns are independent."""
import json,math
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit
P=Path(__file__).resolve().parent/'outputs'/'followup'/'2026-11-17-cox2-panel-v1'

def curve(logx,bottom,top,log_mid,hill):
 return bottom+(top-bottom)/(1+10**((log_mid-logx)*hill))

def fit(name,rows,published):
 x=np.array([r['concentration_uM'] for r in rows],dtype=float);y=np.array([r['reported_inhibition_percent'] for r in rows],dtype=float)
 result={'compound':name,'concentrations_uM':x.tolist(),'reported_inhibition_percent':y.tolist(),'published_ic50_uM':published,'n_concentrations':len(x)}
 if len(np.unique(x))<5 or not (y.min()<50<y.max()):result['status']='insufficient_concentrations_or_no_50_percent_bracket';return result
 try:
  lx=np.log10(x);params,_=curve_fit(curve,lx,y,p0=[0,100,float(np.median(lx)),1],bounds=([-20,50,float(lx.min()-2),.1],[20,120,float(lx.max()+2),5]),maxfev=50000)
  b,t,m,h=map(float,params)
  if not b<50<t:raise ValueError('fitted curve does not contain 50%')
  ratio=(50-b)/(t-b);value=10**(m+math.log10(ratio/(1-ratio))/h)
  if not x.min()<=value<=x.max():raise ValueError('absolute 50% crossing lies outside tested concentrations')
  result.update(status='fit',ic50_uM=value,relative_difference_from_published=abs(value-published)/published,
                parameters={'bottom':b,'top':t,'log10_midpoint':m,'hill':h},uncertainty='not estimated: replicate independence unresolved; five concentration points and four fitted parameters')
  result['bound_warnings']=[key for key,v,lo,hi in [('bottom',b,-20,20),('top',t,50,120),('hill',h,.1,5)] if min(abs(v-lo),abs(v-hi))<1e-4]
 except Exception as e:result.update(status='fit_failed',error=str(e))
 return result

def main():
 raw=json.loads((P/'supplement_monomer_raw.json').read_text(encoding='utf-8'))
 expected={'Paeoniflorin':23.8,'Albiflorin':53.2,'Glycyrrhizic acid':54.1,'Glycyrrhetinic acid':58.9}
 items=[fit(g['compound'],g['rows'],expected[g['compound']]) for g in raw['groups']]
 items.append(fit('celecoxib',raw['control'],.0287))
 values=[r['values'] for g in raw['groups'] for r in g['rows']]
 exact=sum(abs(v[2]-(v[0]+v[1])/2)<1e-12 for v in values)
 maxdiff=max(abs(v[2]-(v[0]+v[1])/2) for v in values)
 payload={'source_sha256':raw['sha256'],'fits':items,'independence_check':{'rows':len(values),'third_equals_mean_first_two_exact':exact,'max_absolute_difference':maxdiff,
 'interpretation':'The third labelled value closely matches the mean of the first two. This pattern requires clarification; it does not establish why it occurs. Do not treat three columns as independent replicates.'},
 'method':'Unweighted four-parameter fit to reported inhibition percentages; absolute 50% crossing within measured concentrations; no bootstrap CI.'}
 (P/'supplement_curve_review.json').write_text(json.dumps(payload,indent=2),encoding='utf-8')
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 fig,axes=plt.subplots(1,5,figsize=(16,3.5))
 for ax,item in zip(axes,items):
  x=np.array(item['concentrations_uM']);y=np.array(item['reported_inhibition_percent']);ax.scatter(x,y,s=23,label='Reported response')
  if item['status']=='fit':
   q=item['parameters'];xx=np.geomspace(x.min(),x.max(),200);ax.plot(xx,curve(np.log10(xx),q['bottom'],q['top'],q['log10_midpoint'],q['hill']),label='Descriptive fit')
  ax.axhline(50,color='gray',linestyle='--',linewidth=.7);ax.set_xscale('log');ax.set_xticks([x.min(),x.max()],labels=[f'{x.min():g}',f'{x.max():g}']);ax.xaxis.set_minor_formatter(plt.NullFormatter());ax.set_title(item['compound'],fontsize=9);ax.set_xlabel('Concentration (µM)');ax.set_ylabel('Reported inhibition (%)')
 fig.suptitle('2026 supplement: descriptive fits to reported response; independent replicates unresolved',fontsize=10)
 fig.tight_layout();fig.savefig(P/'supplement_curves.png',dpi=150);plt.close(fig)
 print(json.dumps(payload,indent=2))
if __name__=='__main__':main()
