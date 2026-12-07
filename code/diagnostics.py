"""Describe held-out label/chemical distribution shifts without changing models."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import *

def main():
    rows=pd.read_csv(OUT/'sensitivity_splits.csv');f=np.load(OUT/'features.npz',allow_pickle=False)
    index={k:i for i,k in enumerate(f['inchikeys'])};summary={}
    fig,axes=plt.subplots(2,2,figsize=(10,7))
    for line,target in enumerate(TARGETS):
        g=rows[rows.target==target]
        if g.empty:
            for ax in axes[line]:ax.text(.5,.5,'No eligible cohort',ha='center',va='center')
            continue
        parts=['train','validation','test'];data=[g[g.split==s].pIC50.to_numpy() for s in parts]
        axes[line,0].boxplot(data,tick_labels=parts,showfliers=False)
        axes[line,0].set_title(target+' label distributions');axes[line,0].set_ylabel('Reported pIC50 (different assays)')
        trainkeys=sorted(g[g.split=='train'].inchikey.unique());testkeys=sorted(g[g.split=='test'].inchikey.unique())
        a=f['morgan'][[index[k] for k in trainkeys]].astype(np.float32);b=f['morgan'][[index[k] for k in testkeys]].astype(np.float32)
        intersection=b@a.T;union=b.sum(axis=1)[:,None]+a.sum(axis=1)[None,:]-intersection
        maxima=(intersection/np.maximum(union,1)).max(axis=1)
        axes[line,1].hist(maxima,bins=np.linspace(0,1,16),color='#245b86',edgecolor='white')
        axes[line,1].set_title(target+' test chemistry vs training');axes[line,1].set_xlabel('Maximum Morgan Tanimoto');axes[line,1].set_ylabel('Unique test compounds')
        summary[target]={'label_summary':{s:{'rows':len(g[g.split==s]),'median':float(np.median(y)),'std':float(np.std(y)),'range':[float(y.min()),float(y.max())]} for s,y in zip(parts,data)},
                         'test_max_training_tanimoto_median':float(np.median(maxima)),'test_fraction_below_0_3':float(np.mean(maxima<.3)),
                         'interpretation':'Post-evaluation descriptive check only; no split, hyperparameter, or cohort changes based on these diagnostics.'}
    fig.suptitle('Cross-study distribution diagnostics: no claim of assay interchangeability');fig.tight_layout();fig.savefig(OUT/'distribution_diagnostics.png',dpi=160);plt.close(fig)
    write(OUT/'distribution_diagnostics.json',summary)
    print(json.dumps(summary,indent=2),flush=True)
if __name__=='__main__':main()
