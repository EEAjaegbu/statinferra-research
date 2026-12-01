"""Recompute Paper 01 analytical and simulation evidence from archived CSVs."""
from pathlib import Path
import hashlib, json, sys, math
import numpy as np
import pandas as pd
import scipy
from scipy.stats import norm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
out = root / 'results' / 'recomputed'
out.mkdir(parents=True, exist_ok=True)
assert hashlib.md5((root/'app.R').read_bytes()).hexdigest() == 'e9dbd41aff2708ed546b54cefd6ddb23'
log = pd.read_csv(root/'validation/source_validation_checks.csv')
assert len(log)==154 and (log.Status=='PASS').all()
rows=[]
b = pd.read_csv(root/'case_studies/01/data/binomial_probability_data.csv')
support = np.arange(21)
# Independent closed-form calculation, not R's dbinom implementation.
pmf=np.array([math.comb(20,int(k))*.12**int(k)*.88**(20-int(k)) for k in support])
cdf=np.cumsum(pmf)
survival=np.array([sum(pmf[k+1:]) for k in support])
x=b.x.to_numpy(dtype=int)
assert np.array_equal(x,np.arange(8))
for name,ref in [('density',pmf[x]),('cumulative',cdf[x]),('upper_tail',survival[x])]:
    err=np.abs(b[name]-ref); assert np.all(err<1e-12)
    rows.append(dict(case='Binomial',function=name,values=len(err),max_abs_error=float(max(err))))
r=pd.read_csv(root/'case_studies/01/data/CS01_R_Probability_Data.csv')
assert np.array_equal(r.Outcome,support)
np.testing.assert_allclose(r.PMF,pmf,rtol=0,atol=1e-12)
np.testing.assert_allclose(r.CDF,cdf,rtol=0,atol=1e-12)
mu=float(np.dot(support,pmf)); variance=float(np.dot((support-mu)**2,pmf))
assert abs(pmf.sum()-1)<1e-12 and abs(mu-2.4)<1e-12 and abs(variance-2.112)<1e-12
bn={'P(0 <= X <= 4)':sum(pmf[:5]),'P(1 <= X <= 4)':sum(pmf[1:5]),'P(X >= 5)':sum(pmf[5:]),'P(X = 2)':pmf[2],'P(X > 5)':sum(pmf[6:])}
queries=pd.read_csv(root/'case_studies/01/data/CS01_R_Probability_Results.csv')
for _,q in queries.iterrows(): assert abs(q.Probability-bn[q.Event])<1e-12
n=pd.read_csv(root/'case_studies/02/data/normal_probability_data.csv'); z=n.x.to_numpy()
assert len(z)==1799 and np.all(np.diff(z)>0)
for name,ref in [('density',norm.pdf(z)),('cumulative',norm.cdf(z)),('upper_tail',norm.sf(z))]:
    err=np.abs(n[name]-ref); assert np.all(err<1e-12)
    rows.append(dict(case='Standard normal',function=name,values=len(err),max_abs_error=float(max(err))))
normal={'P(-1 <= Z <= 1)':norm.cdf(1)-norm.cdf(-1),'P(-2 <= Z <= 2)':norm.cdf(2)-norm.cdf(-2),'P(-3 <= Z <= 3)':norm.cdf(3)-norm.cdf(-3),'P(Z <= 1)':norm.cdf(1),'P(Z > 2)':norm.sf(2),'P(Z = 0)':0.,'P(-2.5 <= Z <= 2.5)':norm.cdf(2.5)-norm.cdf(-2.5),'Initial upper-tail':norm.sf(-0.99999980961110602)}
# Transcribed interface evidence, distinct from reference calculations.
reported_bn=[91.7281,83.9718,8.2719,27.4034,2.6018]
reported_n=[68.2689,95.4500,99.7300,84.1345,2.2750,0.,98.7581,84.1345]
qrows=[]
for case,refs,reported in [('Binomial',bn,reported_bn),('Standard normal',normal,reported_n)]:
    for (event,p),v in zip(refs.items(),reported):
        assert round(100*p,4)==v
        qrows.append(dict(case=case,event=event,reference_probability=p,interface_percent=v))
pd.DataFrame(qrows).to_csv(out/'probability_queries.csv',index=False)
quant=pd.DataFrame({'probability':[.024,.975],'reference':norm.ppf([.024,.975]),'interface':[-1.977368,1.959964]})
assert np.all(np.round(quant.reference,6)==quant.interface);quant.to_csv(out/'quantiles.csv',index=False)
mc=[]; vals=[]
for file,fn,theta in [('normal_between_450_550.csv',lambda a:(a>=450)&(a<=550),norm.cdf(2.5)-norm.cdf(-2.5)),('normal_at_most_520.csv',lambda a:a<=520,norm.cdf(1))]:
    data=pd.read_csv(root/'monte_carlo/data'/file); a=data.simulated_value.to_numpy();vals.append(a)
    indicator=data.selected_event.astype(str).str.lower().eq('true').to_numpy(); assert len(a)==10000 and np.array_equal(indicator,fn(a))
    phat=indicator.mean();mc.append(dict(file=file,draws=len(a),occurrences=int(indicator.sum()),exact=theta,estimate=phat,error=phat-theta,estimated_mcse=math.sqrt(phat*(1-phat)/len(a)),mean=a.mean(),variance=a.var(ddof=1),sd=a.std(ddof=1),median=np.median(a)))
assert np.array_equal(*vals)
pd.DataFrame(mc).to_csv(out/'normal_monte_carlo.csv',index=False)
report=pd.DataFrame(rows);assert report['values'].sum()==5421;report.to_csv(out/'export_comparison.csv',index=False)
summary={'validation_passes':154,'export_values':5421,'binomial_mass_full':float(pmf.sum()),'binomial_mean':mu,'binomial_variance':variance,'binomial_export_mass':float(pmf[x].sum()),'normal_window_mass':float(norm.cdf(z[-1])-norm.cdf(z[0])),'normal_trapezoidal_integral':float(np.trapezoid(n.density,z)),'python':sys.version.split()[0],'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'matplotlib':matplotlib.__version__}
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
# Regenerated comparison figure; original manuscript image is also archived.
fig,axes=plt.subplots(1,2,figsize=(9,3.7),layout='constrained')
axes[0].bar(support,r.PMF,color='#c4d7e1',label='R reference (0–20)');axes[0].scatter(x,b.density,color='#087f75',s=24,label='Application (0–7)',zorder=3)
axes[1].step(support,r.CDF,where='post',color='#173b55',label='R reference');axes[1].scatter(x,b.cumulative,color='#087f75',s=24,label='Application',zorder=3)
for ax,title,y in zip(axes,['A  Probability mass function','B  Cumulative distribution'],['Probability mass','Cumulative probability']):
    ax.set(title=title,xlabel='Number of exceptions',ylabel=y,xlim=(-.7,20.7));ax.set_xticks([0,4,8,12,16,20]);ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True);ax.legend(frameon=False,fontsize=8);ax.spines[['top','right']].set_visible(False)
axes[1].set_ylim(0,1.04);fig.savefig(out/'Figure_3_regenerated.png',dpi=300);plt.close(fig)
print(report.to_string(index=False)); print(json.dumps(summary,indent=2)); print('PASS: archived data checks; R/browser execution not performed.')
