from pathlib import Path
import json,numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent;QA=HERE/'data';FIG=HERE.parents[1]/'figures'
FIG.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
def save(fig,name):
 fig.savefig(FIG/(name+'.png'),dpi=320,bbox_inches='tight',facecolor='white');fig.savefig(FIG/(name+'.pdf'),bbox_inches='tight');fig.savefig(FIG/(name+'.svg'),bbox_inches='tight');plt.close(fig)

r=pd.read_csv(QA/'r_reference/comparison.csv');t=pd.read_csv(QA/'overhead/runtime_summary.csv')
fig=plt.figure(figsize=(7.2,6.0));gs=fig.add_gridspec(2,2,height_ratios=[1,1]);ax=[fig.add_subplot(gs[0,0]),fig.add_subplot(gs[0,1]),fig.add_subplot(gs[1,:])]
names=['ivw_fixed','ivw_random','egger_t','weighted_median'];labels=['IVW FE','IVW MRE','Egger t','Median']
for j,(field,label) in enumerate([('beta','Direction'),('p','P < 0.05 decision\nagreement')]):
 vals=[]
 for m in names:
  q=r[r.method==m];vals.append(((np.sign(q.beta_python)==np.sign(q.beta_R)) if field=='beta' else ((q.p_python<.05)==(q.p_R<.05))).mean())
 ax[0].bar(np.arange(4)+(j-.5)*.34,vals,width=.33,label=label,color=['#24566f','#c58b2a'][j])
ax[0].set(xticks=range(4),xticklabels=labels,ylim=(0,1.28),ylabel='Fraction agreeing (16 inputs)',title='A  Matched finite-input checks');ax[0].tick_params(axis='x',rotation=25);ax[0].legend(fontsize=8.3,frameon=False,loc='upper center',ncol=2)
w=r[r.method=='weighted_median'].sort_values('pair');ax[1].plot(range(1,17),w.se_ratio,'o',color='#238c87',ms=5);ax[1].axhline(1,color='gray',ls='--',lw=1);ax[1].set(xlabel='Frozen input',ylabel='Python / R bootstrap SE',title='B  Independent bootstrap\n10,000 draws',ylim=(.97,1.03),xticks=[1,4,8,12,16])
for transport,color in [('direct','#24566f'),('stdio','#c58b2a')]:
 q=t[t.transport==transport];ax[2].plot(q.n_snps,q['median']*1000,'o-',label=transport,color=color)
ax[2].set_xscale('log');ax[2].set_yscale('log');ax[2].set(xlabel='Variants',ylabel='Median latency (ms)',title='C  Same-handler invocation cost',xticks=[20,200,2000]);ax[2].set_xticklabels(['20','200','2,000']);ax[2].legend(frameon=False,fontsize=9.5);fig.tight_layout();save(fig,'figure2_validation_sourcev5')

s=pd.read_csv(QA/'simulations/summary.csv');scenarios=['null_effect','true_effect','directional_pleiotropy','balanced_pleiotropy','weak_iv','weak_iv_F_ge_10','few_snps','sample_overlap'];methods=['ivw_fixed','ivw_mre','egger_t','weighted_median','raps_python_fallback']
fig=plt.figure(figsize=(7.2,7.5));gs=fig.add_gridspec(2,2,height_ratios=[1.1,1]);ax=[fig.add_subplot(gs[0,:]),fig.add_subplot(gs[1,0]),fig.add_subplot(gs[1,1])]
grid=s.pivot(index='scenario',columns='method',values='coverage').reindex(index=scenarios,columns=methods)
im=ax[0].imshow(grid.to_numpy(),vmin=0,vmax=1,cmap='Blues',aspect='auto')
for i in range(8):
 for j in range(5):
  v=grid.iloc[i,j];ax[0].text(j,i,'—' if pd.isna(v) else f'{v:.3f}',ha='center',va='center',fontsize=9.5,color='white' if v>.6 else 'black')
ax[0].set(xticks=range(5),xticklabels=['IVW FE','IVW MRE','Egger t','Median','RAPS (Py)'],yticks=range(8),yticklabels=['Null','True effect','Directional','Balanced','Weak + contamination','Weak, F ≥ 10','Few (4) variants','Error correlation 0.6'],title='A  95% interval coverage');ax[0].tick_params(axis='x',rotation=0)
q=s[s.scenario=='null_effect'].set_index('method').loc[methods];ax[1].errorbar(np.arange(5),q.rejection_rate,yerr=[q.rejection_rate-q.rejection_ci_low,q.rejection_ci_high-q.rejection_rate],fmt='o',capsize=3,color='#24566f');ax[1].axhline(.05,color='#b54141',ls='--');ax[1].set(xticks=range(5),xticklabels=['FE','MRE','Egger','Median','RAPS (Py)'],ylim=(0,.09),ylabel='Nominal rejection fraction',title='B  Null rejection\nExact binomial 95% CI');ax[1].tick_params(axis='x',rotation=30)
for j,(scenario,label,color) in enumerate([('weak_iv','Unfiltered, n=1,000','#c58b2a'),('weak_iv_F_ge_10','F ≥ 10, n=887','#24566f')]):
 q=s[(s.scenario==scenario)&s.method.isin(['ivw_fixed','ivw_mre','weighted_median'])].set_index('method').loc[['ivw_fixed','ivw_mre','weighted_median']];ax[2].bar(np.arange(3)+(j-.5)*.34,q.coverage,width=.33,label=label,color=color)
ax[2].axhline(.95,color='gray',ls='--',lw=1);ax[2].set(xticks=range(3),xticklabels=['IVW FE','IVW MRE','Median'],ylim=(0,1.12),ylabel='95% interval coverage',title='C  Weak-instrument\nselection');ax[2].tick_params(axis='x',rotation=25);handles,labels=ax[2].get_legend_handles_labels();fig.legend(handles,labels,frameon=False,fontsize=9.5,loc='lower center',bbox_to_anchor=(.5,.035),ncol=2)
fig.text(.02,0,'RAPS uses the Python fallback, not the R package.\nFiltered arm: ≥2 instruments; 113/1,000 replicates had insufficient instruments.',fontsize=9);fig.tight_layout(rect=(0,.10,1,1));save(fig,'figure3_simulations_sourcev5')

m=json.loads((QA/'molecular/summary.json').read_text())['results'];ld=pd.read_csv(QA/'molecular/ld_grid.csv');pr=pd.read_csv(QA/'molecular/prior_grid.csv')
fig=plt.figure(figsize=(7.2,6.0));gs=fig.add_gridspec(2,2,height_ratios=[.8,1]);ax=[fig.add_subplot(gs[0,:]),fig.add_subplot(gs[1,0]),fig.add_subplot(gs[1,1])]
for i,z in enumerate(m):
 b=z['mr']['primary_beta'];se=z['mr']['primary_se'];ax[0].errorbar(b,1-i,xerr=1.959963984540054*se,fmt='o',capsize=4,color=['#24566f','#238c87'][i]);ax[0].text(b,1-i+.16,f'{z["used_n"]} variants; P={z["mr"]["primary_pval"]:.2g}',ha='center',fontsize=9.5,bbox=dict(facecolor='white',edgecolor='none',pad=1))
ax[0].axvline(0,color='gray',ls='--');ax[0].set(yticks=[1,0],yticklabels=['PCSK9','IL6R'],ylim=(-.5,1.5),xlabel='CHD log-odds per inverse-rank-normal\nprotein unit',title='A  Primary LD-reference MR')
for gene,color in [('PCSK9','#24566f'),('IL6R','#238c87')]:
 for kb,marker,style in [(10000,'o','-'),(500,'s','--')]:
  q=ld[(ld.gene==gene)&(ld.kb==kb)];ax[1].plot(q.r2,q.beta,marker+style,color=color,label=f'{gene}, {kb:,} kb',ms=5,alpha=.85)
ax[1].axhline(0,color='gray',ls='--');ax[1].set_xscale('log');ax[1].set(xlabel='Clumping r² threshold',ylabel='MR estimate',title='B  Pruning sensitivity',xticks=[.001,.01,.05]);ax[1].set_xticklabels(['0.001','0.01','0.05']);ax[1].legend(frameon=False,fontsize=9.5,loc='center right')
for i,z in enumerate(m):
 q=pr[pr.gene==z['gene']]['PP.H4'];base=z['coloc']['PP.H4'];ax[2].hlines(1-i,q.min(),q.max(),color=['#24566f','#238c87'][i],lw=4);ax[2].plot(base,1-i,'o',color='black',ms=6);ax[2].text(.02,1-i+.2,f'{q.min():.3f}–{q.max():.3f}',fontsize=9.5)
ax[2].set(yticks=[1,0],yticklabels=['PCSK9','IL6R'],ylim=(-.5,1.5),xlim=(0,1),xlabel='PP.H4 (45 prior settings)',title='C  Prior sensitivity; dot = primary')
fig.tight_layout();save(fig,'figure4_molecular_sourcev5')
print('Generated three result figures from measured sourcev5 outputs')
