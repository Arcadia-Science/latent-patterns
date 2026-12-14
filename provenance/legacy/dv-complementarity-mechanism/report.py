import os
os.environ['MPLCONFIGDIR']='work/dv-complementarity-mechanism/mpl'
from pathlib import Path
import json,hashlib,html
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import PercentFormatter
import arcadia_pycolor as apc
O=Path(__file__).resolve().parents[1];R=O.parents[1];p=json.loads((O/'protocol.json').read_text());beta=p['beta'];sU,sG=p['reference_sd'];cols=apc.gradients.viridis.to_mpl_cmap()(np.array([.08,.45,.78]));plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#243A35','axes.labelcolor':'#243A35','pdf.fonttype':42,'svg.fonttype':'none'})
def dump(n,x):(O/n).write_text(json.dumps(x,indent=2)+'\n')
def save(fig,name,pdf):
 for ext in ['png','pdf','svg']:fig.savefig(O/f'{name}.{ext}',bbox_inches='tight',dpi=170)
 pdf.savefig(fig,bbox_inches='tight');plt.close(fig)
def wilson(k,n):
 z=1.96;q=k/n;v=1+z*z/n;h=z*np.sqrt(q*(1-q)/n+z*z/(4*n*n))/v;c=(q+z*z/(2*n))/v;return max(0.,c-h),min(1.,c+h)
# Summary of frozen tests; primary p-values reported ONLY for the four zero-noise tests.
rows=[];errors=[];full=[]
a=p['architectures'][0];li=int(np.flatnonzero(np.array(a['B'])[:,5])[0]);marker=a['markers'][li]
for seed in p['fresh_seeds']:
 f=O/'fresh'/f'population_{seed}.npz';z=np.load(f);labels=json.loads(str(z['labels']));lod=z['lod'][marker];null=z['null_maxima'];primary=(1+(null[:,:4].max(1)[:,None]>=lod).sum(0))/1000;sensitivity=(1+(null.max(1)[:,None]>=lod).sum(0))/1000;per=(1+(null>=lod).sum(0))/1000
 assert len(labels)==22 and np.isfinite(z['lod']).all()
 errors.append(json.loads(f.with_suffix('.checks.json').read_text()))
 for j,label in enumerate(labels):
  rows.append(dict(seed=seed,**label,LOD=lod[j],primary_p=primary[j] if j<4 else np.nan,sensitivity_p=sensitivity[j],per_panel_p=per[j],primary_detected=int(primary[j]<=.05) if j<4 else np.nan,sensitivity_detected=int(sensitivity[j]<=.05)))
 # Fresh correlation and exact residual variance bookkeeping.
 U,G=z['measurements'].T;res=G-beta*U;expected=np.var(G)+beta*beta*np.var(U)-2*beta*np.cov(U,G,ddof=0)[0,1];assert np.isclose(expected,np.var(res),rtol=1e-10)
 full.append(dict(seed=seed,correlation=np.corrcoef(U,G)[0,1],U_sd=np.std(U,ddof=1),green_sd=np.std(G,ddof=1),residual_sd=np.std(res,ddof=1),residual_fraction=np.var(res)/np.var(G)))
d=pd.DataFrame(rows);d.to_csv(O/'fresh_detection.csv',index=False);pd.DataFrame(full).to_csv(O/'fresh_variance.csv',index=False)
summary=d.groupby(['noise','test'],as_index=False).agg(populations=('seed','count'),sensitivity_detections=('sensitivity_detected','sum'),median_LOD=('LOD','median'),min_LOD=('LOD','min'),max_LOD=('LOD','max'))
summary['rate']=summary.sensitivity_detections/summary.populations
summary[['Wilson_low','Wilson_high']]=np.array([wilson(k,n) for k,n in zip(summary.sensitivity_detections,summary.populations)])
summary.to_csv(O/'sensitivity_summary.csv',index=False)
primary=d[d.noise==0].groupby('test',as_index=False).agg(populations=('seed','count'),detections=('primary_detected','sum'),median_LOD=('LOD','median'))
primary[['Wilson_low','Wilson_high']]=np.array([wilson(k,n) for k,n in zip(primary.detections,primary.populations)]);primary.to_csv(O/'primary_summary.csv',index=False)
# Exact optical decomposition: log E(exp(-W)) = -E(W) + J, W=.45U+.15V.
z=np.load(O/'perturbations.npz');meta=z['metadata'];Y=z['measurements'];diag=z['diagnostics'];J=np.log(Y[:,1])+.45*Y[:,0]+.15*diag[:,1];assert J.min()>-1e-12
rr=[]
for bi in range(24):
 for rep in range(3):
  for h in ([.02,.01] if bi<6 else [.02]):
   for j,name in enumerate(['a','b','k','mu','Du','Dv']):
    ii=np.flatnonzero((meta[:,0]==bi)&(meta[:,1]==rep)&(meta[:,2]==j)&(meta[:,3]==h));assert len(ii)==2;assert list(meta[ii,4])==[-1,1]
    low,high=ii;dy=(Y[high]-Y[low])/(2*h);dv=(diag[high,1]-diag[low,1])/(2*h);dl=(np.log(Y[high,1])-np.log(Y[low,1]))/(2*h);dj=(J[high]-J[low])/(2*h);assert abs(dl-(-.45*dy[0]-.15*dv+dj))<1e-12
    rr.append(dict(background=bi,replicate=rep,step=h,parameter=name,dU=dy[0],dgreen=dy[1],dresidual=dy[1]-beta*dy[0],dmeanV=dv,dloggreen=dl,U_mean_component=-.45*dy[0],V_mean_component=-.15*dv,histogram_component=dj))
r=pd.DataFrame(rr);r.to_csv(O/'parameter_responses.csv',index=False);main=r[r.step==.02]
# First average seeds within each background; backgrounds, not72 seed pairs, are display units.
bg=main.groupby(['background','parameter'],as_index=False).mean(numeric_only=True);bg.to_csv(O/'background_parameter_responses.csv',index=False)
med=bg.groupby('parameter').median(numeric_only=True);med['median_absolute_green_response']=bg.groupby('parameter').dgreen.apply(lambda x:np.median(abs(x)));med['median_absolute_residual_response']=bg.groupby('parameter').dresidual.apply(lambda x:np.median(abs(x)));med['absolute_response_ratio']=med.median_absolute_residual_response/med.median_absolute_green_response;med.to_csv(O/'parameter_response_summary.csv')
half=r[r.step==.01].merge(r[r.step==.02],on=['background','replicate','parameter'],suffixes=('_half','_full'));conv={k:float(np.max(abs(half[k+'_half']-half[k+'_full']))) for k in ['dU','dgreen','dresidual']};dump('finite_difference_check.json',dict(backgrounds=6,max_absolute_derivative_difference=conv,note='Step-size sensitivity of finite differences, not a universal derivative convergence guarantee.'))
# Genotype coefficients of the additive optical identity in historical data.
comp=[]
for aa in p['architectures']:
 ll=int(np.flatnonzero(np.array(aa['B'])[:,5])[0]);mm=aa['markers'][ll]
 for rep in [0,1]:
  zz=np.load(R/'outputs/bayesian-panel-design-v1/validation'/f'{aa["name"]}_{rep}.npz');yy=zz['measurements'][1];u=yy[:,2];v=yy[:,3];g=zz['genotypes'][:,mm].astype(float);lgreen=np.log(yy[:,10]);jj=lgreen+.45*u+.15*v;X=np.c_[np.ones(len(g)),g-1,g==1];coef=np.linalg.lstsq(X,np.c_[lgreen,-.45*u,-.15*v,jj],rcond=None)[0];assert np.max(abs(coef[:,0]-coef[:,1:].sum(1)))<1e-12
  for k,term in enumerate(['log_green','U_mean','V_mean','histogram_gap']):comp.append(dict(architecture=aa['name'],replicate=rep,term=term,additive=coef[1,k],dominance=coef[2,k]))
pd.DataFrame(comp).to_csv(O/'optical_genotype_decomposition.csv',index=False)
points=pd.read_csv(O/'saved_points.csv');geom=pd.read_csv(O/'saved_geometry.csv')
with PdfPages(O/'mechanism_figures.pdf') as pdf:
 fig,axs=plt.subplots(1,3,figsize=(14,4.8));pilot=points[(points.architecture=='independent_1')&(points.replicate==0)]
 for g in range(3):
  q=pilot[pilot.genotype==g];axs[0].scatter(q.U,q.green,s=13,alpha=.55,c=[cols[g]],label=str(g));mu=q[['U','green']].mean().to_numpy();cov=q[['U','green']].cov().to_numpy();val,vec=np.linalg.eigh(cov);order=np.argsort(val)[::-1];val=val[order];vec=vec[:,order];angle=np.degrees(np.arctan2(vec[1,0],vec[0,0]));axs[0].add_patch(Ellipse(mu,2*np.sqrt(val[0]),2*np.sqrt(val[1]),angle=angle,fill=False,color=cols[g],lw=1.7));axs[0].scatter(*mu,s=65,c=[cols[g]],edgecolors='white',zorder=5)
  rng=np.random.default_rng(55+g);axs[1].scatter(g+rng.uniform(-.17,.17,len(q)),q.residual,s=13,alpha=.6,c=[cols[g]]);axs[1].plot([g-.2,g+.2],[q.residual.mean()]*2,c=cols[g],lw=3)
 xx=np.linspace(pilot.U.min(),pilot.U.max(),80);axs[0].plot(xx,pilot.green.mean()+beta*(xx-pilot.U.mean()),color='#455853',ls='--',lw=1)
 axs[0].set(xlabel='Mean U',ylabel='Mean green reflectance',title='Shared variation dominates');axs[0].legend(title='Dv dosage',frameon=False)
 axs[1].set(xlabel='Dv genotype dosage',ylabel='Green − β × mean U',title='A frozen adjustment reveals separation',xticks=[0,1,2])
 order=['U','green','joint','residual'];labels=['Mean U','Green','Joint pair','Frozen\nadjustment']
 for k,t in enumerate(order):
  vals=d[(d.noise==0)&(d.test==t)].LOD;axs[2].scatter(np.repeat(k,len(vals)),vals,s=22,c='#638E88',alpha=.7);axs[2].plot([k-.22,k+.22],[vals.median()]*2,c='#243A35',lw=3)
 axs[2].set(xticks=range(4),xticklabels=labels,ylabel='Dv association LOD',title='Ten fresh populations');axs[2].grid(axis='y',alpha=.2)
 fig.suptitle('A second measurement can account for shared biological variation',fontsize=17,x=.065,ha='left');fig.text(.065,.01,'Left and middle: selected pilot, n=250; ellipses show one within-genotype covariance SD, not confidence regions.\nRight: fresh-population scores; significance is calibrated separately and cannot be read from a shared LOD cutoff.',fontsize=9);fig.subplots_adjust(left=.065,right=.985,bottom=.22,top=.80,wspace=.38);save(fig,'01_geometry_and_fresh_scores',pdf)
 fig,axs=plt.subplots(1,2,figsize=(12,5.6));names=['a','b','k','mu','Du','Dv'];display=['a','b','k','μ','Dᵤ','Dᵥ']
 for j,name in enumerate(names):
  t=bg[bg.parameter==name];x=.02*t.dU/sU;y=.02*t.dgreen/sG;axs[0].scatter(x,y,s=12,alpha=.25,color=plt.cm.tab10(j));mx=x.median();my=y.median();axs[0].annotate('',xy=(mx,my),xytext=(0,0),arrowprops={'arrowstyle':'->','lw':2,'color':plt.cm.tab10(j)});axs[0].annotate(display[j],(mx,my),xytext=({'a':(12,5),'Du':(-27,-10),'k':(9,7),'Dv':(8,10)}.get(name,(5,5))),textcoords='offset points',color=plt.cm.tab10(j),fontweight='bold')
 axs[0].axhline(0,color='#ddd');axs[0].axvline(0,color='#ddd');axs[0].set(xlabel='Change in mean U / pilot SD',ylabel='Change in green reflectance / pilot SD',title='Parameter interventions move measurements differently')
 for j,name in enumerate(names):
  t=bg[bg.parameter==name];x=.02*t.dgreen/sG;y=.02*t.dresidual/sG;axs[1].scatter(j-.13+np.linspace(-.06,.06,len(x)),x,s=12,color=cols[0],alpha=.35);axs[1].scatter(j+.13+np.linspace(-.06,.06,len(y)),y,s=12,color=cols[2],alpha=.35);axs[1].plot([j-.23,j-.03],[x.median()]*2,c=cols[0],lw=3);axs[1].plot([j+.03,j+.23],[y.median()]*2,c=cols[2],lw=3)
 axs[1].plot([],[],c=cols[0],lw=3,label='Green alone');axs[1].plot([],[],c=cols[2],lw=3,label='Frozen adjustment');axs[1].legend(frameon=False);axs[1].axhline(0,c='#bbb',lw=1);axs[1].set(xticks=range(6),xticklabels=display,ylabel='Response / pilot SD of green',title='Adjustment suppresses b and μ variation')
 fig.suptitle('Controlled parameter perturbations support the mechanism',x=.07,ha='left',fontsize=17);fig.text(.07,.015,'Central finite differences for ±0.02 log-parameter changes, shown as a +0.02 change. Dots: 24 biological backgrounds,\neach averaging three shared-noise realizations. All developments end at t=120; kinetics-dependent initialization is included.',fontsize=9);fig.subplots_adjust(left=.07,right=.98,bottom=.20,top=.80,wspace=.30);save(fig,'02_parameter_interventions',pdf)
 fig,axs=plt.subplots(1,2,figsize=(11,5.4));v=primary.set_index('test').loc[order];rates=v.detections/10;axs[0].bar(range(4),rates,color=[cols[0],cols[0],cols[1],cols[2]],width=.65);axs[0].errorbar(range(4),rates,yerr=np.array([rates-v.Wilson_low,v.Wilson_high-rates]),fmt='none',c='#243A35',capsize=4)
 for j,k in enumerate(v.detections):axs[0].text(j,k/10+.045,f'{int(k)}/10',ha='center')
 axs[0].set(xticks=range(4),xticklabels=labels,ylim=(0,1.08),ylabel='Populations detecting Dv',title='Independent validation of the frozen adjustment');axs[0].yaxis.set_major_formatter(PercentFormatter(1))
 for t,color,label in [('joint',cols[1],'Joint pair'),('residual',cols[2],'Frozen adjustment'),('green',cols[0],'Green alone')]:
  q=summary[(summary.noise>=0)&(summary.test==t)];axs[1].plot(q.noise,q.rate,marker='o',lw=2,c=color,label=label)
 axs[1].set(xlabel='Added mean-U error SD / pilot mean-U SD',ylabel='Populations detecting Dv',ylim=(0,1.08),title='The benefit depends on reliable mean-U readings');axs[1].yaxis.set_major_formatter(PercentFormatter(1));axs[1].legend(frameon=False);axs[1].grid(axis='y',alpha=.2)
 fig.suptitle('Complementarity replicates—and breaks under acquisition error',x=.07,ha='left',fontsize=17);fig.text(.07,.015,'Left: genome × four primary tests; pointwise Wilson intervals across ten populations. Right: stricter genome × all 22 tests.\nNoise0 therefore has different counts across panels. Each population has n=250; noise conditions are paired, not independent samples.',fontsize=9);fig.subplots_adjust(left=.07,right=.98,bottom=.22,top=.80,wspace=.3);save(fig,'03_validation_and_noise',pdf)
 fig,axs=plt.subplots(1,2,figsize=(12,5.2));components=['U_mean_component','V_mean_component','histogram_component'];cl=[cols[0],cols[1],cols[2]]
 for j,name in enumerate(names):
  for k,cc in enumerate(components):axs[0].bar(j+(k-1)*.23,med.loc[name,cc],width=.22,color=cl[k],label=['Mean U contribution','Mean V contribution','Joint-histogram contribution'][k] if j==0 else None)
 axs[0].set(xticks=range(6),xticklabels=display,ylabel='Median local response per log-parameter unit',title='How green reflectance responds');axs[0].axhline(0,c='#aaa',lw=1);axs[0].legend(frameon=False,fontsize=8)
 for j,aa in enumerate(p['architectures']):
  q=geom[geom.architecture==aa['name']];axs[1].scatter(np.repeat(j,len(q)),q.residual_R2,s=55,color=cols[2]);axs[1].scatter(np.repeat(j,len(q))-.12,q.green_R2,s=35,color=cols[0]);axs[1].plot([j-.2,j+.2],[q.residual_R2.mean()]*2,c=cols[2],lw=2)
 axs[1].set(xticks=range(3),xticklabels=['Architecture 1','Architecture 2','Architecture 3'],ylim=(0,1),ylabel='Fraction explained by Dv genotype',title='Transfer varies across saved architectures');axs[1].yaxis.set_major_formatter(PercentFormatter(1));axs[1].plot([],[],marker='o',c=cols[2],ls='',label='Frozen adjustment');axs[1].plot([],[],marker='o',c=cols[0],ls='',label='Green');axs[1].legend(frameon=False)
 fig.suptitle('Biological channels and limits of transfer',x=.07,ha='left',fontsize=17);fig.text(.07,.012,'Optical identity is exact: log(mean green) = −0.45 mean U −0.15 mean V + joint-histogram gap. Components sum per intervention;\nseparate medians need not sum. Right: retrospective saved populations; effect sizes differ. These are descriptive genotype fits.',fontsize=9);fig.subplots_adjust(left=.07,right=.98,bottom=.20,top=.80,wspace=.28);save(fig,'04_optical_channels_and_transfer',pdf)
maxerr=max(max(v for k,v in q.items() if 'error' in k) for q in errors)
for f,h in p['source_hashes'].items():assert hashlib.sha256((R/f).read_bytes()).hexdigest()==h
freshvar=pd.DataFrame(full)
text=f'''DV COMPLEMENTARITY MECHANISM STUDY

Main finding
Mean U acts as a biological reference for interpreting green reflectance in this architecture. Their strong shared trend obscures a Dv-associated difference that is clearer after adjustment. This interpretation is supported by controlled parameter interventions and new population-level discovery tests; it is not a Dv-specific biochemical assay.

What was frozen
The previously selected pair is mean U + mean green reflectance. The pilot alone fitted beta={beta:.12f}. The adjusted measurement is green - beta*mean U. Because beta is negative, this adds approximately {abs(beta):.5f} times mean U to green. Fitting used no genotype labels, but selection of this pair was informed by earlier mapping; the design is not architecture blind. The coefficient, ten new seeds, intervention design, noise levels and calibration were locked before new outcomes.

Saved geometry
Six saved populations from three independent-effect architectures have correlations {geom['corr'].min():.4f} to {geom['corr'].max():.4f}. Pilot Dv genotype R2 is {geom.iloc[0].U_R2:.4f} for mean U, {geom.iloc[0].green_R2:.4f} for green and {geom.iloc[0].residual_R2:.4f} for the adjustment. The pilot adjustment leaves {100*geom.iloc[0].remaining_variance_fraction:.2f}% of green variance. These are in-sample genotype-mean fits, not heritability or proofs of information loss. A singleton failing its test does not imply no genetic signal.

Fresh validation
Ten new populations of n=250 repeat independent architecture1. Dv detection under the shared genome-by-four-primary-test threshold is mean U 0/10, green 0/10, joint pair 7/10 and frozen adjustment 6/10. The pilot coefficient is never refitted in these populations. Joint testing still fits genotype effects within each population, as ordinary mapping does. Ten populations give coarse power estimates; pointwise Wilson intervals are supplied. Success in 7/10 is not a claim of uniformly high power. This validates one architecture, not ten independent architecture draws.

Controlled mechanism
24 pilot parameter backgrounds × three initial-noise realizations were perturbed ±0.02 in each log parameter; six backgrounds also used ±0.01. There were1080 paired-intervention developments, plus24 half-time-step checks. Reinitialization preserves relative random draws around each parameter-specific homogeneous state, so these are developmental parameter interventions, not acute endpoint perturbations. Changes in b and mu largely follow the shared U–green trend. Dv affects green with almost no mean-U change. Median absolute adjusted response relative to green-alone response is {med.loc['b','absolute_response_ratio']:.3f} for b, {med.loc['mu','absolute_response_ratio']:.3f} for mu, and {med.loc['Dv','absolute_response_ratio']:.3f} for Dv. Du and k effects also remain: the contrast is not locus specific.

Physical interpretation
No-flux integration gives d(meanU+meanV)/dt=a+b-mu*meanU. Only at steady state does meanU=(a+b)/mu. Finite-age interventions empirically show little diffusion dependence of meanU here; no universal equilibrium assumption is needed. The toy green measurement is mean(exp(-0.45U-0.15V)). Its log equals -0.45meanU-0.15meanV+J, where J is the log-moment-generating correction for the centered joint concentration distribution, nonnegative by Jensen. The decomposition reports coupled mean and distributional channels, not independent variance components or exclusively spatial arrangement. Joint shuffling preserves these histogram quantities.

Breakdown
With the stricter genome-by-all22-tests calibration, zero-noise joint and adjustment detection are6/10 and5/10. Added mean-U Gaussian error of0.1 pilot SD reduces them to4/10 and3/10; at0.25 pilot SD both are0/10. All primary green measurements remain unchanged across noise conditions. The shuffled-U joint and adjusted controls each detect0/10. Noise levels are a coarse frozen grid, not an estimated biological threshold. Shuffling is a negative control that destroys organism-level alignment, not a realistic assay. No noise was added to green and no clipping was applied. The strong anticorrelation makes the useful contrast small relative to either raw measurement, so modest independent reference error can swamp it.

Limits
The result is a demonstration of background adjustment/correlated-trait complementarity, not new multivariate theory, an epistasis test, formal synergy, or proof of exact measurement insufficiency. The pair was selected historically; the first geometry figures are retrospective. Controlled perturbations are conditional on24 pilot backgrounds. The fresh tests cover one mechanism, domain, age and architecture. Other genetic architectures were examined only in the saved retrospective comparison; no new controlled architecture-change test was run. Do not attribute gains to removal of every nuisance effect. Different tests have different degrees of freedom and calibrated thresholds. Primary4 and sensitivity22 comparisons must not be mixed.

Validation
Reproduction of ten stored two-assay observations agrees to numerical precision. Every fresh mapping includes direct-regression checks; maximum discrepancy {maxerr:.3g}. Source hashes remained unchanged after protocol lock. Halving the finite-difference step preserved the main pattern in the six checked backgrounds, but individual response estimates changed by up to0.0203 in adjusted-readout units per log-parameter unit; these are finite-perturbation responses, not certified infinitesimal sensitivities. Halving the integration step changed the24 checked observations by at most4.75e-7. Detailed checks are separate files. Saved genotypes and parameters, full genome scores and999 null maxima are retained. Frozen residual variance identity and optical decomposition agree numerically. Three-dimensional tissue biology and real green-light optics are not modeled.
'''
(O/'RESULTS.txt').write_text(text)
def tab(df):return df.to_html(index=False,border=0,float_format=lambda x:f'{x:.4g}')
body='<h1>Why mean U helps reveal a diffusion locus</h1><p class="lead">A second measurement can account for shared biological variation—and its value depends on measurement precision.</p>'
for block in text.split('\n\n')[1:]:
 lines=block.split('\n');body+='<h2>'+html.escape(lines[0])+'</h2><p>'+html.escape(' '.join(lines[1:]))+'</p>'
body+='<h2>Primary discovery results</h2>'+tab(primary)+'<h2>Noise and shuffle controls</h2>'+tab(summary)
for n in ['01_geometry_and_fresh_scores','02_parameter_interventions','03_validation_and_noise','04_optical_channels_and_transfer']:body+='<h2>'+n[3:].replace('_',' ').capitalize()+'</h2><img src="'+n+'.svg" style="width:100%">'
body+='<h2>Files</h2><p><a href="mechanism_figures.pdf">Four-figure vector PDF</a> · <a href="protocol.json">Frozen protocol</a> · <a href="RESULTS.txt">Results text</a> · <a href="parameter_response_summary.csv">Parameter responses</a> · <a href="primary_summary.csv">Primary rates</a> · <a href="sensitivity_summary.csv">Sensitivity rates</a></p>'
(O/'report.html').write_text('<!doctype html><html><head><meta charset="utf-8"><title>Dv assay complementarity mechanism</title><style>body{font-family:system-ui;max-width:1200px;margin:40px auto;padding:0 24px;color:#243a35;line-height:1.6}h1{font-size:36px}.lead{font-size:22px}h2{margin-top:36px}table{border-collapse:collapse;font-size:14px}td,th{padding:9px;border-bottom:1px solid #ddd}a{color:#296b7b}</style></head><body>'+body+'</body></html>')
dump('audit.json',dict(fresh_populations=10,fresh_developments=2500,intervention_developments=len(Y),direct_LOD_max_error=maxerr,source_hashes_verified=True,optical_identity_checked=True,residual_variance_identity_checked=True,minimum_Jensen_gap=float(J.min()),primary_test_count=4,sensitivity_test_count=22))
print(primary.to_string(index=False));print(med[['dU','dgreen','dresidual','absolute_response_ratio']].to_string());print('REPORT COMPLETE')
