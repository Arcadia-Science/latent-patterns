#!/usr/bin/env python3
"""Observation-model benchmark: identical biology, different measurements.

python measurement_benchmark.py --replicates 20 --out measurement-study
Requires the original data/ and the supplied simulate_population module.
"""
import argparse
import csv
import json
import time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import numpy as np
from PIL import Image,ImageDraw,ImageFont
from simulate_population import (ROOT,CAUSAL,PARAMS,geometry,genome,parameters,
                                 build_solver,run_one,scan,write_csv)

# Predeclared observer definitions; no genotype or QTL results select these.
# Optical model is an ideal independent absorbing layer, NOT real skin optics.
WAVELENGTHS=np.array([450.,550.,650.])
EXTINCTION=np.array([[.9,.05],[.45,.15],[.12,.55]]) # columns U,V
DENSE_TIMES=np.arange(0.,121.,5.)
TRAITS=[]
def spec(name,label,family,definition):
    TRAITS.append(dict(name=name,label=label,family=family,definition=definition))
spec('expression_u','U expression','Reference','Relative production driver of U')
spec('expression_v','V expression','Reference','Relative production driver of V')
spec('mean_u','Mean U','Bulk chemistry','Whole-organism mean U at t=120')
spec('mean_v','Mean V','Bulk chemistry','Whole-organism mean V at t=120')
spec('u_cv','U contrast','Spatial chemistry','Spatial SD(U)/mean(U) at t=120')
spec('u_moran1','U spatial correlation, lag 1','Spatial chemistry','Moran I on internal orthogonal pairs one lattice spacing apart')
spec('u_moran4','U spatial correlation, lag 4','Spatial chemistry','Moran I on internal orthogonal pairs four lattice spacings apart')
spec('linear_u_reflectance','Linear U reflectance','Whole-body optics','Mean of 0.8-0.1*U, a calibrated affine control with no clipping')
spec('nonlinear_u_reflectance','Nonlinear U reflectance','Whole-body optics','Mean of exp(-0.8*U), a single-species nonlinear optical control')
for band in ['blue','green','red']:
    spec('mean_'+band,band.title()+' reflectance','Whole-body optics','Mean local reflectance in the '+band+' model band')
spec('brightness','Average brightness','Whole-body optics','Equal-weight average of whole-body blue, green, red reflectance')
spec('red_blue_index','Red–blue index','Whole-body optics','(mean_red-mean_blue)/(mean_red+mean_blue)')
spec('dark_category','Dark / light','Coarse category','1 if average brightness <0.55, else 0; fixed cutoff')
spec('spotted_category','Spotted / unspotted','Coarse category','1 if native blue-reflectance CV >0.15, else 0; fixed cutoff')
for size in [40,10,5,1]:
    spec(f'optical_cv_{size}',f'Image contrast, {size}×{size}','Spatial optics',f'Area-weighted blue-reflectance CV after exact block averaging to {size}×{size}')
for size in [40,10,5]:
    for sigma in [.05,.15]:
        spec(f'optical_cv_{size}_noise{int(sigma*100):02}',f'{size}×{size} contrast, noise {sigma:g}','Noisy spatial optics',f'Blue reflectance at {size}×{size}, Gaussian detector noise SD {sigma}, clipped to [0,1], area-weighted CV')
spec('noisy_blue','Noisy bulk blue','Noisy bulk optics','Log-normal gain with log SD 0.15, Gaussian noise SD 0.03, clipping to [0,1]')
spec('noisy_brightness','Noisy bulk brightness','Noisy bulk optics','Average three noisy bulk channels; shared gain, independent channel noise')
spec('single_point_blue','Single-point blue','Local optics','Blue reflectance at grid coordinate (20,20)')
spec('early_u_cv','U contrast at t=20','Developmental timing','Spatial U CV at the original early snapshot')
spec('late_change_rms','Late field change','Developmental timing','RMS change in both chemicals between t=115 and t=120')
spec('contrast_time_average','Time-averaged U contrast','Developmental timing','Trapezoid integral of U CV over t=0..120, divided by 120; samples every 5 units')
spec('restricted_onset_delay','Restricted onset delay','Developmental timing','First sampled U CV >=0.1; assigned 120 if not observed by 120, a restricted/censored score')
spec('pattern_by40','Pattern present by t=40','Developmental timing','1 if any U CV sample >=0.1 at t<=40, else 0')
spec('shuffled_moran1','Shuffled spatial correlation','Shuffle control','Moran I after jointly shuffling U,V locations within each organism')
spec('shuffled_optical_cv','Shuffled image contrast','Shuffle control','Native blue-reflectance CV after joint spatial shuffle; histogram invariant')
spec('shuffled_mean_blue','Shuffled bulk blue','Shuffle control','Mean blue reflectance after joint spatial shuffle; histogram invariant')
NAMES=[r['name'] for r in TRAITS]

def optical(u,v):
    return np.exp(-(u[...,None]*EXTINCTION[:,0]+v[...,None]*EXTINCTION[:,1]))

def pairs(mask,lag):
    index=np.full(mask.shape,-1,int);index[mask]=np.arange(mask.sum())
    out=[]
    for axis in [0,1]:
        a=index[:-lag,:] if axis==0 else index[:,:-lag]
        b=index[lag:,:] if axis==0 else index[:,lag:]
        valid=(a>=0)&(b>=0);out.append(np.array([a[valid],b[valid]]))
    return np.concatenate(out,axis=1)

def moran(values,pair):
    z=values-values.mean(1,keepdims=True);variance=np.mean(z*z,axis=1)
    covariance=np.mean(z[:,pair[0]]*z[:,pair[1]],axis=1)
    # Extremely uniform fields have no usable correlation phenotype. Explicit
    # zero denotes the predeclared 'no spatial signal' composite, not an
    # imputed missing wavelength.
    return np.divide(covariance,variance,out=np.zeros(len(z)),where=variance>1e-14)

def bin_image(values,mask,resolution):
    n=len(values);size=mask.shape[0];block=size//resolution
    assert size%resolution==0
    image=np.zeros((n,size,size));image[:,mask]=values
    sums=image.reshape(n,resolution,block,resolution,block).sum(axis=(2,4))
    counts=mask.reshape(resolution,block,resolution,block).sum(axis=(1,3))
    valid=counts>0
    return sums[:,valid]/counts[valid],counts[valid].astype(float)

def weighted_cv(values,weights):
    weights=weights/weights.sum();mean=values@weights
    variance=np.square(values-mean[:,None])@weights
    return np.sqrt(variance)/mean

def observe(fields,mask,expression,cv_history,seed,return_checks=False):
    """Gene-blind: receives concentrations and measured expression only."""
    n=len(fields);u=fields[:,-1,0][:,mask].astype(float);v=fields[:,-1,1][:,mask].astype(float)
    rng=np.random.default_rng(np.random.SeedSequence([seed,50]))
    reflect=optical(u,v);means=reflect.mean(1);blue=reflect[:,:,0]
    measurements=dict(expression_u=expression[:,0],expression_v=expression[:,1],
        mean_u=u.mean(1),mean_v=v.mean(1),u_cv=u.std(1)/u.mean(1),
        u_moran1=moran(u,pairs(mask,1)),u_moran4=moran(u,pairs(mask,4)),
        linear_u_reflectance=(.8-.1*u).mean(1),nonlinear_u_reflectance=np.exp(-.8*u).mean(1),
        mean_blue=means[:,0],mean_green=means[:,1],mean_red=means[:,2],brightness=means.mean(1),
        red_blue_index=(means[:,2]-means[:,0])/(means[:,2]+means[:,0]))
    measurements['dark_category']=(measurements['brightness']<.55).astype(float)
    measurements['spotted_category']=(blue.std(1)/blue.mean(1)>.15).astype(float)
    bin_checks={}
    for resolution in [40,10,5,1]:
        values,weights=bin_image(blue,mask,resolution)
        measurements[f'optical_cv_{resolution}']=weighted_cv(values,weights)
        bin_checks[str(resolution)]=float(np.max(abs(values@(weights/weights.sum())-blue.mean(1))))
        if resolution>1:
            # Paired noise realization across noise amplitudes within a resolution.
            epsilon=rng.normal(size=values.shape)
            for sigma in [.05,.15]:
                measured=np.clip(values+sigma*epsilon,0,1)
                measurements[f'optical_cv_{resolution}_noise{int(sigma*100):02}']=weighted_cv(measured,weights)
    gain=np.exp(rng.normal(-.15**2/2,.15,(n,1)))
    noisy=np.clip(gain*means+rng.normal(0,.03,(n,3)),0,1)
    measurements['noisy_blue']=noisy[:,0];measurements['noisy_brightness']=noisy.mean(1)
    center=np.flatnonzero(mask)[np.argmin(np.sum((np.argwhere(mask)-20)**2,axis=1))]
    measurements['single_point_blue']=optical(fields[:,-1,0].reshape(n,-1)[:,center],fields[:,-1,1].reshape(n,-1)[:,center])[:,0]
    early=fields[:,1,0][:,mask].astype(float)
    measurements['early_u_cv']=early.std(1)/early.mean(1)
    measurements['late_change_rms']=np.sqrt(np.nanmean(np.square(fields[:,-1].astype(float)-fields[:,-2]),axis=(1,2,3)))
    measurements['contrast_time_average']=np.sum((cv_history[:,1:]+cv_history[:,:-1])*.5*np.diff(DENSE_TIMES),axis=1)/120
    crossing=cv_history>=.1;event=crossing.any(1)
    onset=np.where(event,DENSE_TIMES[crossing.argmax(1)],120.)
    measurements['restricted_onset_delay']=onset
    measurements['pattern_by40']=crossing[:,DENSE_TIMES<=40].any(1).astype(float)
    # One permutation per organism, applied jointly to the two species.
    shuffled_u=np.empty_like(u);shuffled_v=np.empty_like(v)
    for i in range(n):
        perm=rng.permutation(u.shape[1]);shuffled_u[i]=u[i,perm];shuffled_v[i]=v[i,perm]
    shuffled_blue=optical(shuffled_u,shuffled_v)[:,:,0]
    measurements['shuffled_moran1']=moran(shuffled_u,pairs(mask,1))
    measurements['shuffled_optical_cv']=shuffled_blue.std(1)/shuffled_blue.mean(1)
    measurements['shuffled_mean_blue']=shuffled_blue.mean(1)
    Y=np.column_stack([measurements[name] for name in NAMES])
    assert np.all(np.isfinite(Y))
    assert u.max()<8 # affine optical control stays nonnegative for these runs
    checks=dict(max_bulk_difference_after_shuffle=float(np.max(abs(measurements['shuffled_mean_blue']-measurements['mean_blue']))),
      max_contrast_difference_after_shuffle=float(np.max(abs(measurements['shuffled_optical_cv']-measurements['optical_cv_40']))),
      max_block_mean_errors=bin_checks,events_observed=int(event.sum()),
      mean_original_moran1=float(measurements['u_moran1'].mean()),
      mean_shuffled_moran1=float(measurements['shuffled_moran1'].mean()))
    assert checks['max_bulk_difference_after_shuffle']<1e-12
    assert checks['max_contrast_difference_after_shuffle']<1e-12
    assert max(bin_checks.values())<1e-12
    return Y,checks

def develop(p,mask,nbr,seed,workers,retain_endpoints=True):
    fn=build_solver();n=len(p)
    histories=np.empty((n,len(DENSE_TIMES)))
    fields=np.empty((n,4,2,*mask.shape),np.float32)
    keep=[0,4,23,24]
    def one(i):
        f=run_one(fn,p[i],mask,nbr,DENSE_TIMES,seed,i)
        u=f[:,0][:,mask].astype(float)
        return i,f[keep],u.std(1)/u.mean(1)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i,f,cv in pool.map(one,range(n)):
            fields[i]=f;histories[i]=cv
    return fields,histories

def analyze(g,Y,permutations,seed,out,baseline=False):
    out.mkdir(parents=True,exist_ok=True)
    # A truly constant observation (one-pixel contrast) is uninformative.
    variable=np.std(Y,axis=0)>1e-10
    scores,maxima,threshold=scan(g,Y[:,variable],permutations,seed)
    lod=np.full((1000,len(NAMES)),np.nan);lod[:,variable]=scores
    true_markers=[q['marker'] for q in CAUSAL]
    at_causal=lod[true_markers].T
    detected=(at_causal>=threshold)&np.isfinite(at_causal)
    near=np.empty_like(at_causal)
    for j,m in enumerate(true_markers):near[:,j]=np.max(lod[m-5:m+6],axis=0)
    null_indices=np.array([i for i in range(1000) if i//100 in [1,3,5,7]])
    null_positive=np.any(scores[null_indices]>=threshold)
    result=dict(seed=seed,individuals=len(g),permutations=permutations,
        informative_traits=int(variable.sum()),constant_traits=[NAMES[i] for i in np.flatnonzero(~variable)],
        threshold=threshold,causal_LOD=at_causal.tolist(),detected=detected.astype(int).tolist(),
        null_chromosome_positive=bool(null_positive))
    np.savez_compressed(out/'analysis.npz',genotypes=g,measurements=Y,lod=lod,
        informative=variable,permutation_maxima=maxima,causal_detected=detected,
        near_causal_max_lod=near,traits=np.array(NAMES))
    if baseline:
        write_csv(out/'measurements.csv',['individual_id',*NAMES],([f'F2_{i+1:04}',*Y[i]] for i in range(len(g))))
        write_csv(out/'qtl_scan.csv',['marker_id','chromosome','position_cM',*NAMES],
            ([f'chr{i//100+1:02}_m{i%100+1:03}',i//100+1,i%100,*lod[i]] for i in range(1000)))
        rows=[]
        for t,name in enumerate(NAMES):
            for j,q in enumerate(CAUSAL):
                rows.append([name,q['parameter'],f'chr{q["marker"]//100+1:02}_m{q["marker"]%100+1:03}',at_causal[t,j],near[t,j],int(detected[t,j]),threshold])
        write_csv(out/'causal_recovery.csv',['trait','causal_parameter','causal_marker','LOD_at_causal','max_LOD_within_5cM','detected_at_causal','joint_threshold'],rows)
    # JSON null, rather than non-standard NaN, for constant-trait results.
    result['causal_LOD']=[[float(x) if np.isfinite(x) else None for x in row] for row in at_causal]
    (out/'summary.json').write_text(json.dumps(result,indent=2))
    return result

def wilson(k,n):
    z=1.959963984540054;p=k/n;d=1+z*z/n
    center=(p+z*z/(2*n))/d
    half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return max(0.,center-half),min(1.,center+half)

def observation_preview(fields,mask,path):
    n=len(fields);u=fields[:,-1,0][:,mask];cv=u.std(1)/u.mean(1)
    # Predeclared illustrative selection: nearest to 80th percentile of contrast,
    # never selected for the QTL result. Figures use original population only.
    i=int(np.argmin(abs(cv-np.quantile(cv,.8))));U=fields[i,-1,0][mask];V=fields[i,-1,1][mask]
    blue=optical(U,V)[:,0];rng=np.random.default_rng(517)
    cases=[('Native image',blue),('5 × 5 image',None),('Shuffled image',blue[rng.permutation(len(blue))]),
           ('Noisy native image',np.clip(blue+rng.normal(0,.15,len(blue)),0,1))]
    coarse,w=bin_image(blue[None,:],mask,5)
    grid=np.full((5,5),np.nan);counts=mask.reshape(5,8,5,8).sum((1,3));grid[counts>0]=coarse[0]
    cases[1]=(cases[1][0],np.repeat(np.repeat(grid,8,axis=0),8,axis=1)[mask])
    try:font=ImageFont.truetype('/System/Library/Fonts/Helvetica.ttc',20)
    except OSError:font=ImageFont.load_default()
    width=260;im=Image.new('RGB',(width*4,330),(255,255,255));draw=ImageDraw.Draw(im)
    for j,(label,values) in enumerate(cases):
        tile=np.full((*mask.shape,3),255,np.uint8);gray=(values*255).astype(np.uint8)
        tile[mask]=gray[:,None]
        im.paste(Image.fromarray(tile).resize((240,240),Image.Resampling.NEAREST),(j*width+10,35))
        draw.text((j*width+12,8),label,font=font,fill=(20,30,40))
        draw.text((j*width+12,285),f'Mean {values.mean():.3f}   CV {values.std()/values.mean():.3f}',font=font,fill=(20,30,40))
    im.save(path)
    return dict(individual_id=f'F2_{i+1:04}',observation='450 nm toy reflectance',selection='nearest 80th percentile U CV')

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--replicates',type=int,default=20)
    ap.add_argument('--baseline-permutations',type=int,default=1000)
    ap.add_argument('--replicate-permutations',type=int,default=250)
    ap.add_argument('--workers',type=int,default=4)
    ap.add_argument('--out',type=Path,default=ROOT/'measurement-study')
    args=ap.parse_args()
    if args.replicates<1 or args.baseline_permutations<20 or args.replicate_permutations<20:ap.error('Need replicates >=1 and permutations >=20')
    out=args.out
    if out.exists() and any(out.iterdir()):ap.error('Choose a new, empty output directory')
    out.mkdir(parents=True,exist_ok=True);start=time.time()
    write_csv(out/'trait_dictionary.csv',list(TRAITS[0]),([r[k] for k in TRAITS[0]] for r in TRAITS))
    config=dict(baseline_seed=20260929,replicate_seeds=list(range(20270001,20270001+args.replicates)),
        individuals_per_population=1000,traits=NAMES,wavelengths=WAVELENGTHS.tolist(),extinction=EXTINCTION.tolist(),
        observation_times=DENSE_TIMES.tolist(),baseline_permutations=args.baseline_permutations,
        replicate_permutations=args.replicate_permutations,genetic_model='unchanged original model')
    (out/'design.json').write_text(json.dumps(config,indent=2))
    z=np.load(ROOT/'data/spatial_fields.npz');fields=z['fields'];mask=z['mask'];_,nbr=geometry(mask.shape[0])
    g=genome(1000,20260929);p,e=parameters(g,20260929)
    observed_genotypes=np.loadtxt(ROOT/'data/genotypes.csv',delimiter=',',skiprows=1,usecols=range(1,1001),dtype=np.int8)
    np.testing.assert_array_equal(g,observed_genotypes)
    dense_fields,history=develop(p,mask,nbr,20260929,args.workers)
    endpoint_error=float(np.nanmax(abs(dense_fields[:,-1]-fields[:,-1])))
    assert endpoint_error<.01,endpoint_error
    Y,checks=observe(fields,mask,e,history,20260929)
    checks['dense_vs_original_endpoint_max_absolute_difference']=endpoint_error
    preview=observation_preview(fields,mask,out/'observation-examples.png')
    baseline=analyze(g,Y,args.baseline_permutations,20260929,out/'baseline',baseline=True)
    np.savez_compressed(out/'baseline/time_series.npz',times=DENSE_TIMES,cv_u=history)
    (out/'baseline/measurement_checks.json').write_text(json.dumps(checks,indent=2))
    print(f'Baseline complete: {len(NAMES)} observations; threshold {baseline["threshold"]:.3f}; {time.time()-start:.1f}s',flush=True)
    results=[]
    for r,seed in enumerate(config['replicate_seeds']):
        g=genome(1000,seed);p,e=parameters(g,seed)
        f,history=develop(p,mask,nbr,seed,args.workers)
        Y,c=observe(f,mask,e,history,seed)
        dest=out/'replicates'/f'population_{r+1:02}'
        result=analyze(g,Y,args.replicate_permutations,seed,dest)
        np.savez_compressed(dest/'time_series.npz',times=DENSE_TIMES,cv_u=history)
        (dest/'measurement_checks.json').write_text(json.dumps(c,indent=2))
        results.append(result)
        print(f'Replicate {r+1}/{args.replicates}: threshold {result["threshold"]:.3f}; {time.time()-start:.1f}s total',flush=True)
    counts=np.sum([np.array(r['detected']) for r in results],axis=0);rows=[]
    for t,name in enumerate(NAMES):
        for j,q in enumerate(CAUSAL):
            count=int(counts[t,j]);low,high=wilson(count,args.replicates)
            rows.append([name,q['parameter'],count,args.replicates,count/args.replicates,low,high])
    write_csv(out/'replicate_detection_rates.csv',['trait','causal_parameter','detected_populations','populations','detection_rate','wilson_95_low','wilson_95_high'],rows)
    summary=dict(populations=1+args.replicates,independent_replications=args.replicates,
        original_individuals=1000,replication_individuals=1000*args.replicates,
        observation_traits=len(NAMES),baseline_threshold=baseline['threshold'],
        replication_threshold_range=[min(r['threshold'] for r in results),max(r['threshold'] for r in results)],
        replication_populations_with_null_chromosome_signal=sum(r['null_chromosome_positive'] for r in results),
        shuffle_checks=checks,preview=preview,seconds=round(time.time()-start,2))
    (out/'study_summary.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':main()
