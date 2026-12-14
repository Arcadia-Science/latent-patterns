#!/usr/bin/env python3
"""Reproducible F2 reaction-diffusion QTL benchmark. Requires numpy and Pillow.

python simulate_population.py --individuals 1000 --out data
The C solver is compiled locally with cc; no downloads or network are required.
"""
import argparse
import csv
import ctypes
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent
PARAMS = ['a', 'b', 'k', 'mu', 'Du', 'Dv']
BASE = np.array([.1, .9, 1.3, 1., .5, 10.])
# Marker indices are zero based here; exported marker names are one based.
CAUSAL = [
    dict(marker=29, parameter='a', additive=.25, dominance=.10, expression='expression_u'),
    dict(marker=239, parameter='b', additive=.08, dominance=0., expression='expression_v'),
    dict(marker=449, parameter='Du', additive=.35, dominance=0., expression=None),
    dict(marker=659, parameter='Dv', additive=.35, dominance=0., expression=None),
    dict(marker=834, parameter='k', additive=.04, dominance=0., expression=None),
    dict(marker=964, parameter='mu', additive=.025, dominance=0., expression=None),
]

def write_csv(path, names, rows):
    with open(path, 'w', newline='') as f:
        w=csv.writer(f);w.writerow(names);w.writerows(rows)

def geometry(size):
    yy,xx=np.mgrid[:size,:size]; c=(size-1)/2
    mask=(xx-c)**2+(yy-c)**2 <= (size/2-2)**2
    coords=np.argwhere(mask); index=np.full((size,size),-1,dtype=np.int32)
    index[mask]=np.arange(len(coords)); neighbors=[]
    for i,(y,x) in enumerate(coords):
        neighbors.append([index[y+dy,x+dx] if index[y+dy,x+dx]>=0 else i
                          for dy,dx in [(0,-1),(0,1),(-1,0),(1,0)]])
    return mask,np.asarray(neighbors,dtype=np.int32)

def genome(n,seed):
    rng=np.random.default_rng(np.random.SeedSequence([seed,0]))
    g=np.zeros((n,1000),dtype=np.int8)
    r=(1-np.exp(-2*.01))/2 # 1 cM intervals, Haldane no interference
    for chrom in range(10):
        for gamete in range(2):
            state=rng.integers(0,2,n,dtype=np.int8)
            g[:,chrom*100]=g[:,chrom*100]+state
            for j in range(1,100):
                state=state^(rng.random(n)<r).astype(np.int8)
                g[:,chrom*100+j]+=state
    return g

def parameters(g,seed,effect_scale=1.,environment_scale=1.):
    n=len(g); logp=np.tile(np.log(BASE),(n,1)); loge=np.zeros((n,2))
    rng=np.random.default_rng(np.random.SeedSequence([seed,1]))
    # Expression is a relative, organism-level production driver, not mRNA counts.
    for q in CAUSAL:
        x=g[:,q['marker']].astype(float)
        effect=effect_scale*(q['additive']*(x-1)+q['dominance']*(x==1))
        j=PARAMS.index(q['parameter']);logp[:,j]+=effect
        if q['expression']:loge[:,j]+=effect
    expr_noise=rng.normal(size=(n,2))*np.array([.04,.015])*environment_scale
    loge+=expr_noise;logp[:,:2]+=expr_noise
    logp[:,2:]+=rng.normal(size=(n,4))*.005*environment_scale
    return np.exp(logp),np.exp(loge)

def build_solver():
    suffix='.dylib' if sys.platform=='darwin' else '.so'
    dest=ROOT/('rd_solver'+suffix)
    if not dest.exists() or dest.stat().st_mtime<(ROOT/'rd_solver.c').stat().st_mtime:
        subprocess.run(['cc','-O3','-std=c99','-shared','-fPIC',str(ROOT/'rd_solver.c'),'-o',str(dest),'-lm'],check=True)
    lib=ctypes.CDLL(str(dest));fn=lib.simulate
    ptr=np.ctypeslib.ndpointer
    fn.argtypes=[ctypes.c_int,ptr(np.int32,flags='C_CONTIGUOUS'),ptr(np.float64,flags='C_CONTIGUOUS'),
                 ptr(np.float64,flags='C_CONTIGUOUS'),ctypes.c_int,ptr(np.float64,flags='C_CONTIGUOUS'),
                 ctypes.c_double,ptr(np.float64,flags='C_CONTIGUOUS')]
    fn.restype=ctypes.c_int
    return fn

def run_one(fn,p,mask,nbr,times,seed,individual,replicate=0,step_scale=1.,noise=.02):
    rng=np.random.default_rng(np.random.SeedSequence([seed,2,individual,replicate]))
    u=(p[0]+p[1])/p[3];v=p[1]/(p[2]*u*u)
    initial=np.array([u,v])[:,None]*(1+rng.uniform(-noise,noise,(2,int(mask.sum()))))
    output=np.empty((len(times),2,int(mask.sum())),dtype=np.float64)
    status=fn(int(mask.sum()),nbr,np.ascontiguousarray(p),initial,len(times),times,step_scale,output)
    if status:raise RuntimeError(f'Solver failure for individual {individual}, status {status}')
    fields=np.full((len(times),2,*mask.shape),np.nan,dtype=np.float32)
    fields[:,:,mask]=output
    return fields

def diagnostics(p):
    a,b,k,mu,du,dv=p;u=(a+b)/mu;v=b/(k*u*u)
    fu=-mu+2*k*u*v;fv=k*u*u;gu=-2*k*u*v;gv=-k*u*u
    trace=fu+gv;det=fu*gv-fv*gu
    homogeneous=trace<0 and det>0
    s=dv*fu+du*gv
    turing=homogeneous and s>0 and s*s>4*du*dv*det
    return bool(homogeneous),bool(turing)

def traits(fields,mask):
    u=fields[-1,0][mask].astype(float);v=fields[-1,1][mask].astype(float)
    cv=u.std()/u.mean()
    # Gradient energy / variance provides an orientation-independent effective
    # spatial frequency, evaluated only on edges entirely inside the organism.
    ux=fields[-1,0].astype(float); energy=0.
    for axis in [0,1]:
        diff=np.diff(ux,axis=axis)
        m=(mask[:-1,:]&mask[1:,:]) if axis==0 else (mask[:,:-1]&mask[:,1:])
        energy+=np.square(diff[m]).sum()
    wave=2*np.pi/np.sqrt(energy/(mask.sum()*u.var())) if cv>.01 and energy>0 else np.nan
    gx=(ux[1:-1,2:]-ux[1:-1,:-2])/2
    gy=(ux[2:,1:-1]-ux[:-2,1:-1])/2
    valid=np.isfinite(gx)&np.isfinite(gy)
    jxx=np.square(gx[valid]).mean();jyy=np.square(gy[valid]).mean();jxy=(gx[valid]*gy[valid]).mean()
    anis=np.sqrt((jxx-jyy)**2+4*jxy*jxy)/(jxx+jyy) if cv>.01 and jxx+jyy>0 else np.nan
    threshold=u.mean()+u.std()
    area=float((u>threshold).mean()) if cv>.01 else np.nan
    rms=float(np.sqrt(np.mean(np.square(fields[-1,:,mask]-fields[-2,:,mask]))))
    return dict(mean_u=u.mean(),mean_v=v.mean(),sd_u=u.std(),sd_v=v.std(),cv_u=cv,
                effective_wavelength=wave,anisotropy=anis,high_u_area_fraction=area,
                late_change_rms=rms,cv_u_early=float(np.std(fields[1,0][mask])/np.mean(fields[1,0][mask])))

def scan(g,Y,permutations,seed):
    """Marker regression: intercept + additive dosage + dominance vs intercept.
    Joint max-LOD permutations control across all tested markers AND traits.
    No causal positions, parameter values or genetic effects enter the scan.
    """
    n,m=g.shape;yc=Y-Y.mean(0);sst=np.sum(yc*yc,axis=0)
    x=g.astype(float)-1;d=(g==1).astype(float)
    x-=x.mean(0);d-=d.mean(0)
    xx=np.sum(x*x,0);dd=np.sum(d*d,0);xd=np.sum(x*d,0)
    determinant=xx*dd-xd*xd
    if np.any(determinant<1e-10):raise ValueError('A marker lacks all three genotype classes')
    def score(z):
        xy=x.T@z;dy=d.T@z
        ss=(dd[:,None]*xy*xy-2*xd[:,None]*xy*dy+xx[:,None]*dy*dy)/determinant[:,None]
        return .5*n*np.log10(sst[None,:]/np.maximum(sst[None,:]-ss,1e-15))
    lod=score(yc);rng=np.random.default_rng(np.random.SeedSequence([seed,4]))
    maxes=np.empty((permutations,Y.shape[1]))
    for b in range(permutations):maxes[b]=score(yc[rng.permutation(n)]).max(0)
    joint=np.quantile(maxes.max(1),.95)
    return lod,maxes,float(joint)

def montage(fields,mask,ids,path):
    w=110;cols=8;rows=math.ceil(len(ids)/cols)
    im=Image.new('RGB',(cols*w,rows*(w+24)),(250,250,248));draw=ImageDraw.Draw(im)
    for j,i in enumerate(ids):
        u=fields[i,-1,0]; norm=np.clip(u/3.,0,1)
        rgb=np.empty((*mask.shape,3),dtype=np.uint8)
        low=np.array([235,244,241]);hi=np.array([16,92,100])
        rgb[:]=low;rgb[mask]=(low+(hi-low)*norm[mask,None]).astype(np.uint8)
        rgb[~mask]=[250,250,248]
        tile=Image.fromarray(rgb).resize((w,w),Image.Resampling.NEAREST)
        x=j%cols*w;y=j//cols*(w+24);im.paste(tile,(x,y));draw.text((x+5,y+w+3),f'F2_{i+1:04}',fill=(30,40,44))
    im.save(path)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--individuals',type=int,default=1000)
    ap.add_argument('--size',type=int,default=40)
    ap.add_argument('--seed',type=int,default=20260929)
    ap.add_argument('--duration',type=float,default=120.)
    ap.add_argument('--workers',type=int,default=min(4,os.cpu_count() or 1))
    ap.add_argument('--permutations',type=int,default=1000)
    ap.add_argument('--effect-scale',type=float,default=1.)
    ap.add_argument('--environment-scale',type=float,default=1.)
    ap.add_argument('--out',type=Path,default=ROOT/'data')
    args=ap.parse_args()
    if args.individuals<30 or args.size<16 or args.duration<30 or args.permutations<20 or args.workers<1 or args.effect_scale<0 or args.environment_scale<0:
        ap.error('Need individuals >=30, size >=16, duration >=30, permutations >=20, workers >=1 and nonnegative scales')
    out=args.out
    if out.exists() and any(out.iterdir()):ap.error(f'Output directory is not empty: {out}. Choose a fresh --out path.')
    out.mkdir(parents=True,exist_ok=True);start=time.time()
    mask,nbr=geometry(args.size);g=genome(args.individuals,args.seed)
    p,expr=parameters(g,args.seed,args.effect_scale,args.environment_scale)
    times=np.array([0.,20.,args.duration-5.,args.duration],dtype=np.float64)
    fn=build_solver();fields=np.empty((args.individuals,len(times),2,args.size,args.size),np.float32)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures={pool.submit(run_one,fn,p[i],mask,nbr,times,args.seed,i):i for i in range(args.individuals)}
        for done,future in enumerate(as_completed(futures),1):
            fields[futures[future]]=future.result()
            if done%100==0 or done==args.individuals:print(f'Simulated {done}/{args.individuals} ({time.time()-start:.1f}s)',flush=True)
    phen=[];truth=[]
    for i in range(args.individuals):
        z=traits(fields[i],mask);hom,tur=diagnostics(p[i])
        phen.append(dict(individual_id=f'F2_{i+1:04}',expression_u=expr[i,0],expression_v=expr[i,1],**z))
        truth.append([phen[-1]['individual_id'],*p[i],int(hom),int(tur)])
    marker_names=[f'chr{i//100+1:02}_m{i%100+1:03}' for i in range(1000)]
    write_csv(out/'genotypes.csv',['individual_id',*marker_names],([phen[i]['individual_id'],*g[i]] for i in range(args.individuals)))
    write_csv(out/'markers.csv',['marker_id','chromosome','position_cM'],[(name,i//100+1,i%100) for i,name in enumerate(marker_names)])
    write_csv(out/'phenotypes.csv',list(phen[0]),([z[k] for k in phen[0]] for z in phen))
    truthdir=out/'ground_truth';truthdir.mkdir()
    write_csv(truthdir/'individual_parameters.csv',['individual_id',*PARAMS,'homogeneous_stable','continuum_turing_eligible'],truth)
    causal=[dict(**q,marker_id=marker_names[q['marker']],chromosome=q['marker']//100+1,position_cM=q['marker']%100) for q in CAUSAL]
    (truthdir/'causal_variants.json').write_text(json.dumps(causal,indent=2))
    np.savez_compressed(out/'spatial_fields.npz',fields=fields,mask=mask,times=times,individual_ids=np.array([z['individual_id'] for z in phen]),chemicals=np.array(['U','V']))
    # Shapes/wavelengths are undefined for uniform outcomes. Their missingness is
    # retained in the data, never filled with zero for the association analysis.
    selected=['expression_u','expression_v','mean_u','mean_v','sd_u','sd_v','cv_u','late_change_rms','cv_u_early']
    Y=np.array([[z[k] for k in selected] for z in phen])
    print('Scanning markers and calibrating joint permutation threshold...',flush=True)
    lod,maxes,threshold=scan(g,Y,args.permutations,args.seed)
    write_csv(out/'qtl_scan.csv',['marker_id','chromosome','position_cM',*selected],([marker_names[i],i//100+1,i%100,*lod[i]] for i in range(1000)))
    write_csv(out/'permutation_maxima.csv',['permutation',*selected],([i+1,*row] for i,row in enumerate(maxes)))
    peaks=[]
    for j,trait in enumerate(selected):
        for chrom in range(10):
            index=chrom*100+int(np.argmax(lod[chrom*100:(chrom+1)*100,j]))
            if lod[index,j]>=threshold:
                p_emp=(1+np.sum(maxes.max(1)>=lod[index,j]))/(args.permutations+1)
                peaks.append([trait,marker_names[index],chrom+1,index%100,lod[index,j],p_emp])
    write_csv(out/'qtl_peaks.csv',['trait','peak_marker','chromosome','position_cM','LOD','joint_empirical_p'],peaks)
    ids=np.linspace(0,args.individuals-1,min(48,args.individuals),dtype=int)
    montage(fields,mask,ids,out/'population-preview.png')
    summary=dict(individuals=args.individuals,markers=1000,chromosomes=10,size=args.size,seed=args.seed,
                 times=times.tolist(),effect_scale=args.effect_scale,environment_scale=args.environment_scale,
                 permutations=args.permutations,scanned_traits=selected,joint_95pct_LOD=threshold,
                 significant_trait_chromosome_peaks=len(peaks),homogeneous_stable=sum(t[-2] for t in truth),
                 continuum_turing_eligible=sum(t[-1] for t in truth),
                 patterned_at_endpoint=int(sum(z['cv_u']>.01 for z in phen)),
                 median_late_change_rms=float(np.median([z['late_change_rms'] for z in phen])),
                 seconds=round(time.time()-start,2),numpy_version=np.__version__)
    (out/'run_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':main()
