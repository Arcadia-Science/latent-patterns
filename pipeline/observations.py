"""Developmental observers, ported from the frozen historical developmental workflow.

No reference arrays or genotypes enter these observers. The ideal extension
implementation is checked against panel.extended in the validation stage.
"""
import numpy as np


def configure(solver, mask, neighbors, pulse_times):
 global fn, nbr, N, TIMES
 fn, nbr, N, TIMES = solver, neighbors, int(mask.sum()), pulse_times

def extensions(initial,p,step=.05,return_raw=False):
 A=np.empty((2,7,2,N));delta=.05*initial[1].mean()
 for branch in range(2):
  s=initial.copy();s[1]+=branch*delta
  assert fn(N,nbr,p,s,7,TIMES,step,A[branch])==0
 u,v=initial;mu=u.mean();mv=v.mean();moment=(u*u*v).mean();means=A.mean(-1);act=p[2]*A[0,:,0]**2*A[0,:,1];am=act.mean(-1);lag=am[0]
 for j in range(1,6):
  decay=np.exp(-(TIMES[j]-TIMES[j-1])/.5);lag=decay*lag+(1-decay)*.5*(am[j]+am[j-1])
 rms=lambda x:np.sqrt(np.mean(x*x))
 z=np.array([moment,(u*v).mean()-mu*mv,moment-(u*u).mean()*mv,(means[0,2,0]-mu)/.05,(means[0,2,1]-mv)/.05,rms(A[0,5]-A[0,0]),am[0],act[0].std()/am[0],lag-am[0],(delta-(means[1,2,1]-means[0,2,1]))/.05,means[1,5,0]-means[0,5,0],rms(A[1,5]-A[0,5]),rms(A[1,6]-A[0,6])])
 return (z,A) if return_raw else z


def baseline_over_time(fields, mask, expression, ages, seed, observe, names):
 u=fields[:,:,0][:,:,mask].astype(float)
 history=u.std(2)/u.mean(2)
 ys=[]
 for j,t in enumerate(ages):
  y,_=observe(fields[:,[0,min(j,4),max(j-1,0),j]],mask,expression,history,seed)
  if t<20:y[:,names.index('early_u_cv')]=np.nan
  if t<40:y[:,names.index('pattern_by40')]=np.nan
  if t==0:
   y[:,names.index('late_change_rms')]=np.nan
   y[:,names.index('contrast_time_average')]=np.nan
  else:
   y[:,names.index('contrast_time_average')]=np.sum((history[:,1:j+1]+history[:,:j])*.5*np.diff(ages[:j+1]),axis=1)/t
  cross=history[:,:j+1]>=.1
  y[:,names.index('restricted_onset_delay')]=np.where(cross.any(1),ages[cross.argmax(1)],t)
  ys.append(y)
 return np.stack(ys,axis=1)
