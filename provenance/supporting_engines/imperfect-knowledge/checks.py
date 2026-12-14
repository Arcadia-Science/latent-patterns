"""Validate assumed-model adapter without tuning selection or test outcomes."""
import numpy as np,json
import experiment as X
G=X.T.genome(8,X.SEED);P,E=X.T.architecture(G,X.SEED)['reference']
a,_=X.T.phenotypes(P,E,X.SEED);b,_=X.simulated_measurements(P,E,X.SEED,0.)
error=float(abs(a-b).max());assert error<1e-12
rows=[]
for K in [10.,2.]:
 y,d=X.simulated_measurements(P,E,X.SEED,K);yy,_=X.simulated_measurements(P,E,X.SEED,K,step=.5)
 rows.append(dict(K=K,diagnostics=d,relative_bulk_U_RMS=float(np.sqrt(np.mean((y[0,:,2]-yy[0,:,2])**2))/np.sqrt(np.mean(yy[0,:,2]**2))),relative_contrast_RMS=float(np.sqrt(np.mean((y[0,:,4]-yy[0,:,4])**2))/max(np.sqrt(np.mean(yy[0,:,4]**2)),1e-12))))
 u=(P[:,0]+P[:,1])/P[:,3];v=P[:,1]/(P[:,2]*u*u)*(1+u/K)/(1+1/K);r=P[:,2]*u*u*v*(1+1/K)/(1+u/K)
 assert np.max(abs(r-P[:,1]))<1e-12
(X.OUT/'solver_checks.json').write_text(json.dumps(dict(original_observer_maximum_difference=error,saturation_checks=rows),indent=2))
print('Checks passed:',error,rows)
