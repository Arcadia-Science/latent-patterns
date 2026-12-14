#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Schnakenberg kinetics on a masked lattice, reflecting (zero-flux) edges.
   p = a, b, k, mu, Du, Dv, saturation K. K<=0 gives original kinetics. Concentrations are dimensionless.
   Explicit Euler; dt bounds the 2-D diffusion Courant number below 0.8.
   Nonphysical/nonfinite states cause failure; concentrations are never clipped. */
int simulate(int n, const int *nbr, const double *p, const double *initial,
             int nt, const double *times, double step_scale, double *out) {
    double *mem = malloc(sizeof(double)*4*n);
    if (!mem) return -1;
    double *u=mem, *v=mem+n, *un=mem+2*n, *vn=mem+3*n;
    memcpy(u, initial, sizeof(double)*2*n);
    double t=0, dtmax=fmin(0.02,0.2/fmax(p[4],p[5]))*step_scale;
    for(int s=0;s<nt;s++) {
        while(t < times[s]-1e-10) {
            double dt=fmin(dtmax,times[s]-t);
            for(int i=0;i<n;i++) {
                const int *j=nbr+4*i;
                double lu=u[j[0]]+u[j[1]]+u[j[2]]+u[j[3]]-4*u[i];
                double lv=v[j[0]]+v[j[1]]+v[j[2]]+v[j[3]]-4*v[i];
                double factor=p[6]>0 ? (1.0+1.0/p[6])/(1.0+u[i]/p[6]) : 1.0;
                double r=p[2]*u[i]*u[i]*v[i]*factor;
                un[i]=u[i]+dt*(p[0]-p[3]*u[i]+r+p[4]*lu);
                vn[i]=v[i]+dt*(p[1]-r+p[5]*lv);
                if(!isfinite(un[i]) || !isfinite(vn[i]) || un[i]<0 || vn[i]<0) {
                    free(mem); return s+1;
                }
            }
            double *tmp=u;u=un;un=tmp;tmp=v;v=vn;vn=tmp;t+=dt;
        }
        memcpy(out+s*2*n,u,sizeof(double)*n);
        memcpy(out+s*2*n+n,v,sizeof(double)*n);
    }
    free(mem);return 0;
}
