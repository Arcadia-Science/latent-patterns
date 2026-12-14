#include <math.h>
void scores(int m,int width,int np,const double *v,const int *ids,const double *coeff,const int *rank,const int *nc,int n,double *out){
 for(int a=0;a<m;a++){
  const double *x=v+a*width,*y=v+(a+m)*width;
  for(int p=0;p<np;p++){
   const int *idx=ids+6*p;const double *cf=coeff+36*p;
   double aa=0,dd=0,ad=0;
   for(int j=0;j<rank[p];j++){
    double u=0,w=0;
    for(int i=0;i<nc[p];i++){double c=cf[i*6+j];u+=x[idx[i]]*c;w+=y[idx[i]]*c;}
    aa+=u*u;dd+=w*w;ad+=u*w;
   }
   double det=(1-aa)*(1-dd)-ad*ad;if(det<1e-15)det=1e-15;
   out[a*np+p]=-.5*n*log10(det);
  }
 }
}
