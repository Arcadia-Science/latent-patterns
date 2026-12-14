/* Cumulative Wilks LOD for nested orthonormal phenotype bases.
 * Projection is a (2*markers) by total_basis_columns row-major matrix.
 * rank[c,k] selects the prefix for chain c at requested panel size k.
 * Keeping only per-panel maxima for permutations avoids storing null scans.
 */
#include <math.h>
#include <stddef.h>
void nested_score(int markers,int chains,int sizes,int width,int n,
 const double *projection,const int *offsets,const int *ranks,
 int keep_scan,double *scan,double *maxima){
 for(int i=0;i<chains*sizes;i++)maxima[i]=0;
 for(int m=0;m<markers;m++){
  const double *a=projection+(size_t)m*width;
  const double *d=projection+(size_t)(m+markers)*width;
  for(int c=0;c<chains;c++){
   double aa=0,dd=0,ad=0;int done=0;
   for(int k=0;k<sizes;k++){
    int rank=ranks[c*sizes+k];
    for(;done<rank;done++){
     double u=a[offsets[c]+done],v=d[offsets[c]+done];
     aa+=u*u;dd+=v*v;ad+=u*v;
    }
    double det=(1-aa)*(1-dd)-ad*ad;
    if(det<1e-15)det=1e-15;
    double lod=rank==0?0:-.5*n*log10(det);
    int panel=c*sizes+k;
    if(keep_scan)scan[(size_t)m*chains*sizes+panel]=lod;
    if(lod>maxima[panel])maxima[panel]=lod;
   }
  }
 }
}
