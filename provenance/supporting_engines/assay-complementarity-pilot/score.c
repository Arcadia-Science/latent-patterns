/* Exact orthonormal projection scores for parent panels and one-assay deletions.
 * A deletion either retains the same span or removes a single orthogonal
 * direction from its parent. It never requires refitting a full panel per marker.
 */
#include <stddef.h>
#include <math.h>
static double lod(double aa,double dd,double ad,int n,int rank){
 if(rank==0)return 0;double det=(1-aa)*(1-dd)-ad*ad;
 if(det<1e-15)det=1e-15;return -.5*n*log10(det);
}
void score(int m,int width,int n,int parents,int children,
 const double*v,const int*offset,const int*rank,const int*parent,
 const int*lost,const int*childrank,int keep,double*out,double*maxima){
 int total=parents+children;double aa[parents],dd[parents],ad[parents];
 for(int p=0;p<total;p++)maxima[p]=0;
 for(int marker=0;marker<m;marker++){
  const double*a=v+(size_t)marker*width,*d=v+(size_t)(marker+m)*width;
  for(int p=0;p<parents;p++){
   aa[p]=dd[p]=ad[p]=0;
   for(int r=0;r<rank[p];r++){double x=a[offset[p]+r],y=d[offset[p]+r];aa[p]+=x*x;dd[p]+=y*y;ad[p]+=x*y;}
   double value=lod(aa[p],dd[p],ad[p],n,rank[p]);
   if(keep)out[(size_t)marker*total+p]=value;
   if(value>maxima[p])maxima[p]=value;
  }
  for(int c=0;c<children;c++){
   int p=parent[c],j=lost[c],outidx=parents+c;
   double x=j<0?0:a[j],y=j<0?0:d[j];
   double value=lod(aa[p]-x*x,dd[p]-y*y,ad[p]-x*y,n,childrank[c]);
   if(keep)out[(size_t)marker*total+outidx]=value;
   if(value>maxima[outidx])maxima[outidx]=value;
  }
 }
}
