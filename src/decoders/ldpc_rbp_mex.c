/* Residual BP (Casado et al.) with SP / NMS / OMS check rules. Build: mex -O ldpc_rbp_mex.c
 * [iters,ferr] = ldpc_rbp_mex(Lch(NxB), cnStart,eV,eC,vnStart,vnEdge (int32, 0-based), algo, par, Imax) */
#include "mex.h"
#include <math.h>
#include <stdlib.h>
static int M,N,E,hn,Imax,algo;
static int *cnS,*eV,*eC,*vnS,*vnE,*heap,*pos;
static double *q,*m,*mp,*r,*Lp,par;

static void sift_up(int i){ int e=heap[i]; double k=r[e];
  while(i>0){ int p=(i-1)>>1; if(r[heap[p]]>=k) break; heap[i]=heap[p]; pos[heap[i]]=i; i=p; }
  heap[i]=e; pos[e]=i; }
static void sift_down(int i){ int e=heap[i]; double k=r[e];
  for(;;){ int c=2*i+1; if(c>=hn) break; if(c+1<hn && r[heap[c+1]]>r[heap[c]]) c++;
    if(r[heap[c]]<=k) break; heap[i]=heap[c]; pos[heap[i]]=i; i=c; }
  heap[i]=e; pos[e]=i; }
static void hupdate(int e){ sift_up(pos[e]); sift_down(pos[e]); }

static void check_update(int c,int useheap){
  int s=cnS[c], d=cnS[c+1]-s, k; double out[256];
  if(algo==0){ double tv[256],pre[256],acc=1.0;
    for(k=0;k<d;k++){ tv[k]=tanh(0.5*q[s+k]); pre[k]=acc; acc*=tv[k]; }
    acc=1.0;
    for(k=d-1;k>=0;k--){ double p=pre[k]*acc;
      if(p>0.999999999999)p=0.999999999999; if(p<-0.999999999999)p=-0.999999999999;
      out[k]=2.0*atanh(p); acc*=tv[k]; }
  } else { double m1=1e30,m2=1e30; int i1=-1,sg=1;
    for(k=0;k<d;k++){ double a=fabs(q[s+k]); if(q[s+k]<0) sg=-sg;
      if(a<m1){m2=m1;m1=a;i1=k;} else if(a<m2) m2=a; }
    for(k=0;k<d;k++){ double mag=(k==i1)?m2:m1;
      if(algo==1) mag*=par; else { mag-=par; if(mag<0) mag=0; }
      out[k]=(q[s+k]<0?-sg:sg)*mag; }
  }
  for(k=0;k<d;k++){ int e=s+k; mp[e]=out[k]; r[e]=fabs(mp[e]-m[e]); if(useheap) hupdate(e); }
}

void mexFunction(int nlhs,mxArray *plhs[],int nrhs,const mxArray *prhs[]){
  int B,b,e,c,v,j,it,step,i;
  const double *Lch;
  double *oit,*ofe;
  if(nrhs!=9) mexErrMsgTxt("9 inputs expected");
  Lch=mxGetPr(prhs[0]); N=(int)mxGetM(prhs[0]); B=(int)mxGetN(prhs[0]);
  cnS=(int*)mxGetData(prhs[1]); M=(int)mxGetNumberOfElements(prhs[1])-1;
  eV=(int*)mxGetData(prhs[2]); E=(int)mxGetNumberOfElements(prhs[2]);
  eC=(int*)mxGetData(prhs[3]); vnS=(int*)mxGetData(prhs[4]); vnE=(int*)mxGetData(prhs[5]);
  algo=(int)mxGetScalar(prhs[6]); par=mxGetScalar(prhs[7]); Imax=(int)mxGetScalar(prhs[8]);
  heap=(int*)mxMalloc(E*sizeof(int)); pos=(int*)mxMalloc(E*sizeof(int));
  q=(double*)mxMalloc(E*sizeof(double)); m=(double*)mxMalloc(E*sizeof(double));
  mp=(double*)mxMalloc(E*sizeof(double)); r=(double*)mxMalloc(E*sizeof(double));
  Lp=(double*)mxMalloc(N*sizeof(double));
  plhs[0]=mxCreateDoubleMatrix(1,B,mxREAL); plhs[1]=mxCreateDoubleMatrix(1,B,mxREAL);
  oit=mxGetPr(plhs[0]); ofe=mxGetPr(plhs[1]);
  for(b=0;b<B;b++){
    const double *L=Lch+(size_t)b*N; int done=0;
    for(v=0;v<N;v++) Lp[v]=L[v];
    for(e=0;e<E;e++){ m[e]=0; q[e]=L[eV[e]]; }
    for(c=0;c<M;c++) check_update(c,0);
    hn=E; for(e=0;e<E;e++){ heap[e]=e; pos[e]=e; }
    for(i=E/2-1;i>=0;i--) sift_down(i);
    oit[b]=Imax;
    for(it=1;it<=Imax && !done;it++){
      for(step=0;step<E;step++){
        double delta; e=heap[0];
        delta=mp[e]-m[e]; m[e]=mp[e]; r[e]=0; hupdate(e);
        v=eV[e]; Lp[v]+=delta;
        for(j=vnS[v];j<vnS[v+1];j++){ int e2=vnE[j]; if(e2==e) continue;
          q[e2]=Lp[v]-m[e2]; check_update(eC[e2],1); }
      }
      done=1;
      for(c=0;c<M && done;c++){ int par2=0,k; for(k=cnS[c];k<cnS[c+1];k++) par2^=(Lp[eV[k]]<0);
        if(par2) done=0; }
      if(done) oit[b]=it;
    }
    { int anyone=0; for(v=0;v<N;v++) if(Lp[v]<0) anyone=1; ofe[b]=(!done||anyone)?1.0:0.0; }
  }
  mxFree(heap);mxFree(pos);mxFree(q);mxFree(m);mxFree(mp);mxFree(r);mxFree(Lp);
}
