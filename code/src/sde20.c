/* SDE20 focused r004: localized singular-drift comparisons.
 * Model dX_i=-(kappa/denominator) sum_j (X_i-X_j)/|X_i-X_j|^2 dt+sqrt(2)dB_i.
 * Adaptive steps are chosen from the current state, before revealing their noise.
 * Endpoint, local-refinement and shifted-boundary estimators are available.
 * Regularized pair splittings and post-entry observations are explicit options.
 * Singular pair-safety and all work stops are retained as outcomes.
 * Copyright: project authors. No external dependencies beyond libm and OpenMP.
 */
#define _POSIX_C_SOURCE 200809L
#define __USE_MINGW_ANSI_STDIO 1
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <errno.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef _WIN32
#include <windows.h>
#endif

#define TREE_DEPTH 58
#define PI 3.14159265358979323846264338327950288
typedef struct {
    int n,d,k,denominator,level,ntraj,threads,no_noise,self_test,benchmark_max_repeats;
    int refine_factor,scalar_control,rc1_stream;
    uint64_t seed,start,max_steps,step_budget_base;
    double kappa,hmax,cb,cd,cl,a,b,rho,T,R0,outer_distance,benchmark_seconds;
    double boundary_factor,epsilon,return_spread;
    char crossing[20],interaction[20],observe[20],predictor_policy[20];
    char method[20],init[20],out[1024],case_id[128],replicate[64];
} Config;
typedef struct {
    uint64_t id,steps,forces,clipping;
    double R0,Rend,t,wall,minpair,minstep,maxstep,Eint,hres;
    int lookahead_stop,min_pair_i,min_pair_j;
    uint64_t pair_flows,predictor_extensions;
    double entry_time,return_time,occupation_time,kernelint,min_predictor;
    char cause[32];
} Result;
typedef struct {
    int D,top,depth,valid,rc1_stream;
    uint64_t seed,traj,root,node;
    double duration,root_start,root_end;
    double *inc,*pending,*normal;
    double durations[TREE_DEPTH+1];
    uint64_t nodes[TREE_DEPTH+1];
    int depths[TREE_DEPTH+1];
} Brownian;

static double walltime(void) {
#ifdef _WIN32
    LARGE_INTEGER c,f; QueryPerformanceCounter(&c);QueryPerformanceFrequency(&f);
    return (double)c.QuadPart/(double)f.QuadPart;
#elif defined(_OPENMP)
    return omp_get_wtime();
#else
    struct timespec ts;
    if(clock_gettime(CLOCK_MONOTONIC,&ts)==0)return ts.tv_sec+1e-9*ts.tv_nsec;
    return (double)clock()/CLOCKS_PER_SEC;
#endif
}
static double process_cpu_time(void) {
#ifdef _WIN32
    FILETIME created,exited,kernel,user;ULARGE_INTEGER k,u;
    if(!GetProcessTimes(GetCurrentProcess(),&created,&exited,&kernel,&user))return NAN;
    k.LowPart=kernel.dwLowDateTime;k.HighPart=kernel.dwHighDateTime;
    u.LowPart=user.dwLowDateTime;u.HighPart=user.dwHighDateTime;
    return 1e-7*((double)k.QuadPart+(double)u.QuadPart);
#elif defined(CLOCK_PROCESS_CPUTIME_ID)
    struct timespec ts;
    if(clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&ts)!=0)return NAN;
    return ts.tv_sec+1e-9*ts.tv_nsec;
#else
    return (double)clock()/CLOCKS_PER_SEC;
#endif
}
static uint64_t mix64(uint64_t x) {
    x+=UINT64_C(0x9e3779b97f4a7c15);
    x=(x^(x>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    x=(x^(x>>27))*UINT64_C(0x94d049bb133111eb);
    return x^(x>>31);
}
static double uniform_open(uint64_t x) {
    double u=((double)(x>>11)+0.5)*0x1.0p-53;
    return u>=1.0?nextafter(1.0,0.0):u;
}
/* Threefry4x64-20. The seed is the key; trajectory, root, tree node and
 * purpose/coordinate pair occupy separate words of the counter. */
static void threefry(uint64_t x[4],uint64_t seed){
    static const int rotations[8][2]={{14,16},{52,57},{23,40},{5,37},
                                       {25,33},{46,12},{58,22},{32,32}};
    uint64_t key[5]={seed,0,0,0,UINT64_C(0x1bd11bdaa9fc1a22)^seed};
    x[0]+=seed;
    for(int round=0;round<20;round++){
        for(int pair=0;pair<2;pair++){
            int a=2*pair,b=(round%2 ? 3-a : a+1),r=rotations[round%8][pair];
            x[a]+=x[b];
            x[b]=((x[b]<<r)|(x[b]>>(64-r)))^x[a];
        }
        if(round%4==3){
            int s=(round+1)/4;
            for(int j=0;j<4;j++)x[j]+=key[(s+j)%5];
            x[3]+=s;
        }
    }
}
/* Each normal pair has a deterministic key independent of threads or step history. */
static void normals(double *z,int D,uint64_t seed,uint64_t traj,uint64_t root,uint64_t node,uint64_t stream,int rc1_stream) {
    uint64_t base=0;
    if(rc1_stream)base=mix64(seed)^mix64(traj+UINT64_C(0xa5a5a5a5))^
        mix64(root+UINT64_C(0xcafef00d))^mix64(node+UINT64_C(0x7139ac0f))^mix64(stream);
    int i;
    for(i=0;i<D;i+=2){
        uint64_t words[4]={traj,root,node,(stream<<32)|(unsigned)i};
        if(rc1_stream){
            words[0]=mix64(base^mix64((uint64_t)i));
            words[1]=mix64(base^mix64((uint64_t)i+UINT64_C(0x8000000000000000)));
        }else threefry(words,seed);
        double u=uniform_open(words[0]),v=uniform_open(words[1]);
        double r=sqrt(-2.0*log(u)),ang=2.0*PI*v;
        z[i]=r*cos(ang);if(i+1<D)z[i+1]=r*sin(ang);
    }
}
static int brown_init(Brownian *w,int D,uint64_t seed,uint64_t traj,int rc1_stream) {
    memset(w,0,sizeof(*w));w->D=D;w->seed=seed;w->traj=traj;w->rc1_stream=rc1_stream;
    w->inc=(double*)malloc((size_t)D*sizeof(double));
    w->normal=(double*)malloc((size_t)D*sizeof(double));
    w->pending=(double*)malloc((size_t)D*(TREE_DEPTH+1)*sizeof(double));
    return w->inc&&w->normal&&w->pending;
}
static void brown_free(Brownian *w){free(w->inc);free(w->normal);free(w->pending);}
static void brown_root(Brownian *w,double start,double end) {
    int j;w->root_start=start;w->root_end=end;w->duration=end-start;
    w->node=1;w->depth=0;w->top=0;w->valid=1;
    normals(w->inc,w->D,w->seed,w->traj,w->root,0,UINT64_C(0xB012),w->rc1_stream);
    for(j=0;j<w->D;j++)w->inc[j]*=sqrt(w->duration);
}
static int brown_refine(Brownian *w,double bound) {
    int j;
    while(w->duration>bound*(1.0+8.0*DBL_EPSILON)) {
        int slot=w->top;double scale;
        if(w->depth>=TREE_DEPTH||slot>TREE_DEPTH)return 0;
        normals(w->normal,w->D,w->seed,w->traj,w->root,w->node,UINT64_C(0xB012),w->rc1_stream);
        scale=sqrt(w->duration/4.0);
        for(j=0;j<w->D;j++){
            double left=0.5*w->inc[j]+scale*w->normal[j];
            w->pending[(size_t)slot*w->D+j]=w->inc[j]-left;
            w->inc[j]=left;
        }
        w->durations[slot]=w->duration/2.0;
        w->nodes[slot]=2*w->node+1;w->depths[slot]=w->depth+1;
        w->top++;w->duration/=2.0;w->node*=2;w->depth++;
    }
    return 1;
}
static void brown_advance(Brownian *w) {
    if(w->top){int slot=--w->top;
        memcpy(w->inc,w->pending+(size_t)slot*w->D,(size_t)w->D*sizeof(double));
        w->duration=w->durations[slot];w->node=w->nodes[slot];w->depth=w->depths[slot];
    }else{w->valid=0;w->root++;}
}
static double spread(const double*x,int k,int d,double*mean) {
    int i,j;double R=0;memset(mean,0,(size_t)d*sizeof(double));
    for(i=0;i<k;i++)for(j=0;j<d;j++)mean[j]+=x[(size_t)i*d+j]/k;
    for(i=0;i<k;i++)for(j=0;j<d;j++){double y=x[(size_t)i*d+j]-mean[j];R+=0.5*y*y;}
    return R;
}
static double minpair(const double*x,int n,int d) {
    int i,j,l;double m=DBL_MAX;
    for(i=0;i<n;i++)for(j=i+1;j<n;j++){
        double s=0;for(l=0;l<d;l++){double y=x[(size_t)i*d+l]-x[(size_t)j*d+l];s+=y*y;}
        if(!isfinite(s))return NAN;
        if(s<m)m=s;
    }
    return sqrt(m);
}
/* Closest pair at the returned accepted state; indices are zero based.
 * The existing minpair result remains the minimum distance over the path. */
static void closest_pair(const double*x,int n,int d,Result*r){
    int i,j,l;double best=DBL_MAX;r->min_pair_i=r->min_pair_j=-1;
    for(i=0;i<n;i++)for(j=i+1;j<n;j++){
        double q=0;for(l=0;l<d;l++){double z=x[(size_t)i*d+l]-x[(size_t)j*d+l];q+=z*z;}
        if(q<best){best=q;r->min_pair_i=i;r->min_pair_j=j;}
    }
}
static int singular(const Config*c){return !strcmp(c->interaction,"singular");}
static double kernel_denominator(const Config*c,double q){
    if(!strcmp(c->interaction,"softened"))return q+c->epsilon*c->epsilon;
    if(!strcmp(c->interaction,"capped"))return fmax(q,c->epsilon*c->epsilon);
    return q;
}
static int forces(const Config*c,const double*x,double*b,double*rows,double*ell,double*L,Result*r) {
    int i,j,l;double m=DBL_MAX,maxrow=0;size_t D=(size_t)c->n*c->d;
    memset(b,0,D*sizeof(double));memset(rows,0,(size_t)c->n*sizeof(double));r->forces++;
    for(i=0;i<c->n;i++)for(j=i+1;j<c->n;j++){
        double s=0,f,den;
        for(l=0;l<c->d;l++){double y=x[(size_t)i*c->d+l]-x[(size_t)j*c->d+l];s+=y*y;}
        if(!isfinite(s)||s<0||(singular(c)&&!(s>0)))return 0;
        if(s<m)m=s;
        den=kernel_denominator(c,s);
        if(!(den>0)||!isfinite(den))return 0;
        rows[i]+=1/den;rows[j]+=1/den;f=c->kappa/(c->denominator*den);
        for(l=0;l<c->d;l++){double v=f*(x[(size_t)i*c->d+l]-x[(size_t)j*c->d+l]);b[(size_t)i*c->d+l]-=v;b[(size_t)j*c->d+l]+=v;}
    }
    for(i=0;i<c->n;i++)if(rows[i]>maxrow)maxrow=rows[i];
    for(i=0;i<(int)D;i++)if(!isfinite(b[i]))return 0;
    *ell=sqrt(m);*L=2*c->kappa*maxrow/c->denominator;return 1;
}
/* An extension used only to evaluate a Heun predictor outside the stopped
 * domain. On minpair > rho it agrees exactly with the original force.
 * Accepted-state forces remain singular; accepted endpoints at/below rho
 * remain guard outcomes. This is not a post-contact continuation rule. */
static int predictor_forces(const Config*c,const double*x,double predictor_distance,double*b,double*rows,double*ell,double*L,Result*r){
    if(singular(c)&&!strcmp(c->predictor_policy,"extend")&&predictor_distance<=c->rho){
        Config extension=*c;strcpy(extension.interaction,"capped");extension.epsilon=c->rho;
        r->predictor_extensions++;
        return forces(&extension,x,b,rows,ell,L,r);
    }
    return forces(c,x,b,rows,ell,L,r);
}
static double external_drift(const Config*c,const double*x,const double*b,const double*mean) {
    int i,j;double E=0;if(c->k==c->n)return 0;
    if(!singular(c)){
        int l;
        for(i=0;i<c->k;i++)for(j=c->k;j<c->n;j++){
            double q=0,dot=0;
            for(l=0;l<c->d;l++){
                double z=x[(size_t)i*c->d+l]-x[(size_t)j*c->d+l];
                q+=z*z;dot+=(x[(size_t)i*c->d+l]-mean[l])*z;
            }
            E-=c->kappa*dot/(c->denominator*kernel_denominator(c,q));
        }
        return E;
    }
    for(i=0;i<c->k;i++)for(j=0;j<c->d;j++)E+=(x[(size_t)i*c->d+j]-mean[j])*b[(size_t)i*c->d+j];
    return E+c->kappa*c->k*(c->k-1)/(2.0*c->denominator);
}
static double kernel_defect(const Config*c,const double*x){
    int i,j,l;double value=0;if(singular(c))return 0;
    for(i=0;i<c->k;i++)for(j=i+1;j<c->k;j++){
        double q=0;for(l=0;l<c->d;l++){double z=x[(size_t)i*c->d+l]-x[(size_t)j*c->d+l];q+=z*z;}
        value+=(c->kappa/c->denominator)*(1-q/kernel_denominator(c,q));
    }
    return value;
}
static double harmonic(const Config*c,double R,int derivative) {
    double delta=(c->k-1)*(c->d-c->kappa*c->k/(2.0*c->denominator)),q=1-delta/2;
    double A,B,Z,m,den;if(!singular(c)||!(R>0))return NAN;
    if(fabs(q)<1e-10)return derivative?-1/(R*log(c->b/c->a)):log(c->b/R)/log(c->b/c->a);
    A=q*log(c->a);B=q*log(c->b);Z=q*log(R);m=fmax(A,B);
    den=exp(B-m)-exp(A-m);
    return derivative?-q*exp(Z-m)/(R*den):(exp(B-m)-exp(Z-m))/den;
}
static int initialize(const Config*c,uint64_t id,double*x,double*mean) {
    int i,j;double R,scale;
    normals(x,c->n*c->d,c->seed,id,0,0,UINT64_C(0x1A171A1),c->rc1_stream);
    R=spread(x,c->k,c->d,mean);if(!(R>0)||!isfinite(R))return 0;scale=sqrt(c->R0/R);
    for(i=0;i<c->n;i++)for(j=0;j<c->d;j++)x[(size_t)i*c->d+j]=(x[(size_t)i*c->d+j]-mean[j])*scale;
    if(!strcmp(c->init,"separated"))for(i=c->k;i<c->n;i++){
        double norm=0;for(j=0;j<c->d;j++)norm+=x[(size_t)i*c->d+j]*x[(size_t)i*c->d+j];
        if(!(norm>0))return 0;
        norm=sqrt(norm);
        for(j=0;j<c->d;j++)x[(size_t)i*c->d+j]*=c->outer_distance*sqrt(2*c->R0)/norm;
    }
    return 1;
}
static double step_bound(const Config*c,const double*x,const double*b,double ell,double L) {
    int i,j,l;double h=c->hmax;
    if(L>0)h=fmin(h,c->cl/L);
    if(!c->no_noise){
        double length2=singular(c)?ell*ell:kernel_denominator(c,ell*ell);
        h=fmin(h,c->cb*c->cb*length2/(4*c->d));
    }
    for(i=0;i<c->n;i++)for(j=i+1;j<c->n;j++){
        double r2=0,v2=0;
        for(l=0;l<c->d;l++){double dx=x[(size_t)i*c->d+l]-x[(size_t)j*c->d+l],v=b[(size_t)i*c->d+l]-b[(size_t)j*c->d+l];r2+=dx*dx;v2+=v*v;}
        if(v2>0)h=fmin(h,c->cd*sqrt((singular(c)?r2:kernel_denominator(c,r2))/v2));
    }
    return ldexp(h,-c->level);
}
/* Refinement is chosen before noise is revealed, from a finite multiplier of
 * the unmodified state-based bound. There is no distance-squared Zeno rule. */
static double crossing_bound(const Config*c,double R,double base){
    if(!strcmp(c->crossing,"refine")){
        double y=sqrt(R),width=c->boundary_factor*sqrt(base);
        if(fabs(y-sqrt(c->a))<=width||fabs(y-sqrt(c->b))<=width||
           (!strcmp(c->observe,"encounter")&&fabs(y-sqrt(c->return_spread))<=width))
            return base/c->refine_factor;
    }
    return base;
}
static int crossing_limits(const Config*c,double h,double*lower,double*upper){
    *lower=sqrt(c->a);*upper=sqrt(c->b);
    if(!strcmp(c->crossing,"shift")){
        double shift=c->boundary_factor*sqrt(h);*lower+=shift;*upper-=shift;
    }
    return *lower<*upper;
}
/* An observed return and a pair guard in the same step have unknown order,
 * just as an inward/outer exit and a guard do. Retain the earlier entry only. */
static int guard_conflict(const Config*c,const Result*r,int in,int out,int guard,double R){
    int returning=!strcmp(c->observe,"encounter")&&isfinite(r->entry_time)&&R>=c->return_spread;
    return guard&&(in||out||returning);
}
/* Exact deterministic pair flow for the selected regularized drift. The
 * log-ratio solve stays finite when a pair contracts below floating precision. */
static double pair_scale(const Config*c,double q,double h){
    double eps2=c->epsilon*c->epsilon,C=4*(c->kappa/c->denominator)*h;
    if(q==0||C==0)return 1;
    if(!(q>0)||!isfinite(q)||!isfinite(C)||C<0)return NAN;
    if(!strcmp(c->interaction,"capped")){
        if(q>eps2){
            double excess=q-eps2;
            if(C<=excess)return sqrt((q-C)/q);
            return sqrt(eps2/q)*exp(-0.5*((C-excess)/eps2));
        }
        return exp(-0.5*(C/eps2));
    }else{
        double lo=-1500,hi=0,z=-fmin(1.,C/(q+eps2));int iteration;
        /* F(z)=q*expm1(z)+eps2*z+C is strictly increasing. Divide
         * by q+eps2 to avoid an avoidable overflow in its evaluation. */
        double den=q+eps2,A=q/den,B=eps2/den,V=C/den;
        if(A*expm1(lo)+B*lo+V>=0)return 0;
        for(iteration=0;iteration<100;iteration++){
            double f=A*expm1(z)+B*z+V,der=A*exp(z)+B,next;
            if(f>0)hi=z;else lo=z;
            if(fabs(f)<=8*DBL_EPSILON*fmax(V,DBL_MIN))break;
            next=z-f/der;
            if(!isfinite(next)||next<=lo||next>=hi)next=0.5*(lo+hi);
            if(next==z)break;
            z=next;
        }
        return exp(0.5*z);
    }
}
static int pair_update(const Config*c,double*x,int i,int j,double h,Result*r){
    int l;double q=0,scale;
    for(l=0;l<c->d;l++){double z=x[(size_t)i*c->d+l]-x[(size_t)j*c->d+l];q+=z*z;}
    scale=pair_scale(c,q,h);r->pair_flows++;
    if(!isfinite(scale)||scale<0||scale>1)return 0;
    for(l=0;l<c->d;l++){
        size_t a=(size_t)i*c->d+l,b=(size_t)j*c->d+l;
        double centre=0.5*x[a]+0.5*x[b],half=0.5*(x[a]-x[b])*scale;
        x[a]=centre+half;x[b]=centre-half;
    }
    return 1;
}
static int pair_sweep(const Config*c,double*x,double h,int reverse,Result*r){
    int i,j;
    if(reverse){
        for(i=c->n-2;i>=0;i--)for(j=c->n-1;j>i;j--)if(!pair_update(c,x,i,j,h,r))return 0;
    }else{
        for(i=0;i<c->n;i++)for(j=i+1;j<c->n;j++)if(!pair_update(c,x,i,j,h,r))return 0;
    }
    return 1;
}
static void simulate(const Config*c,uint64_t id,Result*r) {
    size_t D=(size_t)c->n*c->d;int j,i,have_force=0,initialized=0;double start=walltime(),R=0,E=0,ell=0,L=0,hint=0,p0=0;
    double *x=NULL,*y=NULL,*b=NULL,*b2=NULL,*mean=NULL,*mean2=NULL,*rows=NULL,*bm=NULL;
    Brownian w;memset(&w,0,sizeof(w));memset(r,0,sizeof(*r));r->id=id;r->minstep=DBL_MAX;
    r->R0=r->Rend=r->minpair=r->hres=NAN;r->entry_time=r->return_time=NAN;
    r->min_predictor=DBL_MAX;
    r->min_pair_i=r->min_pair_j=-1;strcpy(r->cause,"numerical_failure");
    x=(double*)malloc(D*sizeof(double));y=(double*)malloc(D*sizeof(double));b=(double*)malloc(D*sizeof(double));b2=(double*)malloc(D*sizeof(double));
    mean=(double*)malloc((size_t)c->d*sizeof(double));mean2=(double*)malloc((size_t)c->d*sizeof(double));
    bm=(double*)malloc((size_t)c->d*sizeof(double));rows=(double*)malloc((size_t)c->n*sizeof(double));
    if(!x||!y||!b||!b2||!mean||!mean2||!bm||!rows||!brown_init(&w,(int)D,c->seed,id,c->rc1_stream))goto finish;
    if(!initialize(c,id,x,mean))goto finish;
    initialized=1;
    R=spread(x,c->k,c->d,mean);ell=minpair(x,c->n,c->d);r->R0=R;r->Rend=R;r->minpair=ell;p0=harmonic(c,R,0);r->hres=0;
    if(!isfinite(R)||!isfinite(ell))goto finish;
    if(singular(c)&&ell<=c->rho){strcpy(r->cause,"guard");goto finish;}
    for(;;){
        double h,hsafe,Rnew,Enew,ellnew,Lnew=0,correction=0,lower,upper;int in,out,guard;
        if(r->t>=c->T){strcpy(r->cause,"horizon");break;}
        if(r->steps>=c->max_steps){strcpy(r->cause,"work_limit");break;}
        if(!have_force){if(!forces(c,x,b,rows,&ell,&L,r))break;E=external_drift(c,x,b,mean);}
        hsafe=crossing_bound(c,R,step_bound(c,x,b,ell,L));
        if(!(hsafe>0)||!isfinite(hsafe))break;
        if(!w.valid)brown_root(&w,fmin(c->T,(double)w.root*c->hmax),fmin(c->T,((double)w.root+1.0)*c->hmax));
        if(!brown_refine(&w,hsafe)){strcpy(r->cause,"refinement_limit");break;}
        h=w.duration;
        if(!(r->t+h>r->t)){strcpy(r->cause,"time_resolution_limit");break;}
        if(!crossing_limits(c,h,&lower,&upper))break;
        if(!strcmp(c->crossing,"shift")){
            if(sqrt(R)<=lower){strcpy(r->cause,"shifted_inner");break;}
            if(sqrt(R)>=upper){strcpy(r->cause,"shifted_outer");break;}
        }
        if(!strcmp(c->method,"pair_lie")||!strcmp(c->method,"pair_strang")){
            int symmetric=!strcmp(c->method,"pair_strang");
            memcpy(y,x,D*sizeof(double));
            if(!pair_sweep(c,y,symmetric?0.5*h:h,0,r))break;
            for(j=0;j<(int)D;j++)y[j]+=(c->no_noise?0:sqrt(2.0)*w.inc[j]);
            if(symmetric&&!pair_sweep(c,y,0.5*h,1,r))break;
        }else{
        for(j=0;j<(int)D;j++)y[j]=x[j]+h*b[j]+(c->no_noise?0:sqrt(2.0)*w.inc[j]);
        if(!strcmp(c->method,"heun")){
            double ep=minpair(y,c->n,c->d);
            if(!isfinite(ep))break;
            r->min_predictor=fmin(r->min_predictor,ep);
            if(singular(c)&&ep<=c->rho&&!strcmp(c->predictor_policy,"stop")){
                /* The accepted trajectory has not reached this guard. The
                 * decision inspected future noise; retain its last accepted
                 * state and flag that ordinary stopping-time identities do
                 * not automatically apply to this returned time. */
                strcpy(r->cause,"predictor_guard");r->lookahead_stop=1;break;
            }
            if(!predictor_forces(c,y,ep,b2,rows,&ellnew,&Lnew,r))break;
            for(j=0;j<(int)D;j++)y[j]=x[j]+0.5*h*(b[j]+b2[j])+(c->no_noise?0:sqrt(2.0)*w.inc[j]);
        }else if(!strcmp(c->method,"corrected")){
            double Rp,scale;memset(bm,0,(size_t)c->d*sizeof(double));
            for(i=0;i<c->k;i++)for(j=0;j<c->d;j++)bm[j]+=b[(size_t)i*c->d+j]/c->k;
            for(i=0;i<c->k;i++)for(j=0;j<c->d;j++){double v=b[(size_t)i*c->d+j]-bm[j];correction+=0.5*h*h*v*v;}
            Rp=spread(y,c->k,c->d,mean2);
            if(!(Rp>correction)||!isfinite(Rp)){r->clipping++;break;}
            scale=sqrt((Rp-correction)/Rp);
            for(i=0;i<c->k;i++)for(j=0;j<c->d;j++)y[(size_t)i*c->d+j]=mean2[j]+scale*(y[(size_t)i*c->d+j]-mean2[j]);
        }
        }
        Rnew=spread(y,c->k,c->d,mean2);ellnew=minpair(y,c->n,c->d);
        if(!isfinite(Rnew)||!isfinite(ellnew))break;
        if(!strcmp(c->observe,"encounter")&&R<=c->a)r->occupation_time+=h;
        r->steps++;r->t+=h;r->Rend=Rnew;r->minpair=fmin(r->minpair,ellnew);
        r->minstep=fmin(r->minstep,h);r->maxstep=fmax(r->maxstep,h);
        if(!strcmp(c->crossing,"shift")){in=sqrt(Rnew)<=lower;out=sqrt(Rnew)>=upper;}
        else{in=Rnew<=c->a;out=Rnew>=c->b;}
        guard=singular(c)&&ellnew<=c->rho;
        /* Computing terminal force is permitted only at strictly distinct points. */
        if((ellnew>0||!singular(c))&&forces(c,y,b2,rows,&ellnew,&Lnew,r)){
            Enew=external_drift(c,y,b2,mean2);
            r->Eint+=0.5*h*(E+Enew);
            if(!singular(c))r->kernelint+=0.5*h*(kernel_defect(c,x)+kernel_defect(c,y));
            hint+=0.5*h*(harmonic(c,R,1)*E+harmonic(c,Rnew,1)*Enew);
            have_force=1;
        }else{Enew=NAN;hint=NAN;have_force=0;}
        {double*tmp=x;x=y;y=tmp;tmp=b;b=b2;b2=tmp;tmp=mean;mean=mean2;mean2=tmp;}
        R=Rnew;E=Enew;ell=ellnew;L=Lnew;
        brown_advance(&w);
        if(!w.valid)r->t=w.root_end;
        if(guard_conflict(c,r,in,out,guard,R)){strcpy(r->cause,"ambiguous");break;}
        if(!strcmp(c->observe,"encounter")){
            if(in&&!isfinite(r->entry_time))r->entry_time=r->t;
            if(isfinite(r->entry_time)&&R>=c->return_spread){
                r->return_time=r->t;strcpy(r->cause,"return");break;
            }
        }else if(in){strcpy(r->cause,!strcmp(c->crossing,"shift")?"shifted_inner":"inner");break;}
        if(out){strcpy(r->cause,!strcmp(c->crossing,"shift")?"shifted_outer":"outer");break;}
        if(guard){strcpy(r->cause,"guard");break;}
        if(!isfinite(E)){strcpy(r->cause,"numerical_failure");break;}
    }
    r->hres=harmonic(c,r->Rend,0)-p0-hint;
finish:
    if(initialized)closest_pair(x,c->n,c->d,r);
    if(!singular(c))r->hres=NAN;
    if(r->minstep==DBL_MAX)r->minstep=0;
    if(r->min_predictor==DBL_MAX)r->min_predictor=NAN;
    r->wall=walltime()-start;
    free(x);free(y);free(b);free(b2);free(mean);free(mean2);free(rows);free(bm);brown_free(&w);
}
/* Independent scalar delta=1 reference experiment: Y=sqrt(R) is Brownian
 * motion up to the first boundary exit. It is not a particle integrator. */
static void simulate_scalar(const Config*c,uint64_t id,Result*r){
    Brownian w;double started=walltime(),Y=sqrt(c->R0);
    memset(&w,0,sizeof(w));memset(r,0,sizeof(*r));r->id=id;
    r->R0=r->Rend=c->R0;r->minpair=r->hres=NAN;
    r->min_predictor=NAN;
    r->entry_time=r->return_time=NAN;r->min_pair_i=r->min_pair_j=-1;
    r->minstep=DBL_MAX;strcpy(r->cause,"numerical_failure");
    if(!brown_init(&w,1,c->seed,id,c->rc1_stream))goto done;
    for(;;){
        double h,bound,lo,hi;
        if(r->t>=c->T){strcpy(r->cause,"horizon");break;}
        if(r->steps>=c->max_steps){strcpy(r->cause,"work_limit");break;}
        bound=crossing_bound(c,Y*Y,ldexp(c->hmax,-c->level));
        if(!w.valid)brown_root(&w,fmin(c->T,(double)w.root*c->hmax),fmin(c->T,((double)w.root+1)*c->hmax));
        if(!brown_refine(&w,bound)){strcpy(r->cause,"refinement_limit");break;}
        h=w.duration;
        if(!(r->t+h>r->t)){strcpy(r->cause,"time_resolution_limit");break;}
        if(!crossing_limits(c,h,&lo,&hi))break;
        if(!strcmp(c->crossing,"shift")){
            if(Y<=lo){strcpy(r->cause,"shifted_inner");break;}
            if(Y>=hi){strcpy(r->cause,"shifted_outer");break;}
        }
        Y+=c->no_noise?0:w.inc[0];r->t+=h;r->steps++;r->Rend=Y*Y;
        r->minstep=fmin(r->minstep,h);r->maxstep=fmax(r->maxstep,h);
        brown_advance(&w);if(!w.valid)r->t=w.root_end;
        if(Y<=lo){strcpy(r->cause,!strcmp(c->crossing,"shift")?"shifted_inner":"inner");break;}
        if(Y>=hi){strcpy(r->cause,!strcmp(c->crossing,"shift")?"shifted_outer":"outer");break;}
    }
done:
    if(r->minstep==DBL_MAX)r->minstep=0;
    r->wall=walltime()-started;brown_free(&w);
}
static void usage(void){
    puts("sde20 --n 2 --d 2 --k 2 --denominator 2 --kappa 2 --method euler|corrected|heun\n"
         " --hmax .01 --level 0 --c-brown .4 --c-drift .2 --c-stiff .2\n"
         " --a .05 --b 4 --rho .02 --T 4 --R0 1 --ntraj 128 --start 0\n"
         " --seed 123 --threads 1 --out results.csv --max-steps 2000000\n"
         " --step-budget-base 200000 (alternative: max-steps = base * 2^level)\n"
         " --predictor-policy stop|extend (singular Heun only; keeps endpoint guard)\n"
         " --init gaussian|separated --outer-distance 10 --case name --replicate pilot\n"
         " --benchmark-seconds 0 --benchmark-max-repeats 100\n"
         " --crossing endpoint|refine|shift --boundary-factor 1 --refine-factor 4\n"
         " --interaction singular|softened|capped --epsilon .1\n"
         " --method pair_lie|pair_strang (regularized interactions only)\n"
         " --observe exit|encounter --return-spread .1 --scalar-control 0|1\n"
         " --no-noise --self-test\nEndpoint event monitor. hmax fixes the common Brownian root interval across levels.");
}
static int parse(Config*c,int argc,char**argv,int fixed_geometry){
    int i,max_steps_given=0;memset(c,0,sizeof(*c));c->n=2;c->d=2;c->k=0;c->denominator=-1;c->ntraj=128;c->threads=1;
    c->seed=123;c->max_steps=2000000;c->kappa=2;c->hmax=.01;c->cb=.4;c->cd=.2;c->cl=.2;
    c->benchmark_max_repeats=100;
    c->refine_factor=4;c->boundary_factor=1;c->return_spread=.1;
    strcpy(c->crossing,"endpoint");strcpy(c->interaction,"singular");strcpy(c->observe,"exit");
    strcpy(c->predictor_policy,"stop");
    c->a=.05;c->b=4;c->rho=.02;c->T=4;c->R0=1;c->outer_distance=10;
    strcpy(c->method,"euler");strcpy(c->init,"gaussian");strcpy(c->out,"results.csv");strcpy(c->case_id,"case");strcpy(c->replicate,"pilot");
    for(i=1;i<argc;i++){
        const char*key=argv[i],*v;if(!strcmp(key,"--help")){usage();return 2;}
        if(!strcmp(key,"--rc1-stream")){c->rc1_stream=1;continue;}
        if(!strcmp(key,"--no-noise")){c->no_noise=1;continue;}
        if(!strcmp(key,"--self-test")){c->self_test=1;continue;}
        if(!strcmp(key,"--max-steps"))max_steps_given=1;
        if(i+1>=argc){fprintf(stderr,"Missing value for %s\n",key);return 0;}v=argv[++i];
#define INTOPT(name,field) if(!strcmp(key,name)){char*e;long z=strtol(v,&e,10);if(*e||e==v||z<0||z>100000000) return 0;c->field=(int)z;continue;}
#define DBLOPT(name,field) if(!strcmp(key,name)){char*e;double z=strtod(v,&e);if(*e||e==v||!isfinite(z))return 0;c->field=z;continue;}
#define U64OPT(name,field) if(!strcmp(key,name)){char*e;if(*v=='-')return 0;errno=0;c->field=strtoull(v,&e,10);if(*e||e==v||errno==ERANGE)return 0;continue;}
#define STROPT(name,field) if(!strcmp(key,name)){if(strlen(v)>=sizeof(c->field)||strchr(v,',')||strchr(v,'\n')||strchr(v,'\r'))return 0;strcpy(c->field,v);continue;}
        INTOPT("--n",n) INTOPT("--d",d) INTOPT("--k",k) INTOPT("--denominator",denominator) INTOPT("--level",level) INTOPT("--ntraj",ntraj) INTOPT("--threads",threads)
        INTOPT("--benchmark-max-repeats",benchmark_max_repeats)
        INTOPT("--refine-factor",refine_factor) INTOPT("--scalar-control",scalar_control)
        DBLOPT("--kappa",kappa) DBLOPT("--hmax",hmax) DBLOPT("--c-brown",cb) DBLOPT("--c-drift",cd) DBLOPT("--c-stiff",cl)
        DBLOPT("--a",a) DBLOPT("--b",b) DBLOPT("--rho",rho) DBLOPT("--T",T) DBLOPT("--R0",R0) DBLOPT("--outer-distance",outer_distance)
        DBLOPT("--benchmark-seconds",benchmark_seconds)
        DBLOPT("--boundary-factor",boundary_factor) DBLOPT("--epsilon",epsilon) DBLOPT("--return-spread",return_spread)
        U64OPT("--seed",seed) U64OPT("--start",start) U64OPT("--max-steps",max_steps)
        U64OPT("--step-budget-base",step_budget_base)
        STROPT("--method",method) STROPT("--init",init) STROPT("--out",out) STROPT("--case",case_id) STROPT("--replicate",replicate)
        STROPT("--crossing",crossing) STROPT("--interaction",interaction) STROPT("--observe",observe)
        STROPT("--predictor-policy",predictor_policy)
        fprintf(stderr,"Unknown option %s\n",key);return 0;
    }
    if(c->k==0)c->k=c->n;
    if(c->denominator<0)c->denominator=c->n;
    if(c->step_budget_base){
        if(max_steps_given||c->level>40||c->step_budget_base>(UINT64_MAX>>c->level))return 0;
        c->max_steps=c->step_budget_base<<c->level;
    }
    if(c->n<2||c->d<1||c->k<2||c->k>c->n||c->denominator<1||c->level>40||c->ntraj<1||c->threads<1||c->max_steps<1||
       c->benchmark_seconds<0||c->benchmark_seconds>3600||c->benchmark_max_repeats<1||c->benchmark_max_repeats>100000||
       !(c->hmax>0)||!(c->cb>0)||!(c->cd>0)||!(c->cl>0)||!(c->a>0)||!(c->a<c->b)||(!fixed_geometry&&!(c->a<c->R0&&c->R0<c->b))||
       !(c->rho>0)||!(c->T>0)||c->kappa<0||!(c->outer_distance>0)||(size_t)c->n*c->d>1000000||
       c->start>UINT64_MAX-(uint64_t)c->ntraj)return 0;
    if(strcmp(c->method,"euler")&&strcmp(c->method,"corrected")&&strcmp(c->method,"heun")&&strcmp(c->method,"pair_lie")&&strcmp(c->method,"pair_strang"))return 0;
    if(strcmp(c->init,"gaussian")&&strcmp(c->init,"separated"))return 0;
    if(strcmp(c->crossing,"endpoint")&&strcmp(c->crossing,"refine")&&strcmp(c->crossing,"shift"))return 0;
    if(strcmp(c->interaction,"singular")&&strcmp(c->interaction,"softened")&&strcmp(c->interaction,"capped"))return 0;
    if(strcmp(c->observe,"exit")&&strcmp(c->observe,"encounter"))return 0;
    if(strcmp(c->predictor_policy,"stop")&&strcmp(c->predictor_policy,"extend"))return 0;
    if(!strcmp(c->predictor_policy,"extend")&&(!singular(c)||strcmp(c->method,"heun")||
       !(c->rho*c->rho>0)||!isfinite(c->rho*c->rho)||c->scalar_control))return 0;
    if(c->boundary_factor<0||c->refine_factor<2||c->refine_factor>1024||c->scalar_control>1||c->epsilon<0)return 0;
    if(!singular(c)&&(!(c->epsilon*c->epsilon>0)||!isfinite(c->epsilon*c->epsilon)||!strcmp(c->method,"corrected")))return 0;
    if(singular(c)&&(!strcmp(c->method,"pair_lie")||!strcmp(c->method,"pair_strang")))return 0;
    if(!strcmp(c->observe,"encounter")&&(!strcmp(c->crossing,"shift")||!(c->a<c->return_spread)||!(c->return_spread<c->b)))return 0;
    if(!fixed_geometry&&!strcmp(c->crossing,"shift")){
        double lo,hi;if(!crossing_limits(c,ldexp(c->hmax,-c->level),&lo,&hi))return 0;
    }
    if(c->scalar_control){
        double delta=(c->k-1)*(c->d-c->kappa*c->k/(2.0*c->denominator));
        if(!singular(c)||strcmp(c->observe,"exit")||fabs(delta-1)>1e-12||strcmp(c->method,"euler"))return 0;
    }
    return 1;
}
static int selftest(void){
    Brownian a,b;double sum[7]={0},root[7],maxerr=0,centre_error=0,flow_error=0;int i,k;
    uint64_t sample[4]={0};
    threefry(sample,0);
    if(sample[0]!=UINT64_C(0x09218ebde6c85537)||sample[1]!=UINT64_C(0x55941f5266d86105))return 1;
    if(!brown_init(&a,7,123,51,0)||!brown_init(&b,7,123,51,0))return 1;
    brown_root(&a,0,1);brown_root(&b,0,1);memcpy(root,a.inc,sizeof(root));
    for(k=0;k<32;k++){if(!brown_refine(&b,1.0/32))return 1;for(i=0;i<7;i++)sum[i]+=b.inc[i];brown_advance(&b);}
    for(i=0;i<7;i++)maxerr=fmax(maxerr,fabs(root[i]-sum[i]));
    brown_free(&a);brown_free(&b);printf("Brownian bridge sum error %.17g\n",maxerr);
    for(k=0;k<2;k++){
        Config c;Result r;double x[6]={2,-1,.5,-1,3,2},original[6],q0=0,q=0;
        memset(&c,0,sizeof(c));memset(&r,0,sizeof(r));c.n=2;c.d=3;c.denominator=2;c.kappa=3;c.epsilon=.7;
        strcpy(c.interaction,k?"capped":"softened");memcpy(original,x,sizeof(x));
        for(i=0;i<3;i++){double z=x[i]-x[3+i];q0+=z*z;}
        if(!pair_update(&c,x,0,1,.2,&r))return 1;
        for(i=0;i<3;i++){
            double z=x[i]-x[3+i];q+=z*z;
            centre_error=fmax(centre_error,fabs((x[i]+x[3+i])-(original[i]+original[3+i])));
        }
        flow_error=fmax(flow_error,fabs(q+(k?0:.49*log(q/q0))-(q0-1.2)));
    }
    printf("Pair centre error %.17g; exact flow equation error %.17g\n",centre_error,flow_error);
    {
        Config c;Result r;double x[2]={-1,1},b0[2],b1[2],rows[2],ell,L;
        memset(&c,0,sizeof(c));memset(&r,0,sizeof(r));c.n=2;c.d=1;c.denominator=2;c.kappa=2;c.rho=.1;
        strcpy(c.interaction,"singular");strcpy(c.predictor_policy,"extend");
        if(!forces(&c,x,b0,rows,&ell,&L,&r)||!predictor_forces(&c,x,2.,b1,rows,&ell,&L,&r))return 1;
        if(b0[0]!=b1[0]||b0[1]!=b1[1]||r.predictor_extensions)return 1;
        x[0]=x[1]=0;
        if(!predictor_forces(&c,x,0.,b1,rows,&ell,&L,&r)||b1[0]!=0||b1[1]!=0||r.predictor_extensions!=1)return 1;
        printf("Predictor extension equals singular drift inside stopped domain; finite at coincidence\n");
    }
    {
        Config c;Result r;memset(&c,0,sizeof(c));memset(&r,0,sizeof(r));
        strcpy(c.observe,"encounter");c.return_spread=.1;r.entry_time=.05;r.return_time=NAN;
        if(!guard_conflict(&c,&r,0,0,1,.2)||guard_conflict(&c,&r,0,0,0,.2))return 1;
        r.entry_time=NAN;if(guard_conflict(&c,&r,0,0,1,.2))return 1;
        if(!guard_conflict(&c,&r,1,0,1,.01)||!guard_conflict(&c,&r,0,1,1,5.))return 1;
        printf("Guard/return ordering checks passed\n");
    }
    return maxerr<2e-14&&centre_error<2e-14&&flow_error<2e-12?0:1;
}
static void run_batch(const Config*c,Result*results){
    int i;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic,1)
#endif
    for(i=0;i<c->ntraj;i++){
        if(c->scalar_control)simulate_scalar(c,c->start+(uint64_t)i,&results[i]);
        else simulate(c,c->start+(uint64_t)i,&results[i]);
    }
}
int main(int argc,char**argv){
    Config c;Result*results,*repeated=NULL;FILE*f;
    double started,elapsed=0,cpu_started,cpu_elapsed=0,warm_wall=0,warm_cpu=0;
    double all_started,all_cpu_started,total_wall,total_cpu;
    int i,repeats=0,warmups=0,target_met,parsed=parse(&c,argc,argv,0);
    if(parsed==2)return 0;
    if(!parsed){fprintf(stderr,"Invalid arguments. Use --help.\n");return 2;}
    if(c.self_test)return selftest();
    results=(Result*)calloc((size_t)c.ntraj,sizeof(Result));if(!results){fprintf(stderr,"Allocation failed\n");return 3;}
    if(c.benchmark_seconds>0){
        repeated=(Result*)calloc((size_t)c.ntraj,sizeof(Result));
        if(!repeated){fprintf(stderr,"Benchmark allocation failed\n");free(results);return 3;}
    }
    f=fopen(c.out,"w");if(!f){fprintf(stderr,"Cannot open %s: %s\n",c.out,strerror(errno));free(results);free(repeated);return 3;}
    all_started=walltime();all_cpu_started=process_cpu_time();
#ifdef _OPENMP
    omp_set_num_threads(c.threads);
#endif
    if(c.benchmark_seconds>0){
        /* Retain the first physical results, exactly as in a scientific run.
         * Repeated timings never add rows or independent statistical samples. */
        started=walltime();cpu_started=process_cpu_time();
        run_batch(&c,results);
        warm_wall=walltime()-started;warm_cpu=process_cpu_time()-cpu_started;warmups=1;
        for(i=0;i<c.ntraj;i++)results[i].wall=0;
        do{
            started=walltime();cpu_started=process_cpu_time();
            run_batch(&c,repeated);
            elapsed+=walltime()-started;cpu_elapsed+=process_cpu_time()-cpu_started;repeats++;
            for(i=0;i<c.ntraj;i++)results[i].wall+=repeated[i].wall;
        }while(elapsed<c.benchmark_seconds&&repeats<c.benchmark_max_repeats);
        for(i=0;i<c.ntraj;i++)results[i].wall/=repeats;
    }else{
        started=walltime();cpu_started=process_cpu_time();
        run_batch(&c,results);
        elapsed=walltime()-started;cpu_elapsed=process_cpu_time()-cpu_started;repeats=1;
    }
    total_wall=walltime()-all_started;total_cpu=process_cpu_time()-all_cpu_started;
    target_met=c.benchmark_seconds<=0||elapsed>=c.benchmark_seconds;
    fprintf(f,"case_id,replicate,trajectory_id,seed,n,d,k,kappa,method,level,hmax,c_brown,c_drift,c_stiff,a,b,rho,T,R0,Rend,event_time,event_cause,steps,force_evaluations,wall_seconds,minpair,minstep,maxstep,E_integral,harmonic_residual,clipping_count,no_noise,run_wall_seconds,requested_threads,denominator,delta,run_cpu_seconds,init,outer_distance,lookahead_stop,timing_repeats,timing_warmup_repeats,warmup_wall_seconds,warmup_cpu_seconds,total_engine_wall_seconds,total_engine_cpu_seconds,benchmark_target_met,benchmark_seconds,benchmark_max_repeats,crossing,boundary_factor,refine_factor,interaction,epsilon,observe,return_spread,scalar_control,entry_time,return_time,occupation_time,min_pair_i,min_pair_j,pair_flow_evaluations,kernel_defect_integral,guard_enabled,occupation_rule,predictor_policy,predictor_extensions,min_predictor_distance,max_steps_allowed,step_budget_base\n");
    for(i=0;i<c.ntraj;i++){
        Result*r=&results[i];
        fprintf(f,"%s,%s,%llu,%llu,%d,%d,%d,%.17g,%s,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%s,%llu,%llu,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%llu,%d,%.17g,%d,%d,%.17g,%.17g,%s,%.17g,%d,%d,%d,%.17g,%.17g,%.17g,%.17g,%d,%.17g,%d",
            c.case_id,c.replicate,(unsigned long long)r->id,(unsigned long long)c.seed,c.n,c.d,c.k,c.kappa,c.method,c.level,c.hmax,c.cb,c.cd,c.cl,c.a,c.b,c.rho,c.T,r->R0,r->Rend,r->t,r->cause,
            (unsigned long long)r->steps,(unsigned long long)r->forces,r->wall,r->minpair,r->minstep,r->maxstep,r->Eint,r->hres,(unsigned long long)r->clipping,c.no_noise,elapsed,c.threads,c.denominator,(c.k-1)*(c.d-c.kappa*c.k/(2.0*c.denominator)),cpu_elapsed,c.init,c.outer_distance,
            r->lookahead_stop,repeats,warmups,warm_wall,warm_cpu,total_wall,total_cpu,target_met,c.benchmark_seconds,c.benchmark_max_repeats);
        fprintf(f,",%s,%.17g,%d,%s,%.17g,%s,%.17g,%d,%.17g,%.17g,%.17g,%d,%d,%llu,%.17g,%d,%s",
            c.crossing,c.boundary_factor,c.refine_factor,c.interaction,c.epsilon,c.observe,c.return_spread,
            c.scalar_control,r->entry_time,r->return_time,r->occupation_time,r->min_pair_i,r->min_pair_j,
            (unsigned long long)r->pair_flows,r->kernelint,singular(&c)&&!c.scalar_control,
            !strcmp(c.observe,"encounter")?"left_endpoint":"not_recorded");
        fprintf(f,",%s,%llu,%.17g,%llu,%llu\n",c.predictor_policy,(unsigned long long)r->predictor_extensions,
            r->min_predictor,(unsigned long long)c.max_steps,(unsigned long long)c.step_budget_base);
    }
    if(fclose(f)){fprintf(stderr,"Output write failed\n");free(results);free(repeated);return 3;}
    printf("Wrote %d trajectories to %s; %d measured batches, %d warmup batches; measured wall %.6g s, CPU %.6g s; total engine wall %.6g s, CPU %.6g s; target met %s\n",c.ntraj,c.out,repeats,warmups,elapsed,cpu_elapsed,total_wall,total_cpu,target_met?"yes":"no");
    free(results);free(repeated);return 0;
}
