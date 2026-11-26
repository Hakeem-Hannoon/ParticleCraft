/* Large campaign: optional predictable inward-radius step control.
 * Based on the frozen close-approach experiment. Frozen r004 routines provide Brownian memory,
 * force evaluation and deterministic pair flows. Legacy CLI remains available
 * when no --tags option is supplied. Tagged mode is regularized only. */
#define main legacy_sde20_main
#include "sde20.c"
#undef main

#define CLOSE_TAGS 32
typedef struct {
    Config c;
    int count, tags[CLOSE_TAGS], scaled, drift_off,compact;
    double multiplier, boundary_eta;
    char geometry[1024], geometry_id[128];
    double *initial;
} CloseConfig;
typedef struct {
    double R0,R,t,E,K,wE,wK,linear,harmonic;
    double coarse_t[2],coarse_R[2];
    int done,coarse_done[2];
    char cause[32],coarse_cause[2][32];
} TagResult;
typedef struct { Result path; TagResult tag[CLOSE_TAGS];
 uint64_t obs_bytes,obs_hash,obs_index,obs_events; unsigned obs_stages[CLOSE_TAGS]; int obs_initial;
} CloseResult;

#include "checkpoint.h"
#ifdef _WIN32
#include <io.h>
#endif
#include "coordinates.h"

static double close_p(const Config*c,double R,int derivative){
    Config v=*c;
    strcpy(v.interaction,"singular");
    /* Endpoint overshoot clipping here affects diagnostics only, not the path. */
    return harmonic(&v,fmin(c->b,fmax(c->a,R)),derivative);
}
static Config tag_config(const CloseConfig*c,int j){
    Config t=c->c;t.k=c->tags[j];
    if(c->scaled){double factor=(t.k-1.0)/(t.n-1.0);t.a*=factor;t.b*=factor;}
    return t;
}
static int close_parse(CloseConfig*c,int argc,char**argv){
    char **args=(char**)calloc((size_t)argc+1,sizeof(char*));
    char tagtext[512]="";int i,count=1,parsed;FILE*f;
    if(!args)return 0;
    memset(c,0,sizeof(*c));c->scaled=1;c->multiplier=1;strcpy(c->geometry_id,"fixed");args[0]=argv[0];
    for(i=1;i<argc;i++){
        const char *key=argv[i],*v;
        if(!strcmp(key,"--compact-output")){c->compact=1;continue;}
        if(!strcmp(key,"--tags")||!strcmp(key,"--geometry-file")||!strcmp(key,"--geometry-id")||
           !strcmp(key,"--drift-multiplier")||!strcmp(key,"--tag-boundaries")||!strcmp(key,"--boundary-eta")){
            char *end;if(i+1>=argc){free(args);return 0;}v=argv[++i];
            if(!strcmp(key,"--tags")){if(strlen(v)>=sizeof(tagtext)){free(args);return 0;}strcpy(tagtext,v);}
            else if(!strcmp(key,"--geometry-file")){if(strlen(v)>=sizeof(c->geometry)){free(args);return 0;}strcpy(c->geometry,v);}
            else if(!strcmp(key,"--geometry-id")){
                if(strlen(v)>=sizeof(c->geometry_id)||strpbrk(v,",\n\r")){free(args);return 0;}strcpy(c->geometry_id,v);
            }else if(!strcmp(key,"--tag-boundaries")){
                if(strcmp(v,"scaled")&&strcmp(v,"single")){free(args);return 0;}c->scaled=!strcmp(v,"scaled");
            }else if(!strcmp(key,"--boundary-eta")){
                c->boundary_eta=strtod(v,&end);
                if(*end||end==v||!isfinite(c->boundary_eta)||c->boundary_eta<0||c->boundary_eta>1){free(args);return 0;}
            }else if(!strcmp(v,"off"))c->drift_off=1;
            else {c->multiplier=strtod(v,&end);if(*end||end==v||!isfinite(c->multiplier)||c->multiplier<=0){free(args);return 0;}}
        }else args[count++]=argv[i];
    }
    parsed=parse(&c->c,count,args,1);free(args);if(parsed!=1)return 0;
    if(singular(&c->c)||strcmp(c->c.observe,"exit")||c->c.scalar_control||c->c.benchmark_seconds>0||
       (strcmp(c->c.method,"heun")&&strcmp(c->c.method,"pair_strang"))||
       (c->drift_off&&strcmp(c->c.method,"pair_strang"))||!c->geometry[0]||!tagtext[0])return 0;
    {char *cursor=tagtext,*end;while(*cursor){long k=strtol(cursor,&end,10);int j;
        if(end==cursor||(*end&&*end!=',')||k<2||k>c->c.n||c->count>=CLOSE_TAGS)return 0;
        for(j=0;j<c->count;j++)if(c->tags[j]==k)return 0;
        c->tags[c->count++]=(int)k;if(!*end)break;cursor=end+1;if(!*cursor)return 0;
    }}
    if(!c->scaled&&c->count!=1)return 0;
    c->c.cd*=c->multiplier;c->c.cl*=c->multiplier;
    if(!isfinite(c->c.cd)||!isfinite(c->c.cl))return 0;
    c->initial=(double*)malloc((size_t)c->c.n*c->c.d*sizeof(double));if(!c->initial)return 0;
    f=fopen(c->geometry,"r");if(!f){free(c->initial);c->initial=NULL;return 0;}
    for(i=0;i<c->c.n*c->c.d;i++)if(fscanf(f,"%lf",&c->initial[i])!=1||!isfinite(c->initial[i])){fclose(f);free(c->initial);c->initial=NULL;return 0;}
    {char ch;int bad=fscanf(f," %c",&ch)==1;fclose(f);if(bad){free(c->initial);c->initial=NULL;return 0;}}
    return c->count>0;
}
static double close_step(const CloseConfig*c,const double*x,const double*b,double ell,double L){
    if(!c->drift_off)return step_bound(&c->c,x,b,ell,L);
    {double h=c->c.hmax;if(!c->c.no_noise)h=fmin(h,c->c.cb*c->c.cb*kernel_denominator(&c->c,ell*ell)/(4*c->c.d));
     return ldexp(h,-c->c.level);}
}
/* Evaluated at the accepted state, before revealing the next Brownian increment.
 * The positive a floor prevents a vanishing mesh merely from approaching a.
 * The level factor tightens force and boundary controls together. */
static double close_boundary_step(const CloseConfig*c,const Config*t,double R){
    double distance;
    if(c->boundary_eta==0)return DBL_MAX;
    distance=sqrt(fmax(0.,R))-sqrt(t->a);
    return ldexp(c->boundary_eta*c->boundary_eta*(t->a+distance*distance),-t->level);
}
static int close_event(const Config*c,double R,double h,char*cause){
    double lo=c->a,hi=c->b;
    if(!strcmp(c->crossing,"shift") && c->boundary_factor>0){
        if(!crossing_limits(c,h,&lo,&hi))return -1;
        R=sqrt(R);
    }
    if(R<=lo){strcpy(cause,!strcmp(c->crossing,"shift")?"shifted_inner":"inner");return 1;}
    if(R>=hi){strcpy(cause,!strcmp(c->crossing,"shift")?"shifted_outer":"outer");return 1;}
    return 0;
}
static int all_tags_done(const CloseConfig*c,const CloseResult*r){int j;for(j=0;j<c->count;j++)if(!r->tag[j].done)return 0;return 1;}
static void close_simulate(const CloseConfig*c,uint64_t id,CloseResult*r){
    const Config*q=&c->c;size_t D=(size_t)q->n*q->d;int i,j,m,initialized=0;
    double *x=NULL,*y=NULL,*b=NULL,*b2=NULL,*rows=NULL,*mean=NULL,ell=0,L=0;
    double oldE[CLOSE_TAGS],oldK[CLOSE_TAGS],oldR[CLOSE_TAGS],started=walltime();
    double prior_wall=0,last_checkpoint=started;
    int obs_samples=getenv("SDE_COORD_SAMPLES")?atoi(getenv("SDE_COORD_SAMPLES")):0;
    const char *ckdir=getenv("SDE_CHECKPOINT_DIR"),*teststeps=getenv("SDE_CHECKPOINT_STEPS");
    uint64_t cksteps=teststeps?strtoull(teststeps,NULL,10):0,cklast=0;
    Brownian w;memset(&w,0,sizeof(w));memset(r,0,sizeof(*r));r->path.id=id;
    r->path.minstep=DBL_MAX;r->path.minpair=DBL_MAX;strcpy(r->path.cause,"numerical_failure");
    for(j=0;j<c->count;j++){r->tag[j].R0=r->tag[j].R=NAN;for(m=0;m<2;m++)r->tag[j].coarse_t[m]=r->tag[j].coarse_R[m]=NAN;}
    x=(double*)malloc(D*sizeof(double));y=(double*)malloc(D*sizeof(double));
    b=(double*)malloc(D*sizeof(double));b2=(double*)malloc(D*sizeof(double));
    rows=(double*)malloc((size_t)q->n*sizeof(double));mean=(double*)malloc((size_t)q->d*sizeof(double));
    if(!x||!y||!b||!b2||!rows||!mean||!brown_init(&w,(int)D,q->seed,id,q->rc1_stream))goto finish;
    memcpy(x,c->initial,D*sizeof(double));initialized=1;
    for(j=0;j<c->count;j++){
        Config t=tag_config(c,j);TagResult*z=&r->tag[j];z->R=z->R0=spread(x,t.k,t.d,mean);
        if(!isfinite(z->R))goto finish;
        /* Initial events use the actual boundaries, irrespective of monitor. */
        if(z->R<=t.a||z->R>=t.b){z->done=1;strcpy(z->cause,z->R<=t.a?"inner":"outer");
            for(m=0;m<2;m++){z->coarse_done[m]=1;z->coarse_t[m]=0;z->coarse_R[m]=z->R;strcpy(z->coarse_cause[m],z->cause);}}
    }
    if(!forces(q,x,b,rows,&ell,&L,&r->path))goto finish;
    r->path.minpair=ell;
    memset(w.inc,0,D*sizeof(double));
    if(ckdir&&*ckdir&&ck_load(c,id,r,&w,x,b,&ell,&L))prior_wall=r->path.wall;
    if(obs_samples){obs_init(r);obs_update(c,r,x,obs_samples);}
    cklast=r->path.steps;
    for(;;){
        double h,hsafe,base,Lnew=0,ellnew=0;int invalid=0;
        if(ckdir&&*ckdir&&(walltime()-last_checkpoint>=60.0||(cksteps&&r->path.steps>cklast&&r->path.steps%cksteps==0))){
            if(obs_samples)obs_sync();
            ck_save(c,id,r,&w,x,b,ell,L,prior_wall+walltime()-started);last_checkpoint=walltime();cklast=r->path.steps;
            if(getenv("SDE_CHECKPOINT_TEST_EXIT"))exit(75);
        }        /* Operational wall slice: accepted-state save, no terminal event record. */
        if(getenv("SDE_SLICE_SECONDS") && walltime()-started>=atof(getenv("SDE_SLICE_SECONDS"))){
            if(!ckdir||!*ckdir)ck_fatal("slice requested without checkpoint directory");
            if(obs_samples)obs_sync();
            ck_save(c,id,r,&w,x,b,ell,L,prior_wall+walltime()-started);exit(75);
        }

        if(all_tags_done(c,r)){strcpy(r->path.cause,"all_events_known");break;}
        if(r->path.t>=q->T){strcpy(r->path.cause,"horizon");break;}
        if(r->path.steps>=q->max_steps && !getenv("SDE_CONTINUE_TO_EVENT")){strcpy(r->path.cause,"work_limit");break;}
        base=hsafe=close_step(c,x,b,ell,L);
        for(j=0;j<c->count;j++)if(!r->tag[j].done){Config t=tag_config(c,j);
            hsafe=fmin(hsafe,crossing_bound(&t,r->tag[j].R,base));
            if(c->boundary_eta>0)hsafe=fmin(hsafe,close_boundary_step(c,&t,r->tag[j].R));
        }
        if(!(hsafe>0)||!isfinite(hsafe))break;
        if(!w.valid)brown_root(&w,fmin(q->T,(double)w.root*q->hmax),fmin(q->T,((double)w.root+1)*q->hmax));
        if(!brown_refine(&w,hsafe)){strcpy(r->path.cause,"refinement_limit");break;}h=w.duration;
        if(!strcmp(q->crossing,"shift")){
            for(j=0;j<c->count;j++)if(!r->tag[j].done){
                Config t=tag_config(c,j);double lo,hi;
                while(!crossing_limits(&t,h,&lo,&hi)){
                    if(h/2==0||!brown_refine(&w,h/2)){strcpy(r->path.cause,"refinement_limit");goto finish;}
                    h=w.duration;
                }
            }
        }
        double end=w.top ? r->path.t+h : w.root_end;
        if(!(end>r->path.t)){strcpy(r->path.cause,"time_resolution_limit");break;}
        if(!strcmp(q->crossing,"shift")){
            for(j=0;j<c->count;j++)if(!r->tag[j].done){Config t=tag_config(c,j);TagResult*z=&r->tag[j];
                int hit=close_event(&t,z->R,h,z->cause);if(hit<0){invalid=1;break;}if(hit){z->done=1;z->t=r->path.t;}}
            if(invalid)break;
            if(obs_samples)obs_update(c,r,x,obs_samples);
            if(all_tags_done(c,r)){strcpy(r->path.cause,"all_events_known");break;}
        }
        for(j=0;j<c->count;j++)if(!r->tag[j].done){Config t=tag_config(c,j);oldR[j]=spread(x,t.k,t.d,mean);oldE[j]=external_drift(&t,x,b,mean);oldK[j]=kernel_defect(&t,x);}
        if(!strcmp(q->method,"pair_strang")){
            memcpy(y,x,D*sizeof(double));if(!pair_sweep(q,y,.5*h,0,&r->path))break;
            for(i=0;i<(int)D;i++)y[i]+=(q->no_noise?0:sqrt(2.)*w.inc[i]);
            if(!pair_sweep(q,y,.5*h,1,&r->path))break;
        }else{
            for(i=0;i<(int)D;i++)y[i]=x[i]+h*b[i]+(q->no_noise?0:sqrt(2.)*w.inc[i]);
            if(!forces(q,y,b2,rows,&ellnew,&Lnew,&r->path))break;
            for(i=0;i<(int)D;i++)y[i]=x[i]+.5*h*(b[i]+b2[i])+(q->no_noise?0:sqrt(2.)*w.inc[i]);
        }
        if(!forces(q,y,b2,rows,&ellnew,&Lnew,&r->path))break;
        r->path.steps++;r->path.t=end;r->path.minstep=fmin(r->path.minstep,h);r->path.maxstep=fmax(r->path.maxstep,h);
        r->path.minpair=fmin(r->path.minpair,ellnew);
        for(j=0;j<c->count;j++){
            Config t=tag_config(c,j);TagResult*z=&r->tag[j];double Rnew=spread(y,t.k,t.d,mean);
            if(!isfinite(Rnew)){invalid=1;break;}
            if(!z->done){double en=external_drift(&t,y,b2,mean),kn=kernel_defect(&t,y);
                z->E+=.5*h*(oldE[j]+en);z->K+=.5*h*(oldK[j]+kn);
                z->wE+=.5*h*(oldE[j]*close_p(&t,oldR[j],1)+en*close_p(&t,Rnew,1));
                z->wK+=.5*h*(oldK[j]*close_p(&t,oldR[j],1)+kn*close_p(&t,Rnew,1));
                z->R=Rnew;z->t=r->path.t;
                {int hit=close_event(&t,Rnew,h,z->cause);if(hit<0){invalid=1;break;}if(hit)z->done=1;}
            }
            for(m=0;m<2;m++)if(!z->coarse_done[m]&&r->path.steps%(uint64_t)(2<<m)==0){
                if(Rnew<=t.a||Rnew>=t.b){z->coarse_done[m]=1;z->coarse_t[m]=r->path.t;z->coarse_R[m]=Rnew;strcpy(z->coarse_cause[m],Rnew<=t.a?"inner":"outer");}}
        }
        {double*tmp=x;x=y;y=tmp;tmp=b;b=b2;b2=tmp;}ell=ellnew;L=Lnew;
        brown_advance(&w);
        if(obs_samples)obs_update(c,r,x,obs_samples);
        if(invalid)break;
    }
finish:
    if(!r->path.steps)r->path.minstep=0;
    if(obs_samples&&initialized){obs_update(c,r,x,obs_samples);obs_emit(c,r,x,"terminal",q->n,r->path.t);obs_sync();}
    if(initialized){closest_pair(x,q->n,q->d,&r->path);r->path.Rend=spread(x,q->n,q->d,mean);}
    for(j=0;j<c->count;j++){
        Config t=tag_config(c,j);TagResult*z=&r->tag[j];
        if(!z->done){z->t=r->path.t;strcpy(z->cause,r->path.cause);}
        z->linear=z->R-z->R0-(t.k-1)*(t.d-t.kappa*t.k/(2.*t.denominator))*z->t-z->E-z->K;
        z->harmonic=close_p(&t,z->R,0)-close_p(&t,z->R0,0)-z->wE-z->wK;
        for(m=0;m<2;m++)if(!z->coarse_done[m]){
            double last=initialized?spread(x,t.k,t.d,mean):NAN;
            z->coarse_t[m]=r->path.t;z->coarse_R[m]=last;
            if(isfinite(last)&&(last<=t.a||last>=t.b))strcpy(z->coarse_cause[m],last<=t.a?"inner":"outer");
            else strcpy(z->coarse_cause[m],!strcmp(r->path.cause,"all_events_known")?"path_stopped":r->path.cause);
        }
    }
    r->path.wall=prior_wall+walltime()-started;
    free(x);free(y);free(b);free(b2);free(rows);free(mean);brown_free(&w);
}

int main(int argc,char**argv){
    CloseConfig c;CloseResult *result;FILE*f;int i,j,tagged=0;double started,cpu_started,elapsed,cpu;
    for(i=1;i<argc;i++)if(!strcmp(argv[i],"--tags"))tagged=1;
    if(!tagged)return legacy_sde20_main(argc,argv);
    if(!close_parse(&c,argc,argv)){fprintf(stderr,"Invalid tagged configuration; require fixed geometry, unique tags, regularized Heun/Strang.\n");return 2;}
    result=(CloseResult*)calloc((size_t)c.c.ntraj,sizeof(*result));if(!result){free(c.initial);return 3;}
    f=fopen(c.c.out,"w");if(!f){free(result);free(c.initial);return 3;}
#ifdef _OPENMP
    omp_set_num_threads(c.c.threads);
#endif
    started=walltime();cpu_started=process_cpu_time();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for(i=0;i<c.c.ntraj;i++)close_simulate(&c,c.c.start+(uint64_t)i,&result[i]);
    elapsed=walltime()-started;cpu=process_cpu_time()-cpu_started;
    if(c.compact)fprintf(f,"trajectory_id,k,R0,Rend,event_time,event_cause,E_integral,kernel_defect_integral,weighted_E_integral,weighted_K_integral,harmonic_residual,linear_residual,steps,force_evaluations,pair_flow_evaluations,minpair,minstep,maxstep,path_end_time,path_end_cause,physical_path_wall_seconds,cost_primary,coarse2_event_time,coarse2_event_cause,coarse2_Rend,coarse4_event_time,coarse4_event_cause,coarse4_Rend\n");
    else fprintf(f,"case_id,replicate,trajectory_id,seed,n,d,k,kappa,denominator,delta,method,level,interaction,epsilon,a,b,T,R0,Rend,event_time,event_cause,E_integral,kernel_defect_integral,weighted_E_integral,weighted_K_integral,harmonic_residual,linear_residual,steps,force_evaluations,pair_flow_evaluations,minpair,minstep,maxstep,path_end_time,path_end_cause,physical_path_wall_seconds,cost_primary,run_wall_seconds,run_cpu_seconds,requested_threads,hmax,c_brown,c_drift,c_stiff,drift_multiplier,explicit_caps_off,crossing,boundary_factor,refine_factor,geometry_id,tag_boundaries,guard_enabled,lookahead_stop,no_noise,step_budget_base,max_steps_allowed,coarse2_event_time,coarse2_event_cause,coarse2_Rend,coarse4_event_time,coarse4_event_cause,coarse4_Rend\n");
    for(i=0;i<c.c.ntraj;i++)for(j=0;j<c.count;j++){
        Config t=tag_config(&c,j);TagResult*z=&result[i].tag[j];Result*r=&result[i].path;
        if(c.compact){
            fprintf(f,"%llu,%d,%.17g,%.17g,%.17g,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,",
                (unsigned long long)r->id,t.k,z->R0,z->R,z->t,z->cause,z->E,z->K,z->wE,z->wK,z->harmonic,z->linear);
            fprintf(f,"%llu,%llu,%llu,%.17g,%.17g,%.17g,%.17g,%s,%.17g,%d,",
                (unsigned long long)(j?0:r->steps),(unsigned long long)(j?0:r->forces),(unsigned long long)(j?0:r->pair_flows),j?0:r->minpair,j?0:r->minstep,j?0:r->maxstep,r->t,r->cause,j?0:r->wall,j==0);
        }else{
        fprintf(f,"%s,%s,%llu,%llu,%d,%d,%d,%.17g,%d,%.17g,%s,%d,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,",
            t.case_id,t.replicate,(unsigned long long)r->id,(unsigned long long)t.seed,t.n,t.d,t.k,t.kappa,t.denominator,(t.k-1)*(t.d-t.kappa*t.k/(2.*t.denominator)),t.method,t.level,t.interaction,t.epsilon,t.a,t.b,t.T,z->R0,z->R,z->t,z->cause,z->E,z->K,z->wE,z->wK,z->harmonic,z->linear);
        fprintf(f,"%llu,%llu,%llu,%.17g,%.17g,%.17g,%.17g,%s,%.17g,%d,%.17g,%.17g,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%s,%.17g,%d,%s,%s,0,0,%d,%llu,%llu,",
            (unsigned long long)r->steps,(unsigned long long)r->forces,(unsigned long long)r->pair_flows,r->minpair,r->minstep,r->maxstep,r->t,r->cause,r->wall,j==0,elapsed,cpu,t.threads,t.hmax,t.cb,t.cd,t.cl,c.multiplier,c.drift_off,t.crossing,t.boundary_factor,t.refine_factor,c.geometry_id,c.scaled?"scaled":"single",t.no_noise,(unsigned long long)t.step_budget_base,(unsigned long long)t.max_steps);
        }
        fprintf(f,"%.17g,%s,%.17g,%.17g,%s,%.17g\n",z->coarse_t[0],z->coarse_cause[0],z->coarse_R[0],z->coarse_t[1],z->coarse_cause[1],z->coarse_R[1]);
    }
    i=fclose(f);
    if(!i){char metadata[1100];FILE*mf;snprintf(metadata,sizeof(metadata),"%s.meta.json",c.c.out);mf=fopen(metadata,"w");
        if(!mf)i=1;else{
            fprintf(mf,"{\"schema_version\":2,\"rng\":\"%s\",\"ntraj\":%d,\"tag_count\":%d,\"tag_row_count\":%d,\"seed\":%llu,\"start\":%llu,\"n\":%d,\"d\":%d,\"kappa\":%.17g,\"denominator\":%d,\"T\":%.17g,\"a\":%.17g,\"b\":%.17g,\"method\":\"%s\",\"level\":%d,\"interaction\":\"%s\",\"epsilon\":%.17g,\"tag_boundaries\":\"%s\",\"run_cpu_seconds\":%.17g,\"run_wall_seconds\":%.17g,\"requested_threads\":%d,\"hmax\":%.17g,\"c_brown\":%.17g,\"c_drift\":%.17g,\"c_stiff\":%.17g,\"explicit_caps_off\":%d,\"drift_multiplier\":%.17g,\"crossing\":\"%s\",\"boundary_factor\":%.17g,\"refine_factor\":%d,\"step_budget_base\":%llu,\"max_steps_allowed\":%llu,\"guard_enabled\":0,\"lookahead_stop\":0,\"no_noise\":%d,\"tags\":[",
                c.c.rc1_stream?"rc1":"threefry4x64-20",c.c.ntraj,c.count,c.c.ntraj*c.count,(unsigned long long)c.c.seed,(unsigned long long)c.c.start,c.c.n,c.c.d,c.c.kappa,c.c.denominator,c.c.T,c.c.a,c.c.b,c.c.method,c.c.level,c.c.interaction,c.c.epsilon,c.scaled?"scaled":"single",cpu,elapsed,c.c.threads,c.c.hmax,c.c.cb,c.c.cd,c.c.cl,c.drift_off,c.multiplier,c.c.crossing,c.c.boundary_factor,c.c.refine_factor,(unsigned long long)c.c.step_budget_base,(unsigned long long)c.c.max_steps,c.c.no_noise);
            for(j=0;j<c.count;j++)fprintf(mf,"%s%d",j?",":"",c.tags[j]);
            fprintf(mf,"],\"boundary_eta\":%.17g}\n",c.boundary_eta);if(fclose(mf))i=1;
        }}
    free(result);free(c.initial);
    if(i)return 3;
    printf("Wrote %d physical paths, %d tagged rows; wall %.6g CPU %.6g seconds.\n",c.c.ntraj,c.c.ntraj*c.count,elapsed,cpu);return 0;
}
