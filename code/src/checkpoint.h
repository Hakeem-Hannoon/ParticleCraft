/* r006m tail: exact accepted-state restart. No changes to integration or RNG.
 * Same x86-64 ABI and generic executable required. Scratch vectors are rebuilt.
 * Only the occupied Brownian stack is serialized. Atomic commit, checksum,
 * configuration fingerprint and explicit version prevent partial/wrong resumes. */
#ifndef _WIN32
#include <unistd.h>
#include <fcntl.h>
#endif
typedef struct {
    uint64_t version, config, bytes_result, bytes_brownian, id;
    CloseResult result;
    Brownian brownian;
    double ell,L;
} CloseCheckpoint;
static void ck_fatal(const char *message){fprintf(stderr,"CHECKPOINT ERROR: %s\n",message);fflush(stderr);exit(86);}
static uint64_t ck_hash(uint64_t hash,const void *data,size_t size){
    const unsigned char *p=(const unsigned char*)data;size_t i;
    for(i=0;i<size;i++){hash^=p[i];hash*=UINT64_C(1099511628211);}return hash;
}
static uint64_t ck_config(const CloseConfig*c){
    Config q=c->c;uint64_t hash=UINT64_C(14695981039346656037);
    /* These identify transport/batching only, not the mathematical path. */
    memset(q.out,0,sizeof(q.out));memset(q.case_id,0,sizeof(q.case_id));memset(q.replicate,0,sizeof(q.replicate));
    q.start=0;q.ntraj=0;q.threads=0;
    hash=ck_hash(hash,&q,sizeof(q));hash=ck_hash(hash,c->tags,sizeof(c->tags));
    hash=ck_hash(hash,&c->count,sizeof(c->count));hash=ck_hash(hash,&c->scaled,sizeof(c->scaled));
    hash=ck_hash(hash,&c->drift_off,sizeof(c->drift_off));hash=ck_hash(hash,&c->multiplier,sizeof(c->multiplier));
    hash=ck_hash(hash,&c->boundary_eta,sizeof(c->boundary_eta));
    return ck_hash(hash,c->initial,(size_t)q.n*q.d*sizeof(double));
}
static int ck_name(char *out,size_t cap,uint64_t id,const char *suffix){
    const char *directory=getenv("SDE_CHECKPOINT_DIR");int n;
    if(!directory||!*directory)return 0;
    n=snprintf(out,cap,"%s/path_%llu%s",directory,(unsigned long long)id,suffix);
    if(n<0||(size_t)n>=cap)ck_fatal("path too long");
    return 1;
}
static void ck_commit(FILE*f,const char *tmp,const char *dest){
    if(fflush(f))ck_fatal("flush failed");
#ifndef _WIN32
    if(fsync(fileno(f)))ck_fatal("fsync failed");
#endif
    if(fclose(f))ck_fatal("close failed");
#ifdef _WIN32
    if(!MoveFileExA(tmp,dest,MOVEFILE_REPLACE_EXISTING|MOVEFILE_WRITE_THROUGH))ck_fatal("replace failed");
#else
    if(rename(tmp,dest))ck_fatal("rename failed");
    {const char *dir=getenv("SDE_CHECKPOINT_DIR");int fd=open(dir,O_RDONLY);
     if(fd<0)ck_fatal("directory open failed");
     if(fsync(fd)){close(fd);ck_fatal("directory sync failed");}close(fd);}
#endif
}
static void ck_transfer(FILE*f,void *data,size_t size,int writing,uint64_t *hash){
    if((writing?fwrite(data,1,size,f):fread(data,1,size,f))!=size)ck_fatal("short checkpoint read/write");
    *hash=ck_hash(*hash,data,size);
}
static int ck_load(const CloseConfig*c,uint64_t id,CloseResult*r,Brownian*w,double*x,double*b,double*ell,double*L){
    char name[2048];FILE*f;CloseCheckpoint h;uint64_t hash=UINT64_C(14695981039346656037),expected;
    double *inc=w->inc,*pending=w->pending,*normal=w->normal;size_t D=(size_t)w->D;
    if(!ck_name(name,sizeof(name),id,".bin"))return 0;
    f=fopen(name,"rb");if(!f){if(errno==ENOENT)return 0;ck_fatal("cannot open existing checkpoint");}
    ck_transfer(f,&h,sizeof(h),0,&hash);
    if(h.version!=1||h.config!=ck_config(c)||h.id!=id||h.bytes_result!=sizeof(*r)||h.bytes_brownian!=sizeof(*w)||
       h.brownian.D!=(int)D||h.brownian.seed!=c->c.seed||h.brownian.traj!=id||h.brownian.top<0||h.brownian.top>TREE_DEPTH+1||
       h.brownian.depth<0||h.brownian.depth>TREE_DEPTH||h.brownian.inc||h.brownian.pending||h.brownian.normal)
        ck_fatal("version, ABI, parameters or Brownian state differs");
    ck_transfer(f,x,D*sizeof(double),0,&hash);ck_transfer(f,b,D*sizeof(double),0,&hash);
    ck_transfer(f,inc,D*sizeof(double),0,&hash);ck_transfer(f,pending,D*(size_t)h.brownian.top*sizeof(double),0,&hash);
    if(fread(&expected,sizeof(expected),1,f)!=1||expected!=hash||fgetc(f)!=EOF)ck_fatal("checkpoint checksum/length differs");
    if(fclose(f))ck_fatal("read close failed");
    *r=h.result;*w=h.brownian;w->inc=inc;w->pending=pending;w->normal=normal;*ell=h.ell;*L=h.L;
    fprintf(stderr,"Resumed path %llu at step %llu, physical time %.17g\n",(unsigned long long)id,(unsigned long long)r->path.steps,r->path.t);fflush(stderr);
    return 1;
}
static void ck_save(const CloseConfig*c,uint64_t id,const CloseResult*r,const Brownian*w,const double*x,const double*b,double ell,double L,double wall){
    char name[2048],tmp[2060];FILE*f;CloseCheckpoint h;uint64_t hash=UINT64_C(14695981039346656037);size_t D=(size_t)w->D;
    if(!ck_name(name,sizeof(name),id,".bin"))return;
    memset(&h,0,sizeof(h));h.version=1;h.config=ck_config(c);h.bytes_result=sizeof(*r);h.bytes_brownian=sizeof(*w);h.id=id;
    h.result=*r;h.result.path.wall=wall;h.brownian=*w;h.brownian.inc=h.brownian.pending=h.brownian.normal=NULL;h.ell=ell;h.L=L;
    snprintf(tmp,sizeof(tmp),"%s.tmp",name);f=fopen(tmp,"wb");if(!f)ck_fatal("cannot create checkpoint temporary");
    ck_transfer(f,&h,sizeof(h),1,&hash);ck_transfer(f,(void*)x,D*sizeof(double),1,&hash);ck_transfer(f,(void*)b,D*sizeof(double),1,&hash);
    ck_transfer(f,w->inc,D*sizeof(double),1,&hash);ck_transfer(f,w->pending,D*(size_t)w->top*sizeof(double),1,&hash);
    if(fwrite(&hash,sizeof(hash),1,f)!=1)ck_fatal("checksum write failed");
    ck_commit(f,tmp,name);
    ck_name(name,sizeof(name),id,".json");snprintf(tmp,sizeof(tmp),"%s.tmp",name);f=fopen(tmp,"wb");if(!f)ck_fatal("progress file open failed");
    fprintf(f,"{\"trajectory_id\":%llu,\"steps\":%llu,\"max_steps\":%llu,\"physical_time\":%.17g,\"horizon\":%.17g,\"accumulated_wall_seconds\":%.17g,\"epoch\":%lld}\n",
        (unsigned long long)id,(unsigned long long)r->path.steps,(unsigned long long)c->c.max_steps,r->path.t,c->c.T,wall,(long long)time(NULL));
    ck_commit(f,tmp,name);
}
