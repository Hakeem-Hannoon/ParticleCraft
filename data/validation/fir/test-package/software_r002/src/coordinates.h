/* Observations at accepted numerical states. No RNG calls or step changes.
 * The committed byte length/hash and trigger state live in the exact checkpoint.
 * Restart validates the committed prefix and discards uncommitted trailing bytes. */
static void obs_name(char *name,size_t size){
 const char *dir=getenv("SDE_CHECKPOINT_DIR");
 if(!dir||!*dir)ck_fatal("coordinate output requires checkpoint directory");
 if(snprintf(name,size,"%s/coordinates.jsonl",dir)>=(int)size)ck_fatal("coordinate path too long");
}
static void obs_sync(void){
 char name[2048];FILE*f;obs_name(name,sizeof(name));f=fopen(name,"ab");
 if(!f)ck_fatal("coordinate sync open");
 if(fflush(f))ck_fatal("coordinate flush");
#ifndef _WIN32
 if(fsync(fileno(f)))ck_fatal("coordinate fsync");
#else
 if(_commit(_fileno(f)))ck_fatal("coordinate commit");
#endif
 if(fclose(f))ck_fatal("coordinate close");
}
static void obs_init(CloseResult*r){
 char name[2048],buffer[8192];FILE*f;uint64_t left=r->obs_bytes,hash=UINT64_C(14695981039346656037);
 obs_name(name,sizeof(name));f=fopen(name,r->obs_bytes?"r+b":"w+b");
 if(!f)ck_fatal("missing committed coordinate file");
 while(left){size_t n=left<sizeof(buffer)?(size_t)left:sizeof(buffer);
  if(fread(buffer,1,n,f)!=n)ck_fatal("short committed coordinates");
  hash=ck_hash(hash,buffer,n);left-=n;
 }
 if(r->obs_bytes&&hash!=r->obs_hash)ck_fatal("coordinate prefix checksum mismatch");
#ifdef _WIN32
 if(_chsize_s(_fileno(f),r->obs_bytes))ck_fatal("coordinate truncate");
#else
 if(ftruncate(fileno(f),(off_t)r->obs_bytes))ck_fatal("coordinate truncate");
#endif
 if(fclose(f))ck_fatal("coordinate initialization close");
 r->obs_hash=hash;
}
static void obs_emit(const CloseConfig*c,CloseResult*r,const double*x,const char*reason,int tag,double target){
 char name[2048];size_t D=(size_t)c->c.n*c->c.d,cap=D*32+512,pos=0,i;char*line=malloc(cap);FILE*f;
 if(!line)ck_fatal("coordinate allocation");
 pos+=(size_t)snprintf(line+pos,cap-pos,"{\"step\":%llu,\"time\":%.17g,\"reason\":\"%s\",\"k\":%d,\"target\":%.17g,\"n\":%d,\"d\":%d,\"x\":[",(unsigned long long)r->path.steps,r->path.t,reason,tag,target,c->c.n,c->c.d);
 for(i=0;i<D;i++){if(!isfinite(x[i]))ck_fatal("nonfinite coordinate");pos+=(size_t)snprintf(line+pos,cap-pos,"%s%.17g",i?",":"",x[i]);}
 pos+=(size_t)snprintf(line+pos,cap-pos,"]}\n");
 if(pos>=cap)ck_fatal("coordinate buffer overflow");
 obs_name(name,sizeof(name));f=fopen(name,"ab");if(!f)ck_fatal("coordinate append");
 if(fwrite(line,1,pos,f)!=pos||fclose(f))ck_fatal("coordinate write");
 r->obs_bytes+=pos;r->obs_hash=ck_hash(r->obs_hash,line,pos);free(line);
}
static void obs_update(const CloseConfig*c,CloseResult*r,const double*x,int samples){
 static const double stages[]={.8,.5,.25,.1,.05};int j,m;
 if(!samples)return;
 if(!r->obs_initial){obs_emit(c,r,x,"initial",c->c.n,0);r->obs_initial=1;}
 while(r->obs_index<(uint64_t)samples){
  double f=(r->obs_index+1.0)/samples,target=c->c.T*f*f;
  if(r->path.t<target)break;
  obs_emit(c,r,x,"time",c->c.n,target);r->obs_index++;
 }
 for(j=0;j<c->count;j++){
  double mean[128],R; /* d is at most 3 in this release; explicit bound below. */
  if(c->c.d>128)ck_fatal("observation dimension exceeds supported bound");
  R=spread(x,c->tags[j],c->c.d,mean);
  for(m=0;m<5;m++)if(!(r->obs_stages[j]&(1u<<m))&&R<=r->tag[j].R0*stages[m]){
   obs_emit(c,r,x,"stage",c->tags[j],r->tag[j].R0*stages[m]);r->obs_stages[j]|=1u<<m;
  }
  if(r->tag[j].done&&!(r->obs_events&(UINT64_C(1)<<j))){
   obs_emit(c,r,x,"event",c->tags[j],r->tag[j].t);r->obs_events|=UINT64_C(1)<<j;
  }
 }
}
