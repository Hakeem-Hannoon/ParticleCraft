"""Compute-node acceptance test. Numerical release files remain unchanged."""
import contextlib, csv, hashlib, io, json, os, shutil, subprocess, sys, time, traceback, zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'software_r002'))
import cpc, cluster
import allocation

def state(phase, **extra):
    cpc.write_json(ROOT/'STATUS.json',dict(phase=phase,epoch=time.time(),**extra))

def run_command(command, logfile):
    with (ROOT/logfile).open('w') as f:
        subprocess.run(command,cwd=cpc.HERE,stdout=f,stderr=subprocess.STDOUT,check=True)

def prepare():
    manifest=cpc.load(cpc.HERE/'FILE_MANIFEST.json')['sha256']
    for name,h in manifest.items():
        if cpc.sha(cpc.HERE/name)!=h:raise ValueError('Release checksum mismatch: '+name)
    if not cpc.EXE.exists():run_command([sys.executable,'cpc.py','build'],'build.log')
    if not (ROOT/'NATIVE_PASSED.json').exists():
        state('native checks')
        run_command([sys.executable,'-m','unittest','-v','test_package','test_release'],'native_tests.log')
        cpc.write_json(ROOT/'NATIVE_PASSED.json',dict(passed=True,build=cpc.load(cpc.EXE.parent/'BUILD.json')))
    (ROOT/'inputs').mkdir(exist_ok=True)
    (ROOT/'inputs/pair.txt').write_text('-1 0 0\n1 0 0\n')
    template=cpc.load(cpc.HERE/'examples/cloud6.json')
    for kappa in (0,4,6):
        cfg=json.loads(json.dumps(template))
        cfg.update(geometry='pair.txt',seed=str(20261102000+kappa),trajectories=256,coordinate_samples=8)
        cfg['parameters'].update(n=2,d=3,kappa=kappa,denominator=2,T=2,a=.05,b=4,level=3,
                                 tags=[2],tag_boundaries='single')
        p=ROOT/'inputs'/f'pair_k{kappa}.json'
        if not p.exists():cpc.write_json(p,cfg)
    shutil.copyfile(cpc.HERE/'geometry/n6_d3_g0.txt',ROOT/'inputs/cloud6.txt')
    template.update(geometry='cloud6.txt',trajectories=1)
    p=ROOT/'inputs/restart.json'
    if not p.exists():cpc.write_json(p,template)
    geometry=json.loads(json.dumps(template))
    geometry['parameters'].update(T=2,tags=[4,6])
    geometry['coordinate_samples']=64
    p=ROOT/'inputs/geometry.json'
    if not p.exists():cpc.write_json(p,geometry)

def calibration():
    if (ROOT/'CALIBRATION_PASSED.json').exists():return
    begun=time.monotonic()
    for j,kappa in enumerate((0,4,6)):
        config=ROOT/'inputs'/f'pair_k{kappa}.json'; out=ROOT/'results'/f'pair_k{kappa}'
        for i in range(256):
            if time.monotonic()-begun>420:raise RuntimeError('Calibration exceeded its seven-minute test budget; saved paths retained.')
            with contextlib.redirect_stdout(io.StringIO()):
                result=cpc.run_one(config,out,i,30,1,0)
            if result:raise RuntimeError('A calibration path exceeded its 30-second test slice; checkpoint retained.')
            if (i+1)%32==0:state('calibration',completed=j*256+i+1,total=768)
        cpc.summarize(out)
    if cpc.run_one(ROOT/'inputs/restart.json',ROOT/'results/baseline',0,30,1,0):
        raise RuntimeError('Uninterrupted comparison exceeded its test slice; checkpoint retained.')
    if cpc.run_one(ROOT/'inputs/geometry.json',ROOT/'results/geometry',0,30,1,0):
        raise RuntimeError('Geometry example exceeded its test slice; checkpoint retained.')
    cpc.write_json(ROOT/'CALIBRATION_PASSED.json',dict(completed=768,total=768))

def replay():
    spec_path=ROOT/'restart_settings.json'
    cfg=ROOT/'inputs/restart.json'; output=ROOT/'results/restarted'
    _,_,fingerprint=cpc.configuration(cfg)
    spec=dict(config=str(cfg),output=str(output),configuration_sha256=fingerprint,
              executable_sha256=cpc.sha(cpc.EXE),scheduler=dict(minutes=10))
    if not spec_path.exists():cpc.write_json(spec_path,spec)
    attempts=output/'path_000000/ATTEMPTS.json'
    history=cpc.load(attempts) if attempts.exists() else []
    first=not any(e['exit_code']==75 for e in history)
    original=subprocess.run
    def inject_once(command,*args,**kwargs):
        # Test-only fault injection invokes the engine's existing deterministic
        # checkpoint diagnostic. The public run_one and cluster.worker are unchanged.
        if first and isinstance(command,list) and command[0]==str(cpc.EXE):
            env=dict(kwargs['env']);env.update(SDE_CHECKPOINT_STEPS='7',SDE_CHECKPOINT_TEST_EXIT='1')
            kwargs['env']=env
            cpc.write_json(ROOT/'FORCED_CHECKPOINT.json',dict(step=7,job=os.environ.get('SLURM_JOB_ID')))
        return original(command,*args,**kwargs)
    state('checkpoint/requeue',allocation_number=len(cpc.load(ROOT/'ALLOCATIONS.json')))
    subprocess.run=inject_once
    try:cluster.worker(spec_path)
    finally:subprocess.run=original
    return (output/'path_000000/COMPLETE.json').exists()

def verify():
    left=ROOT/'results/baseline/path_000000'; right=ROOT/'results/restarted/path_000000'
    for folder in (left,right):cpc.verify_complete(folder)
    if (left/'coordinates.jsonl').read_bytes()!=(right/'coordinates.jsonl').read_bytes():
        raise ValueError('Restarted coordinates differ from uninterrupted coordinates.')
    def events(p):
        with p.open() as f:return [{k:v for k,v in r.items() if k!='physical_path_wall_seconds'} for r in csv.DictReader(f)]
    if events(left/'events.csv')!=events(right/'events.csv'):raise ValueError('Restarted events differ.')
    attempts=cpc.load(right/'ATTEMPTS.json')
    codes=[a['exit_code'] for a in attempts]
    if codes!=[75,0]:raise ValueError('Expected one checkpoint exit and one successful continuation: '+str(codes))
    continuation=allocation.verify(cpc.load(ROOT/'ALLOCATIONS.json'),attempts)
    receipts=list((ROOT/'results').glob('*/path_*/COMPLETE.json'))
    for p in receipts:cpc.verify_complete(p.parent)
    if len(receipts)!=771:raise ValueError('Missing result receipts.')
    evidence={}
    for key,cmd in [('hardware',['lscpu','-J']),('scheduler',['scontrol','show','job',os.environ['SLURM_JOB_ID'],'-o'])]:
        r=subprocess.run(cmd,capture_output=True,text=True);evidence[key]=dict(stdout=r.stdout,stderr=r.stderr,exit_code=r.returncode)
    report=dict(passed=True,calibration_paths=768,restart_exact=True,exit_codes=codes,
                **continuation,array_job=os.environ.get('SLURM_ARRAY_JOB_ID'),
                array_index=os.environ.get('SLURM_ARRAY_TASK_ID'),evidence=evidence,
                release_sha256=cpc.sha(ROOT/'software_r002.zip'))
    cpc.write_json(ROOT/'ACCEPTANCE.json',report)

def bundle():
    files=[]
    for directory in ('results','inputs'):
        files.extend(p for p in (ROOT/directory).rglob('*') if p.is_file() and p.name!='run.lock')
    for name in ('ACCEPTANCE.json','ERROR.json','STATUS.json','ALLOCATIONS.json','NATIVE_PASSED.json','CALIBRATION_PASSED.json','FORCED_CHECKPOINT.json','native_tests.log','build.log','restart_settings.json'):
        p=ROOT/name
        if p.is_file():files.append(p)
    files.extend(ROOT.glob('slurm*.out'))
    # Exact file bytes are hashed and archived together; no mutable later log reread.
    manifest={}; archive=ROOT/'RESULTS.zip'; tmp=ROOT/'RESULTS.zip.part'
    with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED) as z:
        for p in files:
            raw=p.read_bytes();name=p.relative_to(ROOT).as_posix()
            manifest[name]=hashlib.sha256(raw).hexdigest();z.writestr(name,raw)
        z.writestr('DOWNLOAD_MANIFEST.json',json.dumps(manifest,indent=2))
    os.replace(tmp,archive)
    cpc.write_json(ROOT/'READY.json',dict(bytes=archive.stat().st_size,sha256=cpc.sha(archive)))

def main():
    allocation.begin(ROOT)
    prepare();calibration()
    if not replay():return
    verify();state('PASS',completed=771,total=771);bundle()
    print('LIVE_SLURM_ACCEPTANCE_PASSED',flush=True)

if __name__=='__main__':
    try:main()
    except Exception as exc:
        cpc.write_json(ROOT/'ERROR.json',dict(error=str(exc),traceback=traceback.format_exc()))
        state('ATTENTION',error=str(exc))
        bundle()
        raise
