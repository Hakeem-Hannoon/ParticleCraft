"""Verify batch continuation using durable entry records, not optional Slurm counters."""
import json,os,socket,time,uuid
from pathlib import Path

def begin(root,environ=None):
    env=os.environ if environ is None else environ
    root=Path(root);path=root/'ALLOCATIONS.json'
    entries=json.loads(path.read_text()) if path.exists() else []
    task={key:env[key] for key in ('SLURM_ARRAY_JOB_ID','SLURM_ARRAY_TASK_ID')}
    if len(entries)>=2:raise RuntimeError('Two allocation entries already recorded; stopping to bound this acceptance test.')
    if entries and any(entries[0][key]!=value for key,value in task.items()):
        raise RuntimeError('The resumed array identity differs from the original test.')
    entry=dict(**task,job_id=env['SLURM_JOB_ID'],hostname=socket.gethostname(),pid=os.getpid(),
               entered_epoch=time.time(),invocation_id=uuid.uuid4().hex,
               optional_slurm_restart_count=env.get('SLURM_RESTART_COUNT'))
    entries.append(entry)
    tmp=path.with_suffix('.json.part');tmp.write_text(json.dumps(entries,indent=2));os.replace(tmp,path)
    return entry

def verify(entries,attempts):
    if len(entries)!=2:raise ValueError('Expected two separately recorded batch invocations.')
    first,second=entries
    if first['invocation_id']==second['invocation_id']:raise ValueError('Duplicate invocation identity.')
    for key in ('SLURM_ARRAY_JOB_ID','SLURM_ARRAY_TASK_ID'):
        if first[key]!=second[key]:raise ValueError('Array identity changed across the continuation.')
    if [a['exit_code'] for a in attempts]!=[75,0]:raise ValueError('Expected one checkpoint followed by successful continuation.')
    if not first['entered_epoch']<=attempts[0]['started_epoch']<attempts[0]['started_epoch']+attempts[0]['elapsed_seconds']<=second['entered_epoch']<=attempts[1]['started_epoch']:
        raise ValueError('Batch entries and checkpoint attempts are not in the required chronological order.')
    for entry,attempt in zip(entries,attempts):
        if entry['job_id']!=attempt['job_id'] or entry['hostname']!=attempt['hostname']:
            raise ValueError('Worker attempt does not belong to its recorded batch invocation.')
    return dict(restart_count=1,restart_count_source='Two batch invocations of the same array task; checkpoint and successful continuation timestamps matched',
                first_host=first['hostname'],resumed_host=second['hostname'])
