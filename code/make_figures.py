"""Build two standalone MATLAB scripts from a complete paper-example output folder."""
import argparse,json,math
from pathlib import Path
import cpc
from analysis import read_events
HERE=Path(__file__).resolve().parent
def wilson(m,n):
    z=1.959963984540054;p=m/n;den=1+z*z/n
    center=(p+z*z/(2*n))/den;half=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return max(0,center-half),min(1,center+half)
def verify_setting(root,name):
    config=cpc.INPUTS/f'{name}.json';cfg,_,identity=cpc.configuration(config)
    folders=sorted((root/name).glob('path_*'))
    if len(folders)!=cfg['trajectories']:raise ValueError(f'{name}: expected all {cfg["trajectories"]} completed paths.')
    for i,folder in enumerate(folders):
        receipt=cpc.verify_complete(folder)
        if receipt['trajectory_id']!=i or receipt['configuration_sha256']!=identity:
            raise ValueError('Output differs from the supplied example configuration: '+str(folder))
    return folders
def generate(results, output=None):
    root=Path(results).resolve();dest=Path(output).resolve() if output is not None else HERE.parent/'results/figures'
    supplied=(HERE.parent/'data').resolve()
    if (dest==root or root in dest.parents or dest in root.parents
            or dest==supplied or supplied in dest.parents or dest in supplied.parents):
        raise ValueError('Choose a figure output directory separate from input results and supplied evidence.')
    hashes={}
    first='''%% First-passage simulation and the backward equation
% Standalone: all observations are embedded. No custom dependencies.
clear; close all; clc;
%% Parameters and display
a=.05; b=4; R0=1; T=2; kappas=[0 4 6];
fontSize=12; colours=[0 .35 .65;.85 .33 .10;.25 .60 .35];
set(groot,'defaultTextInterpreter','latex','defaultAxesTickLabelInterpreter','latex','defaultLegendInterpreter','latex');
%% Time, inward fraction/lower/upper, outward fraction/lower/upper
'''
    for setting,kappa in enumerate((0,4,6),1):
        events=[]
        for folder in verify_setting(root,f'pair_k{kappa}'):
            path=folder/'events.csv';hashes[str(path.relative_to(root))]=cpc.sha(path)
            if cpc.load(folder/'events.csv.meta.json')['schema_version']==1:
                coords=folder/'coordinates.jsonl'
                hashes[str(coords.relative_to(root))]=cpc.sha(coords)
            events.extend(read_events(folder))
        if len(events)!=256:raise ValueError('Expected 256 pair outcomes per supplied setting.')
        rows=[]
        for j in range(1,9):
            t=j/4
            ma=sum(e['event_cause'] in ('inner','shifted_inner') and float(e['event_time'])<=t for e in events)
            mb=sum(e['event_cause'] in ('outer','shifted_outer') and float(e['event_time'])<=t for e in events)
            rows.append([t,ma/256,*wilson(ma,256),mb/256,*wilson(mb,256)])
        first+=f'data{{{setting}}}=['+';\n'.join(' '.join(format(v,'.17g') for v in row) for row in rows)+'];\n'
    first_script=first+(HERE/'figure_templates/pde_tail.txt').read_text()
    folder=verify_setting(root,'geometry')[0]
    path=folder/'events.csv';hashes[str(path.relative_to(root))]=cpc.sha(path)
    stops=[float(e['event_time']) for e in read_events(folder)]
    path=folder/'coordinates.jsonl';frames={}
    for line in path.read_text().splitlines():
        frame=json.loads(line)
        if frame['time']<=min(stops):frames[frame['step'],frame['time']]=frame
    frames=sorted(frames.values(),key=lambda f:f['time'])
    raw=';\n'.join(' '.join(format(v,'.17g') for v in [f['time'],*f['x']]) for f in frames)
    script=(HERE/'figure_templates/geometry_template.txt').read_text().replace('EMBEDDED_COORDINATES',raw)
    hashes[str(path.relative_to(root))]=cpc.sha(path)
    dest.mkdir(parents=True,exist_ok=True)
    (dest/'make_first_passage.m').write_text(first_script,encoding='utf-8')
    (dest/'make_geometry.m').write_text(script,encoding='utf-8')
    cpc.write_json(dest/'FIGURE_INPUTS.json',hashes)
    print('Verified all 769 paths. In MATLAB, change to',dest,'and run make_first_passage and make_geometry.')
def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('results',type=Path)
    parser.add_argument('--output',type=Path,help='Separate output directory (default: repository results/figures)')
    args=parser.parse_args();generate(args.results,args.output)
if __name__=='__main__':main()
