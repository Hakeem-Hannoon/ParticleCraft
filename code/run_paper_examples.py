"""Run the four supplied paper examples, then prepare their standalone figure scripts."""
import argparse,subprocess,sys
from pathlib import Path
import cpc
HERE=Path(__file__).resolve().parent
def run(output):
    if not cpc.EXE.is_file():raise RuntimeError('Build the source first: python code/cpc.py build')
    configs=[cpc.INPUTS/f'{name}.json' for name in ('pair_k0','pair_k4','pair_k6','geometry')]
    subprocess.run([sys.executable,str(HERE/'cpc.py'),'sweep',str(Path(output).resolve()),*[str(p) for p in configs]],check=True)
    for config in configs:
        folder=Path(output).resolve()/config.stem
        subprocess.run([sys.executable,str(HERE/'cpc.py'),'summarize',str(folder)],check=True)
        command=[sys.executable,str(HERE/'cpc.py'),'analyze',str(folder)]
        if config.stem=='geometry':command.append('--geometry')
        subprocess.run(command,check=True)
    resolved=Path(output).resolve()
    subprocess.run([sys.executable,str(HERE/'make_figures.py'),str(resolved),
                    '--output',str(resolved.with_name(resolved.name+'_figures'))],check=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,default=HERE.parent/'results/paper');args=p.parse_args()
    run(args.output)
if __name__=='__main__':
    try:main()
    except (RuntimeError,subprocess.CalledProcessError) as exc:print(str(exc),file=sys.stderr);sys.exit(1)
