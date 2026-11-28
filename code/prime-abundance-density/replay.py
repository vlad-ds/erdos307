"""Compile and replay the integer certificate. Requires Python 3 and GCC or Clang."""
import argparse
import os
import shlex
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent

def compile_program(source, target):
    if os.environ.get('CC'):
        compiler = shlex.split(os.environ['CC'])
    elif sys.platform == 'darwin' and shutil.which('xcrun'):
        compiler = ['xcrun', '--sdk', 'macosx', 'clang']
    else:
        compiler = ['cc']
    subprocess.run([*compiler, '-O3', '-std=c11', str(ROOT/source), '-o', str(target)], check=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--independent', action='store_true', help='also run the slower second upper-bound calculation')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)
        exe=folder/'grouped'
        output=folder/'grid.out'
        compile_program('grouped.c',exe)
        with output.open('wb') as result:
            subprocess.run([str(exe),'4000000','16000000','15999806'],stdout=result,check=True)
        if output.read_bytes() != (ROOT/'grid-4m.out').read_bytes():
            raise RuntimeError('The recomputed integer grid differs from the supplied record.')
        result=subprocess.check_output([sys.executable,str(ROOT/'certificate.py'),str(output)])
        if result != (ROOT/'certificate-4m.out').read_bytes():
            raise RuntimeError('The recomputed rational certificate differs from the supplied record.')
        print(result.decode('ascii'),end='')
        if args.independent:
            exe=folder/'independent'
            output=folder/'middle.bin'
            compile_program('independent-upper.c',exe)
            with output.open('wb') as result:
                subprocess.run([str(exe)],stdout=result,check=True)
            subprocess.run([sys.executable,str(ROOT/'independent-upper.py'),str(output)],check=True)
if __name__=='__main__':
    main()
