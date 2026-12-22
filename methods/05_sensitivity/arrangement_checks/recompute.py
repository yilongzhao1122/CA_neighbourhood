"""Recompute from the archived subset in this bundle. Work on an extracted copy."""
from pathlib import Path
import subprocess,sys
base=Path(__file__).resolve().parents[1]
def run(name,*arguments):
    subprocess.run([sys.executable,str(base/'code'/name),*arguments],cwd=base,check=True)
run('radius.py','inputs/Reader')
run('analyse.py','inputs/Reader','inputs/Reference','inputs/Figure1')
run('distances.py')
run('read_clinker.py')
run('extended.py')
run('loci.py')
run('verify_tables.py')
if '--figures' in sys.argv:
    run('figures.py')
    run('reading_guide.py')
    run('manuscript.py')
