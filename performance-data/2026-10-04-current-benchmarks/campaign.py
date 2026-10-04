from pathlib import Path
import subprocess
HERE=Path(__file__).resolve().parent
for name in ('run.py','extra.py','external.py'):
    print('START',name,flush=True)
    subprocess.run(['python3',str(HERE/name)],check=True)
    print('DONE',name,flush=True)
