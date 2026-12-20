"""Install JuSpace into a project-local environment on Windows/macOS/Linux."""
import argparse
from pathlib import Path
import subprocess
import sys
import venv

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--skip-assets',action='store_true',help='Install software only; download templates later.')
    parser.add_argument('--test',action='store_true',help='Also install test dependencies.')
    args = parser.parse_args()
    if sys.version_info < (3,12):
        parser.error('Python 3.12 or newer is required. Install it and rerun setup.')
    root = Path(__file__).resolve().parents[1]
    environment = root/'.venv'
    python = environment/('Scripts/python.exe' if sys.platform == 'win32' else 'bin/python')
    if not python.exists():
        venv.EnvBuilder(with_pip=True).create(environment)
    package = str(root)+('[test]' if args.test else '')
    subprocess.run([str(python),'-m','pip','install','-e',package],check=True,cwd=root)
    if not args.skip_assets:
        subprocess.run([str(python),str(root/'scripts/download_assets.py')],check=True,cwd=root)
    print('Ready. Use launch.bat (Windows), launch.command (macOS), or ./launch.sh (Linux).')

if __name__ == '__main__':
    main()
