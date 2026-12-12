"""Run the whole pipeline: python run_all.py [config.toml]"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
for step in ("methods.py", "01_prepare_dem.py", "02_streams.py", "03_metrics.py", "04_relationships.py", "05_validate_tecdem.py", "06_terraces.py", "07_lithology.py"):
    print(f"\n=== {step} ===", flush=True)
    subprocess.run([sys.executable, str(HERE / step), *sys.argv[1:]], cwd=HERE, check=True)
