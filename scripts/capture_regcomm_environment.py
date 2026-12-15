"""Capture runtime identity and numerical build metadata without collecting data."""
import argparse
from contextlib import redirect_stdout
from io import StringIO
import json
import platform
from pathlib import Path
import subprocess
import sys
import importlib.metadata
import numpy as np
import scipy
import scgeo

p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args()
def version(name):
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None

builds={}
for name,module in [('numpy',np),('scipy',scipy)]:
    stream=StringIO()
    with redirect_stdout(stream):module.show_config()
    builds[name]=stream.getvalue()
report={'python':sys.version,'executable':sys.executable,'platform':platform.platform(),
        'machine':platform.machine(),'scgeo_file':scgeo.__file__,'scgeo_version':scgeo.__version__,
        'numerical_builds':builds,'pip_freeze':subprocess.check_output([sys.executable,'-m','pip','freeze'],text=True),
        'dependency_versions':{name:version(name) for name in ['numpy','scipy','pandas','anndata','scanpy','scikit-learn','scrublet','annoy','cellphonedb','matplotlib']}}
Path(a.output).write_text(json.dumps(report,indent=2)+'\n')
