"""Start the local web workbench with explicit runtime and state paths."""

import argparse
import os
from pathlib import Path

import uvicorn

from .app import create_app


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--port', type=int, default=8766)
    parser.add_argument('--state', type=Path)
    parser.add_argument('--rna-runner', type=Path)
    parser.add_argument('--rna-python', type=Path)
    args = parser.parse_args()
    for key, name in ((args.state, 'BIOHARNESS_STATE'), (args.rna_runner, 'BIOHARNESS_RNA_RUNNER'),
                      (args.rna_python, 'BIOHARNESS_PYTHON')):
        if key:
            os.environ[name] = str(key.expanduser().resolve())
    uvicorn.run(create_app(), host='127.0.0.1', port=args.port)


if __name__ == '__main__':
    main()
