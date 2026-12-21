#!/bin/bash
set -eo pipefail
cd "$(dirname "$0")"
module load miniconda3/24.1.2-py310
export PYTHONNOUSERSITE=1
if [[ ! -x "$PWD/.env/bin/python" ]]; then
    conda create -y --prefix "$PWD/.env" python=3.12 pip
fi
"$PWD/.env/bin/python" -m pip install -r requirements.txt
"$PWD/.env/bin/python" -m pip check
