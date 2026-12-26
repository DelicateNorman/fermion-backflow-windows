#!/bin/sh
set -eu
python3 -B -c 'if not __debug__: raise RuntimeError("Enable assertions.")'
python3 -B witness.py
python3 -B witness.py short.json
python3 -B cross.py
python3 -B controls.py
python3 -B pair.py
