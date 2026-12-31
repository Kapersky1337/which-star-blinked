#!/bin/sh
set -eu
cd "$(dirname "$0")"
python -B clocks.py
python -B witness.py
python -B verify.py
python -B half.py
python -B aperture.py
python -B motion.py
