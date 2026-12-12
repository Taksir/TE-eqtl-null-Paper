#!/usr/bin/env bash
# Rebuild the software environment on a clean container (Ubuntu, 4 cores, 16 GB RAM).
# Usage: bash env/setup.sh
set -euo pipefail
export DEBIAN_FRONTEND=noninteractive
if ! command -v bcftools >/dev/null || ! command -v plink2 >/dev/null; then
  apt-get update -qq
  apt-get install -y -qq bcftools tabix plink2
fi
python3 -m pip install -q -r "$(dirname "$0")/requirements.txt"
echo "bcftools: $(bcftools --version | head -1)"
echo "plink2:   $(plink2 --version)"
python3 -c "import numpy, scipy, pandas; print('numpy', numpy.__version__, 'scipy', scipy.__version__, 'pandas', pandas.__version__)"
