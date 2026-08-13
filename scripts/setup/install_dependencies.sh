#!/bin/bash
# Installs the software required to run this pipeline (see Table 1 / README).
# Tested on Ubuntu 22.04. Requires sudo for apt packages.
#
# This installs generic tooling (bedtools, bcftools, Java, PLINK2, Python
# libraries). It does NOT fetch pipeline-specific data/binaries
# (phyloP447way.bw, bigWigAverageOverBed, GEC.jar) - run
# download_public_inputs.sh from your decode working directory for those.
set -euo pipefail

echo "== apt packages (bedtools, bcftools, default-jre, curl, unzip) =="
sudo apt-get update
sudo apt-get install -y bedtools bcftools default-jre curl unzip

echo "== Python packages (pandas, plotly, scipy, kaleido) =="
python3 -m pip install --upgrade pip
python3 -m pip install \
    pandas==2.2.1 \
    plotly==5.19.0 \
    scipy==1.15.0 \
    kaleido==0.2.1

echo "== PLINK2 =="
if command -v plink2 >/dev/null 2>&1; then
    echo "plink2 already installed: $(plink2 --version 2>&1 | head -1)"
else
    cat <<'EOF'
plink2 not found on PATH. Install it manually from:
    https://www.cog-genomics.org/plink/2.0/
(download the Linux build, unzip, and place the plink2 binary on your PATH),
then re-run this script or continue to download_public_inputs.sh.
EOF
fi

echo
echo "Done. Software versions installed:"
echo "  Python:   $(python3 --version)"
echo "  bash:     $(bash --version | head -1)"
echo "  bedtools: $(bedtools --version)"
echo "  bcftools: $(bcftools --version | head -1)"
echo "  java:     $(java -version 2>&1 | head -1)"
python3 -m pip show pandas plotly scipy kaleido 2>/dev/null | grep -E "^(Name|Version):"

echo
echo "Next: run download_public_inputs.sh from your decode working directory,"
echo "then run_pipeline.sh."
