source /cvmfs/sft.cern.ch/lcg/views/LCG_107_cuda/x86_64-el9-gcc11-opt/setup.sh || return 1
export PYTHONPATH="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd):${PYTHONPATH:-}"
python3 -c "import awkward, uproot, numpy; print(uproot.__version__, awkward.__version__, numpy.__version__)"
