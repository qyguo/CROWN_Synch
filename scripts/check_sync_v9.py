"""Check the generated 2024 sync and VBF C++ without running over NanoAOD."""
from pathlib import Path
import re
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]


def check(directory, config, sample):
    output = directory / config / sample
    output.mkdir(parents=True)
    command = [
        sys.executable, "generate.py", "--template", "code_generation/analysis_template.cxx",
        "--subset-template", "code_generation/subset_template.cxx", "--output", str(output),
        "--analysis", "vbfhmm", "--config", config, "--scopes", "vbfhmm", "--shifts", "all",
        "--sample", sample, "--era", "2024", "--threads", "1", "--debug", "false",
        "--friends", "false", "--quantities-map", "none",
    ]
    proc = subprocess.run(command, cwd=root, capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(proc.stdout + proc.stderr)
    code = "\n".join(f.read_text() for f in output.rglob("*.cxx"))
    assert code.count("FilterJetMapEvents(") == int(config.endswith("_veto_events"))
    snapshot, = [line for line in code.splitlines() if 'Snapshot("ntuple"' in line]
    columns = set(re.findall(r'"([^"]+)"', snapshot))
    assert set("is_GGH is_VBF is_VH is_TTH is_SR is_SB is_ZCR".split()) <= columns
    assert not any("__" in k or k.endswith(("_up","_down","_variations")) for k in columns)
    assert "Electron_mvaIso_WP80" in code and "Electron_mvaNoIso_WP90" not in code
    assert "FilterFlagsAny(" not in code
    assert re.search(r"HighestPtOSPair\(.*70\.0, 150\.0\)", code)
    assert not columns.intersection({"LHE_pdf_weights", "PS_weights", "LHE_scale_weights"})
    assert "nbjets_loose > 1 || nbjets_medium > 0" in code
    print(sample, len(columns), "OK")

if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        for sample in ("data","dyjets","gghmm","vbfhmm","wjets"):
            check(Path(tmp), "vbfhmm_config_run3_SRSB_sync_v9", sample)
