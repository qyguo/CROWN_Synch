"""One text file per MC sample, one original NanoAOD path/URL per line."""
import argparse
import json
from pathlib import Path
import numpy as np
import uproot


def collect(paths):
    if not paths or len(set(paths)) != len(paths):
        raise ValueError("Empty or duplicate file list")
    total = {"genEventSumw":0.}
    for path in paths:
        with uproot.open(path) as f:
            runs = f["Runs"]
            for row in runs.arrays(["genEventSumw","LHEPdfSumw","LHEScaleSumw"]):
                w = float(row.genEventSumw)
                if not np.isfinite(w) or w == 0:
                    raise ValueError(f"Invalid run sum in {path}")
                total["genEventSumw"] += w
                for name in ("LHEPdfSumw","LHEScaleSumw"):
                    v = np.asarray(row[name],dtype=float)
                    a = total.setdefault(name,np.zeros_like(v))
                    if a.shape != v.shape or not v.size or not np.isfinite(v).all():
                        raise ValueError(f"Invalid or inconsistent {name} in {path}")
                    a += w*v
    if not total["genEventSumw"]:
        raise ValueError("Zero total generator weight")
    return dict(files=len(paths), **{k:np.asarray(v).tolist() for k,v in total.items()})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("lists", nargs="+", type=Path)
    p.add_argument("-o", type=Path, required=True)
    args = p.parse_args()
    args.o.mkdir(parents=True,exist_ok=True)
    errors = []
    for file in args.lists:
        try:
            lines = [s.strip() for s in file.read_text().splitlines()]
            result = collect([s for s in lines if s and not s.startswith("#")])
            output = args.o/(file.stem+".json")
            output.write_text(json.dumps(result,indent=2,allow_nan=False))
            print(output, result["files"], result["genEventSumw"], flush=True)
        except Exception as exc:
            errors.append(str(file))
            print("[FAILED]", file, exc, flush=True)
    if errors:
        raise SystemExit("Failed samples: "+", ".join(errors))
