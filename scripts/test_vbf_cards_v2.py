import sys
import tempfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
import uproot
import generate_vbf_datacards_v2 as cards
from combine_vbf import th1


def check_cards(exclude):
    with tempfile.TemporaryDirectory() as tmp, patch.object(sys,"argv",
            ["generate","--era","2024","--shape-dir",tmp,"--output-dir",tmp,"--no-dy-shifts"] + (["--exclude-rare"] if exclude else [])):
        args = cards.parse_args()
        n = len(args.processes)
        rows = cards.mappings("2024",args)
        assert len([k for k in rows if k.startswith("THU_")]) == 19
        assert len([k for k in rows if k.startswith("PDFX")]) == 12
        assert all(set(rows[f"PDFX{i}DY"]) == {"DYJ2"} for i in range(3))
        assert all(set(rows[k]) == {"DYJ01","DYJ2"} for k in ("LHEFacDY","LHERenDY"))
        assert "DYJ01" not in rows["jerbarrel"]
        for reg in cards.REGIONS:
            path = Path(tmp)/f"vbf_ch3_vbfHmm_dnn_t_{reg}_2024_domain_withSyst_splitDY.root"
            with uproot.recreate(path) as f:
                keys = ["data_obs",*args.processes]
                keys += [p+"_"+k+d for row in rows.values() for p,k in row.items() for d in ("Up","Down")]
                for k in keys:
                    f[k] = th1(k,np.array([0.,.4,1.]),np.array([2.,3.]),np.array([7.,8.]))
        cards.main()
        txt = next(Path(tmp).glob("*.txt")).read_text()
        with uproot.open(next(Path(tmp).glob("*.inputs.root"))) as f:
            if exclude:
                assert "rare_hmm" not in txt and not any("rare_hmm" in k for k in f.keys())
            for line in txt.splitlines():
                a = line.split()
                if a[0] in ("process","rate") or (a[0]=="bin" and len(a)>3):
                    assert len(a)==1+2*n
                if len(a)<2 or a[1]!="shape":
                    continue
                assert len(a)==2+2*n
                for i,x in enumerate(a[2:]):
                    if x=="-":
                        continue
                    ch = cards.channel(args.prefix,"2024",cards.REGIONS[i//n])
                    for side in ("Up","Down"):
                        key = f"{ch}/{args.processes[i%n]}_{a[0]}{side}"
                        np.testing.assert_equal(f[key].variances(),[7.,8.])


def test_cards():
    check_cards(False)
    check_cards(True)


if __name__=="__main__":
    test_cards()
