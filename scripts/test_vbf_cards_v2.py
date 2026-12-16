import sys
import tempfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
import uproot
import generate_vbf_datacards_v2 as cards
from combine_vbf import th1


def test_cards():
    with tempfile.TemporaryDirectory() as tmp, patch.object(sys,"argv",
            ["generate","--era","2024","--shape-dir",tmp,"--output-dir",tmp,"--no-dy-shifts"]):
        args = cards.parse_args()
        rows = cards.mappings("2024",args)
        assert len([k for k in rows if k.startswith("THU_")]) == 19
        assert len([k for k in rows if k.startswith("PDFX")]) == 12
        assert set(rows["PDFX0DY"]) == {"DYJ01","DYJ2"}
        assert "DYJ01" not in rows["jerbarrel"]
        for reg in cards.REGIONS:
            path = Path(tmp)/f"vbf_ch3_vbfHmm_dnn_t_{reg}_2024_domain_withSyst_splitDY.root"
            with uproot.recreate(path) as f:
                keys = ["data_obs",*cards.PROCESSES]
                keys += [p+"_"+k+d for row in rows.values() for p,k in row.items() for d in ("Up","Down")]
                for k in keys:
                    f[k] = th1(k,np.array([0.,.4,1.]),np.array([2.,3.]),np.array([7.,8.]))
        cards.main()
        txt = next(Path(tmp).glob("*.txt")).read_text()
        with uproot.open(next(Path(tmp).glob("*.inputs.root"))) as f:
            for line in txt.splitlines():
                a = line.split()
                if len(a)<2 or a[1]!="shape":
                    continue
                assert len(a)==22
                for i,x in enumerate(a[2:]):
                    if x=="-":
                        continue
                    ch = cards.channel(args.prefix,"2024",cards.REGIONS[i//10])
                    for side in ("Up","Down"):
                        key = f"{ch}/{cards.PROCESSES[i%10]}_{a[0]}{side}"
                        np.testing.assert_equal(f[key].variances(),[7.,8.])


if __name__=="__main__":
    test_cards()
