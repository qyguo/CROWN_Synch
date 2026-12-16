import tempfile
from pathlib import Path
from types import SimpleNamespace
import uproot
import numpy as np
import skim_inc as s


def test_inclusive():
    with tempfile.TemporaryDirectory() as tmp:
        for name,mc,factor in [('DY_test',True,6),('MC_test',True,2),('data_test',False,1)]:
            x=np.ones(5)
            d={p+k:x for p in ['jet1_','jet2_','mu1_fsr_kit_bsc_','mu2_fsr_kit_bsc_','dimuon_fsr_kit_bsc_']
               for k in ['pt','eta','phi','mass']}
            d.update(run=x,lumi=x,nbjets_loose=x,nbjets_medium=x,nmuon_VHttH_extra=x,
                     nelectron_VHttH_extra=x,dijet_mass=x*400,event=np.arange(5),njets=np.arange(5),nmuons=x*2,nelectrons=x*0,
                     mu1_fromH_charge=x,mu1_fromH_ptErr=x,mu2_fromH_ptErr=x,
                     dimuon_fsr_kit_bsc_mass=np.array([70.,110.,125.,150.,130.]),
                     trg_single_mu24=np.array([1,1,1,1,0]))
            for i,k in enumerate(s.CHANNELS):
                d[k]=np.arange(5)%4==i
            for i,k in enumerate(s.REGIONS):
                d[k]=np.array([0,1,2,1,2])==i
            if mc:
                d.update({k:x for k in s.FACTORS})
                d.update(genvbffilter_flag=np.arange(5)%2,genWeight=np.array([-1.,1,1,1,1]),w_perjet=2*x,w_DY=3*x)
            src=Path(tmp)/(name+'.root')
            dst=Path(tmp)/'output.root'
            with uproot.recreate(src) as f:
                f.mktree("ntuple",{k:v.dtype for k,v in d.items()}).extend(d)
            args=SimpleNamespace(input=str(src),output=dst,year="2024",chunksize=2,
                xs_pb=1 if mc else None,lumi_pb=2 if mc else None,sumw=2 if mc else None,
                dy_filter=None,keep_trigger_fail=False)
            s.skim(args)
            with uproot.open(dst) as f:
                a=f['ntuple'].arrays(library='np')
                np.testing.assert_equal(a['cate_index'],[1,2,3,4])
                np.testing.assert_equal(a['eventWeight'],np.array([-1 if mc else 1,1,1,1])*factor)
                np.testing.assert_equal(a['R_pT'][:2],[-100,-100])
            args.compact=True
            args.output=Path(tmp)/"compact.root"
            s.skim(args)
            args.slim_existing=True
            args.input=str(dst)
            args.output=Path(tmp)/"slim.root"
            s.skim(args)
            for output in ("compact.root","slim.root"):
                with uproot.open(Path(tmp)/output) as f:
                    b=f["ntuple"].arrays(library="np")
                    assert len(b)==len(s.COMPACT)+int(mc)
                    for k in b:
                        np.testing.assert_equal(b[k],a[k])


if __name__=="__main__":
    test_inclusive()
