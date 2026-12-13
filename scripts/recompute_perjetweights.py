#!/usr/bin/env python3
"""Re-evaluate stored full-jet inputs; write an entry-aligned friend TTree."""
import argparse
import json
import numpy as np
import awkward as ak
from pathlib import Path
import uproot
import correctionlib


def calculate(data, cs, keys, suffix=""):
    indices = data["good_jet_collection" + suffix]
    counts = ak.to_numpy(ak.num(indices, axis=1))
    if ak.any(indices < 0):
        raise ValueError("Invalid negative good-jet index")

    def jets(name):
        return ak.to_numpy(ak.flatten(data[name][indices]))

    pt = jets("Jet_pt_corrected" + suffix).astype(float)
    eta = jets("Jet_eta").astype(float)
    matched = (jets("Jet_genJetIdx") >= 0).astype(np.int64)
    dy = ak.to_numpy(data["is_dyjets"]).astype(bool)
    w = ak.to_numpy(data["is_wjets"]).astype(bool)
    if np.any(dy & w):
        raise ValueError("An event cannot be both DY and W+jets")
    vbf = ak.to_numpy(data["is_vbf_leading" + suffix]).astype(np.int64)
    ptll = ak.to_numpy(data["dimuon_fsr_kit_bsc_pt"]).astype(float)
    result = np.ones((len(counts), len(keys)))
    for column, key in enumerate(keys):
        if len(pt):
            values = cs["jet_weight"].evaluate(key, matched, eta, pt)
            result[:, column] = ak.to_numpy(ak.prod(ak.unflatten(values, counts), axis=1))
        if dy.any():
            result[dy, column] *= cs["dy_g"].evaluate(key, vbf[dy], counts[dy], ptll[dy])
        if w.any():
            result[w, column] *= cs["wjets_g"].evaluate(key, counts[w])
    if not np.all(np.isfinite(result)):
        raise ValueError('Nonfinite weight')
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('-i', '--input', required=True)
    p.add_argument('-o', '--output', required=True)
    p.add_argument('--json', required=True)
    p.add_argument('--tree', default='ntuple')
    p.add_argument("--shift", default="", help="Optional jet variation, e.g. jerbarrelUp")
    args = p.parse_args()
    suffix = "__" + args.shift.lstrip("_") if args.shift else ""
    if Path(args.input).resolve() == Path(args.output).resolve():
        p.error("Use a separate friend file for output")
    import gzip
    opener = gzip.open if args.json.endswith('.gz') else open
    with opener(args.json, 'rt') as source:
        schema = json.load(source)
    correction = next(c for c in schema['corrections'] if c['name']=='jet_weight')
    keys = [x['key'] for x in correction['data']['content']]
    cs = correctionlib.CorrectionSet.from_file(args.json)
    columns = ['run','lumi','event','good_jet_collection'+suffix,'Jet_pt_corrected'+suffix,'Jet_eta',
               'Jet_genJetIdx','is_vbf_leading'+suffix,'dimuon_fsr_kit_bsc_pt','is_dyjets','is_wjets']
    with uproot.open(args.input) as source:
        missing = set(columns) - set(source[args.tree].keys())
        if missing:
            p.error(f"Missing MC branches: {sorted(missing)}")
    with uproot.recreate(args.output) as output:
        output["perjet_shift"] = suffix or "nominal"
        output['perjet_variation_order'] = json.dumps(keys)
        tree = output.mktree('perjetweights', {'run':'uint64','lumi':'uint64','event':'uint64',
                **{f'perjet_{key}':'float64' for key in keys}})
        for data in uproot.iterate(f'{args.input}:{args.tree}', expressions=columns,
                                  library='ak', step_size='25 MB'):
            weights = calculate(data, cs, keys, suffix)
            result = {name: np.asarray(data[name], dtype=np.uint64) for name in ('run','lumi','event')}
            result.update({f'perjet_{key}': weights[:,j] for j,key in enumerate(keys)})
            tree.extend(result)


if __name__ == '__main__':
    main()
