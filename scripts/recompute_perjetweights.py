#!/usr/bin/env python3
"""Re-evaluate stored full-jet inputs; write an entry-aligned friend TTree."""
import argparse
import json
import numpy as np
import uproot
import correctionlib


def calculate(data, cs, keys):
    result = np.ones((len(data['event']), len(keys)))
    for row, indices in enumerate(data['good_jet_collection']):
        for column, key in enumerate(keys):
            value = 1.
            for i in indices:
                value *= cs['jet_weight'].evaluate(key,
                    int(data['Jet_genJetIdx'][row][i] >= 0),
                    float(data['Jet_eta'][row][i]), float(data['Jet_pt_corrected'][row][i]))
            nj = len(indices)
            if data['is_dyjets'][row]:
                value *= cs['dy_g'].evaluate(key, int(data['is_vbf_anypair'][row]),
                    nj, float(data['dimuon_fsr_kit_bsc_pt'][row]))
            elif data['is_wjets'][row]:
                value *= cs['wjets_g'].evaluate(key, nj)
            result[row, column] = value
    if not np.all(np.isfinite(result)):
        raise ValueError('Nonfinite weight')
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('-i', '--input', required=True)
    p.add_argument('-o', '--output', required=True)
    p.add_argument('--json', required=True)
    p.add_argument('--tree', default='ntuple')
    args = p.parse_args()
    import gzip
    opener = gzip.open if args.json.endswith('.gz') else open
    with opener(args.json, 'rt') as source:
        schema = json.load(source)
    correction = next(c for c in schema['corrections'] if c['name']=='jet_weight')
    keys = [x['key'] for x in correction['data']['content']]
    cs = correctionlib.CorrectionSet.from_file(args.json)
    columns = ['run','lumi','event','good_jet_collection','Jet_pt_corrected','Jet_eta',
               'Jet_genJetIdx','is_vbf_anypair','dimuon_fsr_kit_bsc_pt','is_dyjets','is_wjets']
    with uproot.recreate(args.output) as output:
        output['perjet_variation_order'] = json.dumps(keys)
        tree = output.mktree('perjetweights', {'run':'uint64','lumi':'uint64','event':'uint64',
                **{f'perjet_{key}':'float64' for key in keys}})
        for data in uproot.iterate(f'{args.input}:{args.tree}', expressions=columns,
                                  library='ak', step_size='25 MB'):
            weights = calculate(data, cs, keys)
            result = {name: np.asarray(data[name], dtype=np.uint64) for name in ('run','lumi','event')}
            result.update({f'perjet_{key}': weights[:,j] for j,key in enumerate(keys)})
            tree.extend(result)


if __name__ == '__main__':
    main()
