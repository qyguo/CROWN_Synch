#!/usr/bin/env python3
"""Re-evaluate selected or full jet inputs; write an entry-aligned friend TTree."""
import argparse
import json
import numpy as np
import awkward as ak
from pathlib import Path
import uproot
import correctionlib


def branch(key, name):
    return name if key == "nominal" else f"{name}__{key}"


def calculate(data, cs, keys, suffix=""):
    if "good_jet_pt" in data.fields:
        if suffix:
            raise ValueError("Compact ntuples contain only nominal jets")
        counts = ak.to_numpy(ak.num(data.good_jet_pt, axis=1))
        for field in ("good_jet_eta", "good_jet_genmatched"):
            if not np.array_equal(counts, ak.to_numpy(ak.num(data[field], axis=1))):
                raise ValueError("Inconsistent selected jet lengths")
        pt = ak.to_numpy(ak.flatten(data.good_jet_pt)).astype(float)
        eta = ak.to_numpy(ak.flatten(data.good_jet_eta)).astype(float)
        matched = ak.to_numpy(ak.flatten(data.good_jet_genmatched)).astype(np.int64)
    else:
        indices = data["good_jet_collection" + suffix]
        counts = ak.to_numpy(ak.num(indices, axis=1))
        if ak.any(indices < 0):
            raise ValueError("Invalid negative good-jet index")

        def jets(name):
            return ak.to_numpy(ak.flatten(data[name][indices]))

        pt = jets("Jet_pt_corrected" + suffix).astype(float)
        eta = jets("Jet_eta").astype(float)
        matched = (jets("Jet_genJetIdx") >= 0).astype(np.int64)
    vbf = ak.to_numpy(data["is_vbf_leading" + suffix]).astype(np.int64)
    # Older sync files have a dijet-only flag. Applying the same vetoes twice
    # is harmless on new files, and keeps both file formats consistent.
    if "nmuon_VHttH_extra" in data.fields:
        vetoes = ((data["nbjets_loose" + suffix] < 2)
                  & (data["nbjets_medium" + suffix] < 1)
                  & (data["nmuon_VHttH_extra"] == 0)
                  & (data["nelectron_VHttH_extra"] == 0))
        vbf = vbf & ak.to_numpy(vetoes)
    ptll = ak.to_numpy(data["dimuon_fsr_kit_bsc_pt"]).astype(float)
    def count_input(name):
        arg = next(v for v in cs[name].inputs if v.name == "njet")
        return counts.astype(float) if arg.type == "real" else counts

    dy_counts = count_input("dy_g")
    w_counts = count_input("wjets_g")
    result = {}
    for key in keys:
        product = np.ones(len(counts))
        if len(pt):
            values = cs["jet_weight"].evaluate(key, matched, eta, pt)
            product = ak.to_numpy(ak.prod(ak.unflatten(values, counts), axis=1))
        result[branch(key, "w_perjet")] = product
        result[branch(key, "w_DY")] = cs["dy_g"].evaluate(key, vbf, dy_counts, ptll)
        result[branch(key, "w_wjets")] = cs["wjets_g"].evaluate(key, w_counts)
    if any(not np.isfinite(values).all() for values in result.values()):
        raise ValueError("Nonfinite weight")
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
    if suffix:
        keys = ["nominal"]
    # Match the C++ loader without modifying the input file.
    for corr in schema["corrections"]:
        if corr["name"] in ("dy_g", "wjets_g"):
            for arg in corr["inputs"]:
                if arg["name"] == "njet" and arg["type"] == "int":
                    arg["type"] = "real"
    cs = correctionlib.CorrectionSet.from_string(json.dumps(schema))
    columns = ["run", "lumi", "event", "is_vbf_leading" + suffix, "dimuon_fsr_kit_bsc_pt"]
    with uproot.open(args.input) as source:
        available = set(source[args.tree].keys())
        if "good_jet_pt" in available:
            if suffix:
                p.error("Compact baseline has only nominal jets. Use a full shifted ntuple for --shift.")
            columns.extend(["good_jet_pt", "good_jet_eta", "good_jet_genmatched"])
        else:
            columns.extend(["good_jet_collection" + suffix, "Jet_pt_corrected" + suffix,
                            "Jet_eta", "Jet_genJetIdx"])
        vetoes = ["nbjets_loose" + suffix, "nbjets_medium" + suffix,
                  "nmuon_VHttH_extra", "nelectron_VHttH_extra"]
        if available.intersection(vetoes):
            columns.extend(vetoes)
        missing = set(columns) - available
        if missing:
            p.error(f"Missing MC branches: {sorted(missing)}")
    with uproot.recreate(args.output) as output:
        output["perjet_shift"] = suffix or "nominal"
        output['perjet_variation_order'] = json.dumps(keys)
        tree = output.mktree('perjetweights', {'run':'uint64','lumi':'uint64','event':'uint64',
                **{branch(key, name):'float64' for key in keys for name in ('w_perjet','w_DY','w_wjets')}})
        for data in uproot.iterate(f'{args.input}:{args.tree}', expressions=columns,
                                  library='ak', step_size='25 MB'):
            weights = calculate(data, cs, keys, suffix)
            result = {name: np.asarray(data[name], dtype=np.uint64) for name in ('run','lumi','event')}
            result.update(weights)
            tree.extend(result)


if __name__ == '__main__':
    main()
