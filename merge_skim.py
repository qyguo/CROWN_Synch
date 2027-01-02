"""Run from skim_26. Input layout: BASE/<sample name>/**/*.root."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fnmatch import fnmatchcase
import math
import hashlib
import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path
import uproot
from scripts.samples_vbf import identify, output_name, canonical_year, LUMI, FILTER


def inspect(path, mc):
    with uproot.open(path) as f:
        t = f["ntuple"]
        # Empty CROWN MC snapshots can have no branches. Still require valid metadata.
        if (t.num_entries or not mc) and ("genWeight" in t) != mc:
            raise ValueError(f"Unexpected data/MC schema in {path}")
        weights = f["conditions"]["genEventSumw"].array(library="np") if mc else []
        if mc and (not len(weights) or not all(math.isfinite(w) for w in weights)):
            raise ValueError(f"Missing or nonfinite genEventSumw in {path}")
        return t.num_entries, math.fsum(weights), t.typenames() if t.num_entries else None


def merge(files, dest, mc, resume=False):
    total = empty = 0
    sums = []
    empty_mc = []
    schema = None
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        listing = Path(tmp)/"inputs.txt"
        with listing.open("w") as out:
            for i, path in enumerate(files, 1):
                if i == 1 or i % 100 == 0:
                    print(f"[check] {dest.name} {i}/{len(files)}", flush=True)
                n, sw, types = inspect(path, mc)
                sums.append(sw)
                total += n
                empty += n == 0
                if not n:
                    if mc:
                        empty_mc.append(path)
                    continue
                if schema is not None and types != schema:
                    raise ValueError(f"Inconsistent ntuple schema: {path}")
                schema = types
                print(path, file=out)
            # First input defines the event schema. Keep empty MC last for conditions and cutflow.
            for path in empty_mc:
                print(path, file=out)
        print(f"[merge] {dest.name} entries={total} empty={empty} sumw={math.fsum(sums)}", flush=True)
        if not total:
            raise ValueError(f"No selected events in {dest.name}")
        reuse = resume and dest.exists()
        merged = dest if reuse else Path(tmp)/dest.name
        if not reuse:
            subprocess.run(["hadd","-O","-v","1","-n","64",str(merged),"@"+str(listing)],check=True)
        n, sw, types = inspect(merged, mc)
        if n != total or types != schema or not math.isclose(sw,math.fsum(sums),rel_tol=1e-8,abs_tol=1e-8):
            raise ValueError(f"Merge verification failed: {dest} entries={n} sumw={sw}")
        if reuse:
            print(f"[reuse] {dest}")
        else:
            merged.replace(dest)


def partition(files, manifest, year):
    by_name = {f.name: f for f in files}
    if len(by_name) != len(files):
        raise ValueError(f"Duplicate ROOT basenames for {manifest}. Need unique source IDs.")
    if len(files) < 2:
        raise ValueError("Need at least two files per shared sample")
    names = sorted(by_name, key=lambda n: hashlib.sha256(n.encode()).digest())
    cut = min(len(names)-1, round(0.8*len(names)))
    parts = {"2025": names[:cut], "2026": names[cut:]}
    manifest.parent.mkdir(parents=True, exist_ok=True)
    # Same-directory rename publishes only complete JSON. mkdir serializes
    # writers across lxplus hosts without relying on flock support on EOS.
    lock = manifest.with_suffix(".json.lock")
    deadline = time.monotonic() + 60
    while not manifest.exists():
        try:
            lock.mkdir()
        except FileExistsError:
            if time.monotonic() >= deadline:
                raise TimeoutError(f"Check for a stale writer lock: {lock}")
            time.sleep(0.25)
            continue
        try:
            if not manifest.exists():
                with tempfile.TemporaryDirectory(dir=manifest.parent) as tmp:
                    staging = Path(tmp)/manifest.name
                    staging.write_text(json.dumps(parts, indent=2))
                    staging.replace(manifest)
                print(f"[manifest created] {manifest}", flush=True)
        finally:
            lock.rmdir()
    saved = json.loads(manifest.read_text())
    if saved != parts:
        raise ValueError(f"Input filenames changed since {manifest}. Check both years.")
    parts = saved
    print(f"[split] {year}: {len(parts[year])}/{len(names)} files, {manifest}",flush=True)
    return [by_name[n] for n in parts[year]]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("-i",type=Path,required=True)
    p.add_argument("-o",type=Path,required=True,help="New output directory")
    p.add_argument("-y",type=canonical_year,choices=LUMI,required=True)
    p.add_argument("--mode",choices=["nominal","all"],default="nominal")
    split = p.add_mutually_exclusive_group()
    split.add_argument("--share-all-mc", action="store_true",
                       help="Split every MC sample 80:20 across 2025/26, keep each year's data intact")
    split.add_argument("--split-shared-dy", action="store_true")
    split.add_argument("--shared-backgrounds-only", action="store_true",
                       help="Only DY inclusive/filtered, TTTo2L2Nu and EWK LLJJ, split 80:20")
    p.add_argument("--plan-only", action="store_true", help="Write/check manifests without hadd or skim")
    p.add_argument("--merge-only",action="store_true")
    p.add_argument("--pattern",default="*",help="Sample directory glob, e.g. Muon*")
    p.add_argument("--skip", action="append", default=[], help="Case-insensitive sample glob, repeatable")
    p.add_argument("--rehadd", action="store_true", help="Rebuild merged files and rerun skim even when outputs exist")
    p.add_argument("--jobs", "-j", type=int, default=1,
                   help="Maximum concurrent sample pipelines per era (default 1)")
    p.add_argument("--keep-going", action="store_true")
    p.add_argument("--peer-dir", type=Path, help="Check each shared sample against the other year")
    p.add_argument("--retry-failed", action="store_true", help="Only retry recorded failures")
    a = p.parse_args()
    if a.jobs < 1:
        p.error("--jobs must be positive")
    if a.retry_failed and not a.keep_going:
        p.error("--retry-failed requires --keep-going")
    if not a.i.is_dir() or (a.peer_dir and not a.peer_dir.is_dir()):
        p.error("Missing input or peer directory")
    state = a.o/".merge_failures"/a.y/("merge" if a.merge_only else a.mode)
    def marker(name):
        return state/(name+".txt")

    def success(name):
        if a.keep_going and not a.plan_only:
            marker(name).unlink(missing_ok=True)

    failures = []
    def failed(name, stage, exc):
        if not a.keep_going:
            raise exc
        line = f"[FAILED] {a.y} {name} {stage}: {exc}"
        failures.append(line)
        if not a.plan_only:
            state.mkdir(parents=True, exist_ok=True)
            marker(name).write_text(line+"\n")
        print(line, file=sys.stderr, flush=True)

    def skip(name):
        return any(fnmatchcase(name.lower(), pattern.lower()) for pattern in a.skip)

    shared = a.split_shared_dy or a.shared_backgrounds_only or a.share_all_mc
    if shared and a.y not in ("2025","2026"):
        p.error("Shared splitting requires 2025 or 2026")
    base = a.i.resolve()
    groups = {}
    for folder in sorted(base.glob(a.pattern)):
        if not folder.is_dir() or folder.name in ("After_hadd","skimmed_ntuples") or folder == a.o.resolve():
            continue
        if folder.name == ".merge_failures":
            continue
        if skip(folder.name):
            print(f"[excluded] {a.y} {folder.name}")
            continue
        if a.shared_backgrounds_only:
            if not folder.name.lower().startswith(("dy","ttto2l2nu","ewk")):
                continue
            key = identify(folder.name+".root")
            if key not in FILTER and key not in {"TTTo2L2Nu","EWK_LLJJ_M50","EWK_LLJJ_M105To160"}:
                continue
        files = sorted(folder.rglob("*.root"))
        if not files:
            continue
        name = folder.name+".root"
        try:
            key = identify(name)
        except ValueError as exc:
            if not a.retry_failed or marker(name).exists():
                failed(name, "identify", exc)
            continue
        if skip(key):
            print(f"[excluded] {a.y} {name}")
            continue
        if key == "data":
            name = "Muon_"+a.y[2:]+".root"
        if not a.retry_failed or marker(name).exists():
            groups.setdefault(name,[]).extend(files)
    if not groups and not a.keep_going:
        p.error("No sample directories matched")
    if shared:
        peers = {}
        if a.peer_dir:
            for folder in a.peer_dir.iterdir():
                if not folder.is_dir() or folder.name in ("After_hadd","skimmed_ntuples"):
                    continue
                try:
                    key = identify(folder.name+".root")
                except ValueError:
                    continue
                if key != "data":
                    tag = output_name(Path(folder.name+".root"), key)
                    peers.setdefault(tag, []).append(folder)
        for name in list(groups):
            key = identify(name)
            if key != "data" and (key in FILTER or a.shared_backgrounds_only or a.share_all_mc):
                tag = key if key in FILTER else Path(output_name(Path(name),key)).stem
                try:
                    manifest = a.o/"manifests"/(tag+".json")
                    # Each year verifies its own complete list against the same
                    # manifest. Only scan the peer's files on creation or audit.
                    if a.peer_dir:
                        matches = peers.get(output_name(Path(name),key), [])
                        if len(matches) != 1:
                            raise ValueError(f"Expected one corresponding peer sample, got {matches}")
                        if a.plan_only or not manifest.exists():
                            other = sorted(f.name for f in matches[0].rglob("*.root"))
                            if other != sorted(f.name for f in groups[name]):
                                raise ValueError(f"Different ROOT filenames in {matches[0]}")
                    groups[name] = partition(groups[name], manifest, a.y)
                except Exception as exc:
                    failed(name, "split", exc)
                    del groups[name]
        if not a.peer_dir and (a.shared_backgrounds_only or a.share_all_mc):
            tags = sorted(output_name(Path(n),identify(n)) for n in groups if identify(n) != "data")
            if not tags:
                p.error("No shared MC samples found")
            inventory = a.o/"manifests"/("all_mc_samples.json" if a.share_all_mc else "shared_samples.json")
            if inventory.exists():
                if json.loads(inventory.read_text()) != tags:
                    p.error("Shared sample lists differ between years")
            else:
                inventory.write_text(json.dumps(tags,indent=2))
        a.o = a.o/a.y
    merged = a.o/"After_hadd"
    if a.share_all_mc:
        skim = base/"skimmed_ntuples"/f"SRSB_{a.mode}_shared"
    else:
        skim = a.o/"skimmed_ntuples"/("SRSB_"+a.mode)
    if not a.merge_only:
        print(f"[skim output] {skim}", flush=True)
    jobs = {}
    for name, files in groups.items():
        key = identify(name)
        out = skim/output_name(Path(name),key)
        jobs.setdefault(out, []).append((merged/name,key,files))
    def process_sample(item):
        out, candidates = item
        if len(candidates) > 1:
            for src, _, _ in candidates:
                failed(src.name, "duplicate", ValueError([str(c[0]) for c in candidates]))
            return
        src,key,files = candidates[0]
        print(f"[start] {a.y} {src.name}", flush=True)
        stage = "existing output"
        try:
            if not a.rehadd and not a.keep_going and (out.exists() or src.exists()):
                raise FileExistsError(f"Existing output for {src.name}: {out} or {src}")
            if not a.rehadd and not a.merge_only and out.exists():
                with uproot.open(out) as f:
                    tree = f["data_two_jet_m110To150_VBF"]
                    if "eventWeight" not in tree:
                        raise ValueError("Missing eventWeight")
                    if a.mode == "all" and key != "data" and not any(
                            k.startswith("data_two_jet_m110To150_VBF__") for k in f.keys()):
                        raise ValueError("Missing systematic trees")
                success(src.name)
                print(f"[existing] {out}")
                return
            if a.plan_only:
                return
            stage = "hadd"
            merged.mkdir(parents=True,exist_ok=True)
            merge(files,src,key!="data",resume=a.keep_going and not a.rehadd)
            if a.merge_only:
                success(src.name)
                return
            stage = "skim"
            print(f"[skim] {a.y} {src.name}", flush=True)
            skim.mkdir(parents=True,exist_ok=True)
            with tempfile.TemporaryDirectory(dir=skim) as tmp:
                target = Path(tmp)/out.name
                cmd = [sys.executable,str(Path(__file__).resolve().parent/"scripts/skim_vbf.py"),
                       "-i",str(src),"-o",str(target),"-y",a.y,"--mode",a.mode]
                if key in FILTER:
                    cmd += ["--dy-filter",FILTER[key]]
                subprocess.run(cmd,check=True)
                target.replace(out)
            success(src.name)
            print(f"[OK] {out}")
        except Exception as exc:
            failed(src.name, stage, exc)

    print(f"[batch] {a.y} samples={len(jobs)} jobs={a.jobs}", flush=True)
    if a.jobs == 1:
        for item in jobs.items():
            process_sample(item)
    else:
        # Each worker waits for its own hadd and skim subprocesses in sequence.
        with ThreadPoolExecutor(max_workers=a.jobs) as pool:
            list(pool.map(process_sample, jobs.items()))
    if a.keep_going:
        if not groups and not failures:
            print(f"[info] {a.y} no matching samples to process")
        print(f"[summary] {a.y} failures={len(failures)}")
        if failures:
            sys.exit(1)


if __name__ == "__main__":
    main()
