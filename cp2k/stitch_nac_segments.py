#!/usr/bin/env python3
from pathlib import Path
import argparse, subprocess, sys, numpy as np

def die(s):
    raise SystemExit("ERROR: " + s)

def cache_dir(seg: Path, choice: str, allow_legacy_flat: bool):
    preferred = seg / "pair_cache" / choice
    if list(preferred.glob("pair_*.spin*.npz")):
        return preferred
    if choice == "average" and allow_legacy_flat:
        flat = seg / "pair_cache"
        if list(flat.glob("pair_*.spin*.npz")):
            print(f"WARNING: {seg.name}: using legacy flat pair_cache as 'average'. "
                  "Only do this if you know which CELL_CHOICE produced it.")
            return flat
    return preferred

def metas(cache: Path, spin: int):
    fs = sorted(cache.glob(f"pair_*.spin{spin}.npz"))
    if not fs:
        die(f"no cache files in {cache}")
    out = []
    for f in fs:
        z = np.load(f)
        out.append((int(z["pair"]), int(z["bmin"]), int(z["bmax"]), float(z["dt_fs"])))
    ps = [x[0] for x in out]
    if ps != list(range(ps[0], ps[-1] + 1)):
        die(f"non-contiguous pairs in {cache}: {ps[0]}..{ps[-1]}")
    return out

def one_wfn(seg: Path, frame: int, project: str):
    d = seg / "scf_run" / f"{frame:04d}"
    p = d / f"{project}-RESTART.wfn"
    if p.is_file():
        return p
    hits = list(d.glob("*-RESTART.wfn"))
    if len(hits) == 1:
        return hits[0]
    die(f"cannot uniquely find WFN in {d}")

def one_overlap(left: Path, right: Path, frame: int):
    for seg in (right, left):
        p = seg / "scf_run" / f"{frame:04d}" / "point.out"
        if p.is_file():
            return p
    die(f"point.out missing at boundary frame {frame}")


SETS = {"phase_corr": ("perm", ""), "phase_corr_noreorder": ("phase", "_noreorder")}

def find_script(first_seg: Path, name: str):

    for p in (Path(__file__).resolve().parent / name, first_seg / name, Path.cwd() / name):
        if p.is_file():
            return p.resolve()
    die(f"cannot find {name}")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("segments", nargs="+", help="segments in chronological order")
    ap.add_argument("--outdir", default="phase_corr_global")
    ap.add_argument("--spin", type=int, default=1)
    ap.add_argument("--global-first-frame", type=int, default=1)
    ap.add_argument("--frame-stride", type=int, default=1)
    ap.add_argument("--degen-thresh", type=float, default=0.050)
    ap.add_argument("--project", default="PROJECT")
    ap.add_argument("--choices", nargs="+", default=["average"],
                    choices=["average", "t", "tdt", "frac"])
    ap.add_argument("--legacy-flat", action="store_true")
    ap.add_argument("--sets", nargs="+", default=list(SETS), choices=list(SETS),
                    help="which NAC sets to stitch (default: both); all come from the same pair cache")
    a = ap.parse_args()

    if len(a.segments) < 2:
        die("need at least two segments")

    segs = [Path(s).resolve() for s in a.segments]
    for s in segs:
        if not s.is_dir():
            die(f"segment directory not found: {s}")

    O = Path(a.outdir).resolve()
    O.mkdir(parents=True, exist_ok=True)

    bridgepy = find_script(segs[0], "make_phase_bridge.py")
    stitchpy = find_script(segs[0], "stitch_phase_corr.py")
    nacpy = find_script(segs[0], "cp2k_gaussian_nac_parallel.py")

    c0 = a.choices[0]
    cdirs = [cache_dir(s, c0, a.legacy_flat) for s in segs]
    mm = [metas(c, a.spin) for c in cdirs]

    ref_bmin, ref_bmax, ref_dt = mm[0][0][1], mm[0][0][2], mm[0][0][3]
    for i, m in enumerate(mm):
        if (m[0][1], m[0][2]) != (ref_bmin, ref_bmax):
            die(f"{segs[i].name}: bmin/bmax differs from segment 1")
        if abs(m[0][3] - ref_dt) > 1e-12:
            die(f"{segs[i].name}: dt_fs differs from segment 1")
        if i > 0 and m[0][0] != mm[i-1][-1][0] + 1:
            die(f"pair discontinuity: {segs[i-1].name} ends "
                f"{mm[i-1][-1][0]}, {segs[i].name} starts {m[0][0]}")

    print("SEGMENT MAP")
    for s, m in zip(segs, mm):
        print(f"  {s.name:16s} pairs {m[0][0]}..{m[-1][0]} ({len(m)} pairs)")

    bridges = []
    for i in range(len(segs) - 1):
        left, right = segs[i], segs[i+1]
        right_first_pair = mm[i+1][0][0]
        frame = a.global_first_frame + right_first_pair * a.frame_stride

        wl = one_wfn(left, frame, a.project)
        wr = one_wfn(right, frame, a.project)
        ov = one_overlap(left, right, frame)

        bridge = O / f"bridge_{i+1:02d}_{i+2:02d}_frame_{frame:05d}.spin{a.spin}.npz"
        cmd = [
            sys.executable, str(bridgepy),
            "--nac-py", str(nacpy),
            "--wfn-left", str(wl),
            "--wfn-right", str(wr),
            "--overlap", str(ov),
            "--bmin", str(ref_bmin),
            "--bmax", str(ref_bmax),
            "--ispin", str(a.spin),
            "--frame", str(frame),
            "--out", str(bridge),
        ]
        print("BRIDGE:", " ".join(cmd))
        subprocess.run(cmd, check=True)
        bridges.append(bridge)

    for cc in a.choices:
        dirs = [cache_dir(s, cc, a.legacy_flat) for s in segs]
        metas_all = [metas(d, a.spin) for d in dirs]

        for i in range(1, len(metas_all)):
            if metas_all[i][0][0] != metas_all[i-1][-1][0] + 1:
                die(f"{cc}: pair discontinuity between "
                    f"{segs[i-1].name} and {segs[i].name}")

        for name in a.sets:
            track, suffix = SETS[name]
            cmd = [sys.executable, str(stitchpy)]
            for d in dirs:
                cmd += ["--segment", str(d)]
            for b in bridges:
                cmd += ["--bridge", str(b)]
            cmd += [
                "--ispin", str(a.spin),
                "--track", track,
                "--degen-thresh", str(a.degen_thresh),
                "--global-first-frame", str(a.global_first_frame),
                "--frame-stride", str(a.frame_stride),
                "--outdir", str(O / (cc + suffix)),
            ]
            print(f"STITCH {cc} / {name}:", " ".join(cmd))
            subprocess.run(cmd, check=True)

    print("DONE:", O)

if __name__ == "__main__":
    main()
