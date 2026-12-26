#!/usr/bin/env python3
import argparse
import importlib.util
from pathlib import Path
import numpy as np


def load_module(path):
    spec = importlib.util.spec_from_file_location('cp2k_nac_mod', path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    ap = argparse.ArgumentParser(
        description='Build a same-geometry MO-basis bridge between independently run NAC segments.'
    )
    ap.add_argument('--nac-py', default='./cp2k_gaussian_nac_parallel.py')
    ap.add_argument('--wfn-left', required=True,
                    help='boundary-frame WFN from the left/previous segment')
    ap.add_argument('--wfn-right', required=True,
                    help='same boundary-frame WFN from the right/next segment')
    ap.add_argument('--overlap', required=True,
                    help='single-frame CP2K point.out containing OVERLAP MATRIX, or .npy S')
    ap.add_argument('--bmin', type=int, required=True)
    ap.add_argument('--bmax', type=int, required=True)
    ap.add_argument('--ispin', type=int, default=1)
    ap.add_argument('--frame', type=int, required=True,
                    help='global shared boundary frame number, for metadata')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    mod = load_module(a.nac_py)
    wl = mod.read_cp2k_wfn(a.wfn_left)
    wr = mod.read_cp2k_wfn(a.wfn_right)
    isp = a.ispin - 1
    if isp < 0 or isp >= wl['nspin'] or isp >= wr['nspin']:
        raise SystemExit(f'ispin={a.ispin} not available in both WFN files')
    if wl['nao'] != wr['nao']:
        raise SystemExit(f'nao mismatch: left {wl["nao"]}, right {wr["nao"]}')

    nao = wl['nao']
    if a.overlap.endswith('.npy'):
        S = np.load(a.overlap)
    else:
        S = mod.parse_cp2k_ao_overlap(a.overlap, nao=nao)
    if S.shape != (nao, nao):
        raise SystemExit(f'S shape {S.shape}, expected {(nao, nao)}')
    S = 0.5 * (S + S.T)

    C1 = wl['spins'][isp]['C'][:, a.bmin:a.bmax + 1]
    C2 = wr['spins'][isp]['C'][:, a.bmin:a.bmax + 1]
    e1 = wl['spins'][isp]['eig'][a.bmin:a.bmax + 1]
    e2 = wr['spins'][isp]['eig'][a.bmin:a.bmax + 1]
    O = mod.mo_overlap(C1, S, C2)

    I = np.eye(C1.shape[1])
    err_l = np.max(np.abs(mod.mo_overlap(C1, S, C1) - I))
    err_r = np.max(np.abs(mod.mo_overlap(C2, S, C2) - I))
    sv = np.linalg.svd(O, compute_uv=False)

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + '.tmp.npz')
    np.savez(
        tmp,
        frame=np.int64(a.frame),
        ispin=np.int64(a.ispin),
        bmin=np.int64(a.bmin),
        bmax=np.int64(a.bmax),
        O_bridge=np.asarray(O, dtype=np.float64),
        e_left_h=np.asarray(e1, dtype=np.float64),
        e_right_h=np.asarray(e2, dtype=np.float64),
        selfcheck_left=np.float64(err_l),
        selfcheck_right=np.float64(err_r),
        sv_min=np.float64(sv.min()),
        sv_max=np.float64(sv.max()),
    )
    tmp.replace(out)

    print(f'bridge frame {a.frame}: {out}')
    print(f'  active window: {a.bmin}..{a.bmax}, spin {a.ispin}, n={C1.shape[1]}')
    print(f'  selfcheck left  max|C^TSC-I| = {err_l:.3e}')
    print(f'  selfcheck right max|C^TSC-I| = {err_r:.3e}')
    print(f'  singular values of bridge O: min={sv.min():.6f} max={sv.max():.6f}')
    if err_l > 1e-4 or err_r > 1e-4:
        print('  WARNING: same-frame overlap/WFN mismatch is larger than expected.')
    if sv.min() < 0.8:
        print('  WARNING: active subspaces from the two independent boundary SCFs do not overlap cleanly.')


if __name__ == '__main__':
    main()
