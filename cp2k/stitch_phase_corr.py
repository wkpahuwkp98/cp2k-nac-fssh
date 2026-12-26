#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment

H2EV = 27.211386245988
HBAR_EVFS = 0.6582119569
RY = 13.60569253


def clusters_from_energy(e_h, P, thr_ev):
    e = np.asarray(e_h)[P] * H2EV
    adj = np.abs(e[:, None] - e[None, :]) < thr_ev
    seen = np.zeros(len(e), dtype=bool)
    out = []
    for k in range(len(e)):
        if seen[k]:
            continue
        stack = [k]
        comp = []
        while stack:
            u = stack.pop()
            if seen[u]:
                continue
            seen[u] = True
            comp.append(u)
            stack.extend(np.where(adj[u] & ~seen)[0].tolist())
        out.append(sorted(comp))
    return out


def transport(O_raw, e_left_h, P, G_prev, degen_thresh_ev, track='perm'):


    n = O_raw.shape[0]
    O = G_prev.T @ O_raw[P, :]
    d_before = np.abs(np.diag(O))

    Q = linear_sum_assignment(-(O ** 2))[1] if track == 'perm' else np.arange(n)
    Oq = O[:, Q]
    d_hung = np.abs(np.diag(Oq))

    G_new = np.eye(n)
    done = []
    for cl in (clusters_from_energy(e_left_h, P, degen_thresh_ev) if track == 'perm' else []):
        if len(cl) < 2:
            continue
        if d_hung[cl].min() > 0.95:
            continue
        sub = Oq[np.ix_(cl, cl)]
        U, _, Vt = np.linalg.svd(sub)
        G_new[np.ix_(cl, cl)] = Vt.T @ U.T
        done.append(cl)

    O2 = Oq @ G_new
    diag = np.diag(O2).real
    ph = np.sign(diag)
    ph[ph == 0] = 1.0
    O_final = O2 * ph[None, :]
    G_out = G_new * ph[None, :]

    return {
        'Q': Q,
        'G_new': G_new,
        'G_out': G_out,
        'O_final': O_final,
        'd_before': d_before,
        'd_hung': d_hung,
        'd_final': np.abs(np.diag(O_final)),
        'nflip': int((ph < 0).sum()),
        'clusters': done,
    }


def cross_bridge(O_bridge, P, G_prev, track='perm'):


    M = O_bridge[P, :].T @ G_prev
    if track == 'perm':
        Q = linear_sum_assignment(-(M ** 2).T)[1]
        U, _, Vt = np.linalg.svd(M[Q, :])
        G_out = U @ Vt
    else:
        Q = np.arange(len(P))
        G_out = np.diag(np.where(np.diag(M) < 0, -1.0, 1.0))
    O_final = G_prev.T @ O_bridge[np.ix_(P, Q)] @ G_out
    return {
        'Q': Q,
        'G_out': G_out,
        'd_before': np.abs(np.diag(O_bridge[np.ix_(P, P)])),
        'd_hung': np.abs(M[Q, np.arange(len(Q))]),
        'd_final': np.abs(np.diag(O_final)),
    }


def load_segment(path, ispin):
    p = Path(path)
    files = sorted(p.glob(f'pair_*.spin{ispin}.npz'))
    if not files:
        raise SystemExit(f'no pair_*.spin{ispin}.npz in {p}')
    items = []
    for f in files:
        z = np.load(f)
        item = {
            'path': f,
            'pair': int(z['pair']),
            'ispin': int(z['ispin']),
            'bmin': int(z['bmin']),
            'bmax': int(z['bmax']),
            'dt_fs': float(z['dt_fs']),
            'O_raw': np.array(z['O_raw'], float),
            'e_t_h': np.array(z['e_t_h'], float),
            'e_tdt_h': np.array(z['e_tdt_h'], float),
        }
        items.append(item)
    items.sort(key=lambda x: x['pair'])
    pairs = [x['pair'] for x in items]
    if pairs != list(range(pairs[0], pairs[-1] + 1)):
        raise SystemExit(f'{p}: pair cache is not contiguous: {pairs[0]}..{pairs[-1]} with gaps')
    return items


def check_shared_frames(items, label):


    wrong, rerun = [], []
    for l, r in zip(items, items[1:]):
        de = float(np.abs(l['e_tdt_h'] - r['e_t_h']).max()) * H2EV * 1000
        if de > 1.0:
            wrong.append((r['pair'], de))
        elif de > 0:
            rerun.append(r['pair'])
    for pair, de in wrong:
        print(f'★★ {label}: 第 {pair} 对左帧用的不是它自己的波函数(本征值差 {de:.1f} meV) → 这一对 NAC 是错的。'
              f'删掉 pair_{pair:06d}.spin*.npz 和 ham_ry 里这一对的文件后重交该段即可单独重算。')
    if rerun:
        print(f'WARNING {label}: 这些对的左帧 SCF 重跑过, |NAC| 不受影响, 但符号/规范在此处不连续: {rerun}')
    return wrong, rerun


def load_bridge(path):
    z = np.load(path)
    return {
        'path': Path(path),
        'frame': int(z['frame']),
        'ispin': int(z['ispin']),
        'bmin': int(z['bmin']),
        'bmax': int(z['bmax']),
        'O_bridge': np.array(z['O_bridge'], float),
        'e_left_h': np.array(z['e_left_h'], float),
        'e_right_h': np.array(z['e_right_h'], float),
        'sv_min': float(z['sv_min']) if 'sv_min' in z else np.nan,
        'sv_max': float(z['sv_max']) if 'sv_max' in z else np.nan,
    }


def write_ham(outdir, pair, H_h, nac):


    H_ev = H_h * H2EV
    ent_ev = np.diag(H_ev).copy()
    X = nac * (-HBAR_EVFS)
    n = len(ent_ev)
    ham_re = H_ev / RY
    ham_im = -HBAR_EVFS * nac / RY
    np.fill_diagonal(ham_im, 0.0)

    hdir = outdir / 'ham_ry'
    rdir = outdir / 'real'
    hdir.mkdir(parents=True, exist_ok=True)
    rdir.mkdir(parents=True, exist_ok=True)
    np.savetxt(hdir / f'0_Ham_{pair}_re', ham_re, fmt='%15.10f')
    np.savetxt(hdir / f'0_Ham_{pair}_im', ham_im, fmt='%15.10f')
    real_iv = np.zeros((n, 2 * n))
    real_iv[:, 0::2] = X
    np.savetxt(rdir / f'real{pair:04d}', real_iv, fmt='%.6e')
    return ent_ev, X


def main():
    ap = argparse.ArgumentParser(description='Global phase/gauge stitch for parallel NAC segments.')
    ap.add_argument('--segment', action='append', required=True,
                    help='pair-cache directory, in chronological order; repeat for each segment')
    ap.add_argument('--bridge', action='append', default=[],
                    help='bridge npz between consecutive segments, in the same order')
    ap.add_argument('--ispin', type=int, default=1)
    ap.add_argument('--degen-thresh', type=float, default=0.050, help='eV')
    ap.add_argument('--global-first-frame', type=int, default=1)
    ap.add_argument('--frame-stride', type=int, default=1)
    ap.add_argument('--track', choices=['perm', 'phase'], default='perm',
                    help='perm(默认)=重排+相位; phase=不重排, 只修相位(槽位=能带序号)')
    ap.add_argument('--outdir', required=True)
    a = ap.parse_args()

    if len(a.bridge) != len(a.segment) - 1:
        raise SystemExit(f'need exactly {len(a.segment)-1} --bridge files for {len(a.segment)} segments')

    segments = [load_segment(x, a.ispin) for x in a.segment]
    bridges = [load_bridge(x) for x in a.bridge]


    bmin = segments[0][0]['bmin']; bmax = segments[0][0]['bmax']
    n = bmax - bmin + 1
    dt0 = segments[0][0]['dt_fs']
    prev_last = None
    for i, seg in enumerate(segments):
        for x in seg:
            if (x['bmin'], x['bmax'], x['ispin']) != (bmin, bmax, a.ispin):
                raise SystemExit(f'inconsistent window/spin in {x["path"]}')
            if x['O_raw'].shape != (n, n):
                raise SystemExit(f'bad O_raw shape in {x["path"]}: {x["O_raw"].shape}')
            if abs(x['dt_fs'] - dt0) > 1e-12:
                raise SystemExit(f'dt mismatch in {x["path"]}: {x["dt_fs"]} vs {dt0}')
        if prev_last is not None and seg[0]['pair'] != prev_last + 1:
            raise SystemExit(
                f'segment boundary pair mismatch: previous ended {prev_last}, next starts {seg[0]["pair"]}; '
                'recommended cuts share ONE FRAME but no physical pair.'
            )
        prev_last = seg[-1]['pair']

    wrong = [w for d, seg in zip(a.segment, segments) for w in check_shared_frames(seg, d)[0]]

    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    energy_f = open(out / 'energy', 'w')
    log_f = open(out / 'phase_stitch_report.csv', 'w', newline='')
    log = csv.writer(log_f)
    log.writerow(['kind','segment','pair_or_frame','min_diag_before','min_diag_hungarian','min_diag_final',
                  'swaps','procrustes_clusters','phase_flips','max_abs_hbar_d_meV','max_hbar_d_over_dE'])

    P = np.arange(n)
    G_prev = np.eye(n)
    last_pair = None
    max_off = 0.0

    try:
        for iseg, seg in enumerate(segments):
            if iseg > 0:
                br = bridges[iseg - 1]
                expected_frame = a.global_first_frame + seg[0]['pair'] * a.frame_stride
                if br['frame'] != expected_frame:
                    raise SystemExit(
                        f'bridge {br["path"]}: frame={br["frame"]}, expected shared frame {expected_frame} '
                        f'before pair {seg[0]["pair"]}'
                    )
                if (br['bmin'], br['bmax'], br['ispin']) != (bmin, bmax, a.ispin):
                    raise SystemExit(f'bridge metadata mismatch: {br["path"]}')
                tr = cross_bridge(br['O_bridge'], P, G_prev, a.track)
                Q = tr['Q']
                swaps = int((Q != P).sum())
                P = Q
                G_prev = tr['G_out']
                log.writerow(['bridge', iseg, br['frame'], tr['d_before'].min(), tr['d_hung'].min(),
                              tr['d_final'].min(), swaps, '', '', '', ''])
                print(f'bridge @ frame {br["frame"]}: min|Oii| {tr["d_before"].min():.3f} -> '
                      f'{tr["d_final"].min():.3f}; SVD range {br["sv_min"]:.3f}..{br["sv_max"]:.3f}')
                if tr['d_final'].min() < 0.8:
                    print('  WARNING: bridge alignment is weak; inspect this segment boundary before NAMD.')

            for x in seg:
                tr = transport(x['O_raw'], x['e_t_h'], P, G_prev, a.degen_thresh, a.track)
                Q = tr['Q']; G_out = tr['G_out']
                O = tr['O_final']
                nac = 0.5 * (O - O.T) / x['dt_fs']


                H1 = G_prev.T @ np.diag(x['e_t_h'][P]) @ G_prev
                H2 = G_out.T @ np.diag(x['e_tdt_h'][Q]) @ G_out
                H_h = 0.5 * (H1 + H2)

                ent_ev, X = write_ham(out, x['pair'], H_h, nac)
                max_off = max(max_off, float(np.abs(np.triu(H_h, 1)).max()) * H2EV * 1000)
                energy_f.write('  '.join(f'{e:12.4f}' for e in ent_ev) + '\n')

                dE = np.abs(ent_ev[:, None] - ent_ev[None, :]) + np.eye(n) * 1e9
                iu = np.triu_indices(n, 1)
                ratio = np.abs(X) / dE
                max_ratio = float(np.max(ratio[iu])) if iu[0].size else 0.0
                max_x = float(np.max(np.abs(X[iu]))) * 1000 if iu[0].size else 0.0
                swaps = int((Q != P).sum())
                log.writerow(['pair', iseg, x['pair'], tr['d_before'].min(), tr['d_hung'].min(),
                              tr['d_final'].min(), swaps, len(tr['clusters']), tr['nflip'], max_x, max_ratio])

                P = Q
                G_prev = tr['G_out']
                last_pair = x['pair']

        ck = out / f'track_global.spin{a.ispin}.txt'
        with open(ck, 'w') as fh:
            fh.write(f'{last_pair}\n')
            fh.write(' '.join(map(str, P)) + '\n')
            fh.write(' '.join(f'{v:.16e}' for v in G_prev.ravel()) + '\n')

    finally:
        energy_f.close()
        log_f.close()

    first_pair = segments[0][0]['pair']
    print(f'global phase stitch complete: pairs {first_pair}..{last_pair}, spin {a.ispin}, '
          f'{"重排+相位" if a.track == "perm" else "不重排, 只修相位"}')
    print(f'  Ham:    {out}/ham_ry/0_Ham_*_re/im   (实部最大非对角 {max_off:.2f} meV, 虚部 = -hbar*d)')
    if wrong:
        print(f'  ★★ 有 {len(wrong)} 对 NAC 用错了帧, 见上: {[w[0] for w in wrong]}')
    print(f'  report: {out}/phase_stitch_report.csv')
    print(f'  gauge:  {out}/track_global.spin{a.ispin}.txt')


if __name__ == '__main__':
    main()
