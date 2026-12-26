#!/bin/sh
#SBATCH -J cp2k_nac
#SBATCH -p your_partition
#SBATCH -o job_%j.log
#SBATCH -n 36
set -u

rm -rf .nac_notes
NAC_PAIR_CACHE_ROOT="${NAC_PAIR_CACHE_ROOT:-$PWD/pair_cache}"  # 原始帧对缓存目录
mkdir -p "$NAC_PAIR_CACHE_ROOT"

echo "host $(hostname)  time $(date)  dir $PWD  nodes $SLURM_JOB_NODELIST"

CP2K_ENV=""                                 # 可选的集群环境脚本路径
if [ -n "$CP2K_ENV" ]; then . "$CP2K_ENV" || exit 1; fi
export OMP_NUM_THREADS=1                    # CP2K 每个进程的线程数

PYTHON_BIN="python"                         # Python 3 解释器
NAC_PY="./cp2k_gaussian_nac_parallel.py"    # NAC 主程序
TEMPLATE="./input.inp"                      # CP2K 输入模板
FRAMES_DIR="./pfiles"                       # 轨迹帧目录
FRAME_NAME_FMT="p%04d"                      # 帧文件命名格式
PROJECT="PROJECT"                           # 与 CP2K 项目名一致

FRAME_START=1                               # 首帧编号
FRAME_END=20                                # 末帧编号（含）
FRAME_STRIDE=1                              # 相邻采样帧的编号间隔

GLOBAL_FIRST_FRAME="${GLOBAL_FIRST_FRAME:-1}"  # 各段共用的全局首帧编号

BMIN=662                                    # 活性窗起始轨道（从 0 开始）
BMAX=673                                    # 活性窗末轨道（含）
MD_DT=1                                     # 原始 MD 步长，单位 fs
DT_PER_USED_FRAME=""                        # 按 MD_DT × FRAME_STRIDE 自动计算

NAC_SETS="phase_corr phase_corr_noreorder"  # phase_corr 重排并校正相位，phase_corr_noreorder 仅校正相位
CELL_CHOICE=average                         # t、tdt、average、frac 或 all（前三种）

MO_CUBES="on"                               # 是否输出 MO cube，on 或 off
NHOMO=5                                     # HOMO 侧轨道数
NLUMO=5                                     # LUMO 侧轨道数
CUBE_STRIDE="2 2 2"                         # 三个方向的 cube 网格步长
KEEP_CUBE=0                                 # 保留 cube 文件时设为 1

DEGEN_THRESH=0.050                          # 近简并能量阈值（eV），0 关闭簇内旋转

ANALYSIS_STRIDE=1                           # 单帧分析间隔，0 表示仅首帧

NAC_THREADS=8                               # 每个 Python 进程的线程数
NAC_JOBS=4                                  # 计算重叠的进程数
AO_NDIGITS=12                               # AO 重叠矩阵的打印精度
KEEP_MERGED_OUT=0                           # 保留 merged.out 时设为 1
KEEP_WFN=0                                  # 保留全部波函数时设为 1
KEEP_OUT=0                                  # 保留全部 point.out 时设为 1

SCF_MODE="diag"                             # diag 或 ot+diag，单独 ot 不提供虚轨道

SPIN="on"                                   # 自旋极化开关，on 或 off
MULTIPLICITY=""                             # 自旋多重度
CHARGE=0                                    # 体系总电荷

ensure_dir(){ [ -d "$1" ] || mkdir -p "$1"; }

scf_ok(){
    d="$1"
    [ -s "$d/point.out" ] || return 1
    [ -f "$d/${PROJECT}-RESTART.wfn" ] || return 1
    grep -q "PROGRAM ENDED AT" "$d/point.out" || return 1
    grep -q "SCF run converged" "$d/point.out" || return 1
    return 0
}
scf_fail(){
    t="$1"; d="$2"; why="$3"
    echo ""
    echo "════════════════════════════════════════════════════════════════════"
    echo "✗✗ frame $t 的 SCF 失败: $why"
    [ -f "$d/point.out" ] && { mv "$d/point.out" "$d/point.out.FAILED"; \
        echo "   out 已改名 → $d/point.out.FAILED (保留排查; 且不会再被误判成'已完成')"; }
    echo "   ---- err 末尾 ----";              [ -f "$d/err" ] && tail -n 12 "$d/err"
    echo "   ---- point.out.FAILED 末尾 ----"; [ -f "$d/point.out.FAILED" ] && tail -n 12 "$d/point.out.FAILED"
    echo "════════════════════════════════════════════════════════════════════"
    echo "★ 中止整个作业。带着一帧坏数据继续跑, 后面所有 NAC/Hvib 都是垃圾——而且不会有任何报错。"
    exit 1
}
_dec(){ _n="${1#${1%%[!0]*}}"; printf "%s" "${_n:-0}"; }
step_tag(){ printf "%04d" "$(_dec "$1")"; }
frame_file(){ printf "$FRAMES_DIR/$FRAME_NAME_FMT" "$(_dec "$1")"; }
require(){ [ -f "$1" ] || { echo "缺文件: $1"; exit 1; }; }

if [ "$SPIN" = "on" ]; then CHANNELS="1 2"; else CHANNELS="1"; fi
if [ "$CELL_CHOICE" = "all" ]; then CELLS="average t tdt"; else CELLS="$CELL_CHOICE"; fi
nac_track(){ case "$1" in phase_corr) echo perm ;; phase_corr_noreorder) echo phase ;; *) return 1 ;; esac; }
for _set in $NAC_SETS; do
    nac_track "$_set" >/dev/null || { echo "✗✗ NAC_SETS 里有不认识的名字: '$_set'(只能是 phase_corr / phase_corr_noreorder)"; exit 1; }
done
cell_root(){ if [ "$1" = "average" ]; then echo "run_nac"; else echo "run_nac/cell_$1"; fi; }
cache_file(){ printf '%s/%s/pair_%06d.spin%s.npz' "$NAC_PAIR_CACHE_ROOT" "$1" "$2" "$3"; }
pair_cached(){
    for _cc in ${2:-$CELLS}; do for _isp in $CHANNELS; do
        [ -s "$(cache_file "$_cc" "$1" "$_isp")" ] || return 1
    done; done
}
pair_done(){
    for _isp in $CHANNELS; do
        _sp=""; [ "$SPIN" = "on" ] && _sp="/spin${_isp}"
        for _set in $NAC_SETS; do
            _h="$(cell_root "$2")/${_set}${_sp}/ham_ry/0_Ham_$1"
            [ -s "${_h}_re" ] && [ -s "${_h}_im" ] && [ -s "${_h}.meta.npz" ] || return 1
        done
    done
}

require "$TEMPLATE"
require "$NAC_PY"

DT_PER_USED_FRAME=$(awk -v a="$MD_DT" -v b="$FRAME_STRIDE" 'BEGIN{printf "%.10g", a*b}')
echo "dt: 原始 MD 步长 ${MD_DT} fs × 抽稀 FRAME_STRIDE=${FRAME_STRIDE} → 相邻被用帧间隔 ${DT_PER_USED_FRAME} fs"
if [ $(( (FRAME_START - GLOBAL_FIRST_FRAME) % FRAME_STRIDE )) -ne 0 ]; then
    echo "✗✗ (FRAME_START=$FRAME_START − GLOBAL_FIRST_FRAME=$GLOBAL_FIRST_FRAME) 不能被 FRAME_STRIDE=$FRAME_STRIDE 整除。"
    echo "   本段的帧不在全局抽稀网格上, 配对编号会与其他段错位。请调整 FRAME_START 或 FRAME_STRIDE。"
    exit 1
fi
if [ "$FRAME_START" -lt "$GLOBAL_FIRST_FRAME" ]; then
    echo "✗✗ FRAME_START($FRAME_START) < GLOBAL_FIRST_FRAME($GLOBAL_FIRST_FRAME) → PAIR 会是负数。"; exit 1
fi
FRAME_IDS=$(seq "$FRAME_START" "$FRAME_STRIDE" "$FRAME_END")
echo "被用帧: $FRAME_IDS"
for t in $FRAME_IDS; do require "$(frame_file $t)"; done

if ls "$NAC_PAIR_CACHE_ROOT"/pair_*.npz >/dev/null 2>&1; then
    echo "✗✗ $NAC_PAIR_CACHE_ROOT 里是旧的扁平布局。请先挪到对应的胞目录(当时用 average 就是):"
    echo "     mkdir -p $NAC_PAIR_CACHE_ROOT/average && mv $NAC_PAIR_CACHE_ROOT/pair_*.npz $NAC_PAIR_CACHE_ROOT/average/"
    exit 1
fi

ensure_dir scf_run; ensure_dir analysis
ensure_dir Ipr_Overlap/ipr; ensure_dir Ipr_Overlap/overlap
if [ "$MO_CUBES" = "on" ]; then
    ensure_dir Cube_Overlap/eh_dens; ensure_dir Cube_Overlap/eh_amp
    ensure_dir Cube_Overlap/eh_cos;  ensure_dir Cube_Overlap/index
    NSP=1; [ "$SPIN" = "on" ] && NSP=2
    NCUBE=$(( (NHOMO + NLUMO) * NSP ))
    echo "MO_CUBES: 每帧 $NCUBE 个 cube (NHOMO=$NHOMO + NLUMO=$NLUMO, 自旋通道 $NSP), STRIDE=$CUBE_STRIDE"
    echo "  峰值占用 ≈ $((NCUBE * 5))MB/帧(实测 4.3MB/cube@stride4); KEEP_CUBE=$KEEP_CUBE"
    [ "$KEEP_CUBE" -eq 1 ] && echo "  ⚠ KEEP_CUBE=1: cube 不删, 全程累计 ≈ $((NCUBE * 5))MB × 帧数"
fi

PY(){
    python_exe="$PYTHON_BIN"; nac_py="$NAC_PY"
    env OMP_NUM_THREADS="$NAC_THREADS" OPENBLAS_NUM_THREADS="$NAC_THREADS" \
        MKL_NUM_THREADS="$NAC_THREADS" NUMEXPR_NUM_THREADS="$NAC_THREADS" \
        NAC_JOBS="$NAC_JOBS" "$python_exe" "$nac_py" "$@"
}

need_S(){
    [ "$ANALYSIS_STRIDE" -le 0 ] && { [ "$1" -eq 1 ]; return; }
    [ $(( ($1 - 1) % ANALYSIS_STRIDE )) -eq 0 ]
}

run_scf(){
    t="$1"; is_first="$2"; fidx="${4:-1}"; tag=$(step_tag "$t"); d="scf_run/$tag"
    ensure_dir "$d"
    if scf_ok "$d"; then echo "SCF done frame $t (已完成且通过校验, 跳过)"; return; fi
    if need_S "$fidx"; then AO_ARG="--ao-ndigits $AO_NDIGITS"; else AO_ARG="--no-ao-overlap"; fi
    if [ "$SPIN" = "on" ]; then
        SPIN_ARG="--lsd --charge $CHARGE"
        [ -n "$MULTIPLICITY" ] && SPIN_ARG="$SPIN_ARG --multiplicity $MULTIPLICITY"
    else
        SPIN_ARG="--no-lsd --charge $CHARGE"
    fi
    if [ "$is_first" -eq 1 ]; then
        frame_guess="atomic"
    else
        _ptag=$(step_tag "$3")
        [ -f "scf_run/$_ptag/${PROJECT}-RESTART.wfn" ] && cp "scf_run/$_ptag/${PROJECT}-RESTART.wfn" "$d/${PROJECT}-RESTART.wfn"
        frame_guess="restart"
    fi
    if [ -f "$d/point.out" ]; then
        echo "  frame $t: 有残留 point.out 但【没通过校验】(空/未收敛/没收尾/缺wfn) → 重跑这一帧"
        rm -f "$d/point.out"
    fi
    CUBE_ARG=""
    [ "$MO_CUBES" = "on" ] && CUBE_ARG="--mo-cubes --nhomo $NHOMO --nlumo $NLUMO --cube-stride $CUBE_STRIDE"
    case "$SCF_MODE" in
      diag)
        PY vasp2cp2k --vasp "$(frame_file $t)" --template "$TEMPLATE" \
            --out "$d/cp2k.inp" --guess "$frame_guess" --scf-mode diag $SPIN_ARG $CUBE_ARG $AO_ARG
        [ -s "$d/cp2k.inp" ] || scf_fail "$t" "$d" "vasp2cp2k 没写出 $d/cp2k.inp(见上面 PY 那一步是否报错)"
        ( cd "$d" && mpirun cp2k.psmp -i cp2k.inp > point.out 2>err ) || scf_fail "$t" "$d" "mpirun/cp2k 非零退出"
        ;;
      ot+diag)
        PY vasp2cp2k --vasp "$(frame_file $t)" --template "$TEMPLATE" \
            --out "$d/cp2k_ot.inp" --guess "$frame_guess" --scf-mode ot $SPIN_ARG
        [ -s "$d/cp2k_ot.inp" ] || scf_fail "$t" "$d" "vasp2cp2k 没写出 $d/cp2k_ot.inp(见上面 PY 那一步是否报错)"
        ( cd "$d" && mpirun cp2k.psmp -i cp2k_ot.inp > ot.out 2>err_ot ) || scf_fail "$t" "$d" "OT 段非零退出"
        PY vasp2cp2k --vasp "$(frame_file $t)" --template "$TEMPLATE" \
            --out "$d/cp2k.inp" --guess restart --scf-mode diag $SPIN_ARG $CUBE_ARG $AO_ARG
        [ -s "$d/cp2k.inp" ] || scf_fail "$t" "$d" "vasp2cp2k 没写出 $d/cp2k.inp(见上面 PY 那一步是否报错)"
        ( cd "$d" && mpirun cp2k.psmp -i cp2k.inp > point.out 2>err ) || scf_fail "$t" "$d" "DIAG 段非零退出"
        ;;
      ot)
        PY vasp2cp2k --vasp "$(frame_file $t)" --template "$TEMPLATE" \
            --out "$d/cp2k.inp" --guess "$frame_guess" --scf-mode ot $SPIN_ARG
        [ -s "$d/cp2k.inp" ] || scf_fail "$t" "$d" "vasp2cp2k 没写出 $d/cp2k.inp(见上面 PY 那一步是否报错)"
        ( cd "$d" && mpirun cp2k.psmp -i cp2k.inp > point.out 2>err )
        echo "⚠ SCF_MODE=ot: OT 无虚轨道, 仅供测收敛, 后续 NAC 会因缺虚轨道失败。生产请用 ot+diag。"
        ;;
      *) echo "未知 SCF_MODE=$SCF_MODE (可选 diag/ot+diag/ot)"; exit 1 ;;
    esac
    rm -f "$d"/*.bak-*
    [ "$SCF_MODE" = "ot+diag" ] && rm -f "$d/ot.out" "$d/err_ot"
    if [ "$SCF_MODE" = "ot" ]; then
        [ -s "$d/point.out" ] || scf_fail "$t" "$d" "point.out 是空的"
    else
        scf_ok "$d" || scf_fail "$t" "$d" "校验未通过(检查: 是否收敛 / 是否正常收尾 / wfn 是否写出)"
    fi
    echo "SCF done frame $t (mode=$SCF_MODE, 校验通过)"
}

run_analysis(){
    t="$1"; fidx="${2:-1}"; tag=$(step_tag "$t"); d="scf_run/$tag"
    wfn="$d/${PROJECT}-RESTART.wfn"; ovl="$d/point.out"
    [ -f "$wfn" ] || { echo "no wfn frame $t, skip"; return; }
    if ! need_S "$fidx"; then
        PY check --wfn "$wfn" --out "$ovl" --bmin "$BMIN" --bmax "$BMAX"
        run_cube_overlap "$t"
        echo "analysis done frame $t (轻量: ANALYSIS_STRIDE=$ANALYSIS_STRIDE, 本帧跳过 overlap/ipr/character)"
        return
    fi
    PY check --wfn "$wfn" --overlap "$ovl" --out "$ovl" --bmin "$BMIN" --bmax "$BMAX"
    for isp in $CHANNELS; do
        sfx=""; [ "$SPIN" = "on" ] && sfx=".spin${isp}"
        PY overlap  --wfn "$wfn" --overlap "$ovl" --bmin "$BMIN" --bmax "$BMAX" --ispin "$isp" --outdir "$d"
        [ -f "$d/overlap.dat" ] && mv "$d/overlap.dat" "Ipr_Overlap/overlap/overlap.${tag}${sfx}.dat"
        PY ipr --mode loewdin --wfn "$wfn" --overlap "$ovl" --bmin "$BMIN" --bmax "$BMAX" --ispin "$isp" --outdir "$d"
        [ -f "$d/ipr.dat" ] && mv "$d/ipr.dat" "Ipr_Overlap/ipr/ipr.${tag}${sfx}.dat"
        PY character --wfn "$wfn" --overlap "$ovl" --bmin "$BMIN" --bmax "$BMAX" --ispin "$isp" > "analysis/character.${tag}${sfx}.txt" 2>&1
    done
    PY popanal --out "$ovl" --outdir "$d" > "analysis/pop.${tag}.txt" 2>&1
    rm -f "$d"/*.__S*.npy
    run_cube_overlap "$t"
    echo "analysis done frame $t (自旋通道: $CHANNELS)"
}

run_cube_overlap(){
    t="$1"; tag=$(step_tag "$t"); d="scf_run/$tag"
    [ "$MO_CUBES" = "on" ] || return
    ls "$d"/*WFN_*.cube >/dev/null 2>&1 || { echo "  cube-overlap: frame $t 没有 cube(已清理 / CP2K 没打印), 跳过"; return; }
    PY cube-overlap --cube-dir "$d" --wfn "$d/${PROJECT}-RESTART.wfn" \
        --tag "$tag" --outdir Cube_Overlap 2>&1 | tee "analysis/cube_overlap.${tag}.txt"
    if ls "Cube_Overlap/eh_dens/eh_dens.${tag}.spin"*.dat >/dev/null 2>&1; then
        [ "$KEEP_CUBE" -eq 1 ] || { rm -f "$d"/*WFN_*.cube; \
            [ -f .nac_notes/_cubeclean ] || { mkdir -p .nac_notes; touch .nac_notes/_cubeclean; \
                echo "  cube 已清理(KEEP_CUBE=0); 结果在 Cube_Overlap/  (后续帧同样处理, 不再提示)"; }; }
    else
        echo "  ⚠ cube-overlap 没产出结果 → 保留 cube 供排查(日志: analysis/cube_overlap.${tag}.txt)"
    fi
}

merged_diag(){
    echo "  ── merged.out 诊断 ───────────────────────────────────────────────"
    if grep -q "SCF run NOT converged" "$1/merged.out" 2>/dev/null; then
        echo "  ★ 命中已知坑: merged.out 里出现 'SCF run NOT converged' 并 ABORT。"
        echo "    合并体系的 SCF 注定不收敛(两份拷贝叠在一起), 这【不是错】——但 CP2K 会 abort,"
        echo "    导致 post-SCF 的 &AO_MATRICES 打印根本没执行 → 没有 S 可用。"
        echo "  → 解法: merged_overlap.inp 的 &SCF 里必须有  IGNORE_CONVERGENCE_FAILURE T"
        echo "    本脚本生成的 inp 已自动加。若你这里是【上一版留下的旧 m_* 目录】, 删掉重跑:"
        echo "        rm -rf run_nac/nac/m_*"
    fi
    grep -q "OVERLAP MATRIX" "$1/merged.out" 2>/dev/null \
        || echo "  ⚠ merged.out 里没有 'OVERLAP MATRIX' → &DFT/&PRINT/&AO_MATRICES OVERLAP T 没生效。"
    echo "  ── merged.out 末尾 20 行 ──"; tail -20 "$1/merged.out" 2>/dev/null
    [ -s "$1/err" ] && { echo "  ── stderr ──"; tail -10 "$1/err"; }
    echo "  ──────────────────────────────────────────────────────────────────"
}

clean_merged(){
    [ "$KEEP_MERGED_OUT" -eq 0 ] && [ -f "$1/merged.out" ] || return 0
    rm -f "$1/merged.out" "$1"/*.__S*.npy
    [ -f .nac_notes/_mergedclean ] || { mkdir -p .nac_notes; touch .nac_notes/_mergedclean; \
        echo "  merged.out 已删(KEEP_MERGED_OUT=0; 每对约0.9GB, 后续对同样处理, 不再提示)"; }
}

run_nac_pair(){
    a="$1"; b="$2"; pair="$3"; ta=$(step_tag "$a"); tb=$(step_tag "$b"); ptag=$(step_tag "$pair")

    for cc in $CELLS; do
        case "$cc" in
            average) mdir="run_nac/nac/m_${ta}_${tb}" ;;
            t|tdt|frac) mdir="run_nac/nac/m_${ta}_${tb}_cell_${cc}" ;;
            *) echo "✗✗ CELL_CHOICE 非法: '$CELL_CHOICE' (只能是 t / tdt / average / frac / all)"; exit 1 ;;
        esac
        oroot=$(cell_root "$cc")
        if pair_done "$pair" "$cc"; then clean_merged "$mdir"; continue; fi

        NAC_PAIR_CACHE_DIR="$NAC_PAIR_CACHE_ROOT/$cc"
        export NAC_PAIR_CACHE_DIR
        mkdir -p "$NAC_PAIR_CACHE_DIR"

        if ! pair_cached "$pair" "$cc" && { [ ! -s "$mdir/merged.out" ] || ! grep -q "PROGRAM ENDED AT" "$mdir/merged.out"; }; then
            [ -f "$mdir/merged.out" ] && { echo "  残留的 merged.out 没通过校验 → 重算"; rm -f "$mdir/merged.out"; }
            PY build-merged --out-t "scf_run/$ta/point.out" --out-tdt "scf_run/$tb/point.out" \
                --ref-input "$TEMPLATE" --cell-choice "$cc" --outdir "$mdir" --quiet \
                || { echo "✗✗ build-merged 失败(pair $ta-$tb, cell=$cc) —— 看上面 python 的报错"; exit 1; }
            [ -s "$mdir/merged_overlap.inp" ] \
                || { echo "✗✗ build-merged 没写出 $mdir/merged_overlap.inp"; exit 1; }
            ( cd "$mdir" && mpirun cp2k.psmp -i merged_overlap.inp > merged.out 2>err ) \
                || { echo "✗✗ 合并 overlap 计算失败(pair $ta-$tb, cell=$cc)"; merged_diag "$mdir"; exit 1; }
            grep -q "PROGRAM ENDED AT" "$mdir/merged.out" \
                || { echo "✗✗ $mdir/merged.out 没有正常收尾(ABORT? 被 kill? 磁盘满?)"; merged_diag "$mdir"; exit 1; }
            grep -q "OVERLAP MATRIX" "$mdir/merged.out" \
                || { echo "✗✗ $mdir/merged.out 里没有 OVERLAP MATRIX —— 这一步的唯一产物没拿到"; \
                     merged_diag "$mdir"; exit 1; }
            rm -f "$mdir/MERGED-RESTART.wfn"
        fi

        for isp in $CHANNELS; do
            if [ "$SPIN" = "on" ]; then sp_sub="/spin${isp}"; else sp_sub=""; fi
            cf=$(cache_file "$cc" "$pair" "$isp")
            for sub in $NAC_SETS; do
                od="${oroot}/${sub}${sp_sub}"; ensure_dir "$od/ham_ry"; h="$od/ham_ry/0_Ham_${pair}"
                [ -s "${h}_re" ] && [ -s "${h}_im" ] && [ -s "${h}.meta.npz" ] && continue
                if [ -s "$cf" ]; then set -- --from-cache "$cf"
                else set -- --wfn-t "scf_run/$ta/${PROJECT}-RESTART.wfn" \
                            --wfn-tdt "scf_run/$tb/${PROJECT}-RESTART.wfn" --overlap "$mdir/merged.out"; fi
                PY wfn-nac "$@" --track "$(nac_track "$sub")" \
                    --dt "$DT_PER_USED_FRAME" --bmin "$BMIN" --bmax "$BMAX" --outdir "$od" \
                    --ispin "$isp" --legacy-tag "$ptag" --terse --degen-thresh "$DEGEN_THRESH" \
                    || { echo "✗✗ wfn-nac 失败 (pair $ta-$tb, spin $isp, cell $cc, $sub)。中止。"; exit 1; }
                [ -s "${h}_re" ] && [ -s "${h}_im" ] && [ -s "${h}.meta.npz" ] \
                    || { echo "✗✗ wfn-nac 没写完整 ${h}_re/_im/.meta.npz。中止。"; exit 1; }
                [ "$pair" -eq "$PAIR0" ] && rm -f "$od/energy"
                cat "$od/energy_by_band" >> "$od/energy"
            done
        done

        pair_done "$pair" "$cc" && clean_merged "$mdir"
    done
    echo "NAC + Ham(on-the-fly) done pair $ta-$tb (自旋通道: $CHANNELS; 胞: $CELLS; $NAC_SETS)"
}

PAIR=$(( (FRAME_START - GLOBAL_FIRST_FRAME) / FRAME_STRIDE ))
PAIR0=$PAIR
PREV=""; PREV2=""; FIRST=1; PREFLIGHT=0; FIDX=0
echo "全局配对编号: 本段从 PAIR=$PAIR 起(GLOBAL_FIRST_FRAME=$GLOBAL_FIRST_FRAME, FRAME_STRIDE=$FRAME_STRIDE)"
for FRM in $FRAME_IDS; do
    FIDX=$((FIDX+1))
    if [ -n "$PREV" ]; then NEXT=$((PAIR+1)); else NEXT=$PAIR; fi
    if { [ -z "$PREV" ] || pair_cached "$PAIR"; } && pair_cached "$NEXT"; then
        [ -n "$PREV" ] && run_nac_pair "$PREV" "$FRM" "$PAIR"
        PAIR=$NEXT; PREV2="$PREV"; PREV="$FRM"; FIRST=0
        continue
    fi
    if [ "$FIRST" -eq 1 ]; then
        run_scf "$FRM" 1 "" "$FIDX"
    else
        run_scf "$FRM" 0 "$PREV" "$FIDX"
    fi
    if [ "$PREFLIGHT" -eq 0 ]; then
        PY check --wfn "scf_run/$(step_tag "$FRM")/${PROJECT}-RESTART.wfn" \
            --bmin "$BMIN" --bmax "$BMAX" --strict || exit 1
        PREFLIGHT=1
    fi
    run_analysis "$FRM" "$FIDX"
    [ -n "$PREV" ] && { run_nac_pair "$PREV" "$FRM" "$PAIR"; PAIR=$((PAIR+1)); }
    [ "$KEEP_WFN" -eq 1 ] || { [ -n "$PREV2" ] && [ "$(_dec "$PREV2")" -ne "$(_dec "$FRAME_START")" ] && rm -f "scf_run/$(step_tag "$PREV2")/${PROJECT}-RESTART.wfn"; }
    [ "$KEEP_OUT" -eq 1 ] || { [ -n "$PREV2" ] && [ "$(_dec "$PREV2")" -ne "$(_dec "$FRAME_START")" ] && rm -f "scf_run/$(step_tag "$PREV2")/point.out" "scf_run/$(step_tag "$PREV2")/err"; }
    PREV2="$PREV"; PREV="$FRM"; FIRST=0
done

if [ "$SPIN" = "on" ]; then
    echo "完成(自旋极化)。NAC/Ham 分自旋: run_nac/<套名>/spin1/ 和 .../spin2/ (alpha/beta 各一套独立 Hvib)。"
    echo "  两个自旋通道相互独立(跨自旋 NAC=0), PYXAID 里按两个通道分别做动力学。"
else
    echo "完成(闭壳层)。Ham(Ry) 在 run_nac/<套名>/ham_ry/; phase_corr 的实部含 full G^T E G 非对角。"
fi
echo "本次输出: $NAC_SETS"
if [ "$MO_CUBES" = "on" ]; then
    echo "电子-空穴实空间 overlap → Cube_Overlap/{eh_dens,eh_amp,eh_cos}/*.<帧>.spin<n>.dat"
    echo "  逐帧汇总(直接拿去画随相变的趋势): Cube_Overlap/summary.csv"
    echo "  每个 cube 到底是哪条轨道(真 HOMO/LUMO 按占据数定, 不按下标猜): Cube_Overlap/index/"
    echo "  ★变胞轨迹比趋势用 eh_cos(无量纲); 要和文献绝对值对表用 eh_dens(注意文献是 |ψ|² 还是 |ψ| 约定)。"
fi
