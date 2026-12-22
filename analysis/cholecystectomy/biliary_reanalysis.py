#!/usr/bin/env python3
"""Reproducible, read-only-source biliary reanalysis."""
from __future__ import annotations

import hashlib
import math
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_ROOT_VALUE = os.environ.get('BILIARY_DATA_ROOT')
DATA_ROOT = Path(DATA_ROOT_VALUE).expanduser() if DATA_ROOT_VALUE else None
OUT = Path(os.environ.get('BILIARY_REANALYSIS_ROOT', str(REPO_ROOT / 'build/primary'))).expanduser()
MATRIX_REL_PATHS = {
    'ds1': Path('work/dada2/ds1/genus_table.tsv'),
    'ds2': Path('work/dada2/ds2/genus_table.tsv'),
    'ds3': Path('work/dada2/ds3/genus_table.tsv'),
    'ds4': Path('work/dada2/ds4/genus_table.tsv'),
    'mao': Path('work/dada2/mao/genus_table.tsv'),
}
T2_SIGNATURE_PATH = REPO_ROOT / 'data/reference/T2_frozen_signature.csv'
SEED = 20261210
B = 5000
ALPHA = 0.05
EXPECTED_PAIRS = {'ds2_6M': 10, 'ds2_12M': 10, 'ds3_3M': 21, 'ds4_post': 28, 'mao_1M': 45}
FAMILIES = list(EXPECTED_PAIRS)

def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def load_matrix(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep='\t', index_col=0)
    df.index = df.index.astype(str)
    df.columns = df.columns.astype(str)
    return df.apply(pd.to_numeric, errors='coerce').fillna(0.0)

def clr(df: pd.DataFrame, genera: list[str], pseudo: float = 0.5) -> pd.DataFrame:
    x = np.log(df[genera].to_numpy(dtype=float) + pseudo)
    return pd.DataFrame(x - x.mean(axis=1, keepdims=True), index=df.index, columns=genera)

def parse_sample(sample: str, dataset: str) -> tuple[str, str] | None:
    if dataset == 'ds2':
        if '-' not in sample:
            return None
        sid, visit = sample.rsplit('-', 1)
        return sid, visit
    if dataset == 'ds3':
        m = re.match(r'^ASN\.(pre|post)(.+)$', sample)
        return (m.group(2), 'BL' if m.group(1) == 'pre' else '3M') if m else None
    if dataset == 'ds4':
        m = re.match(r'^(.+)-([12])$', sample)
        return (m.group(1), 'BL' if m.group(2) == '1' else 'post') if m else None
    if dataset == 'mao':
        s = sample.removesuffix('_1.fq.gz')
        m = re.match(r'^T([012])-(.+)$', s)
        if not m:
            return None
        return m.group(2), {'0': 'BL', '1': '1M', '2': 'T2'}[m.group(1)]
    return None

def make_pairs(mat: pd.DataFrame, dataset: str, visit: str, genera: list[str], pseudo: float = 0.5):
    duplicate_sample_rows = int(mat.index.duplicated(keep=False).sum())
    if duplicate_sample_rows:
        raise ValueError(f'duplicate sample rows: {dataset}/{visit}; count={duplicate_sample_rows}')
    parsed = [(s, parse_sample(s, dataset)) for s in mat.index]
    parsed = [(s, key) for s, key in parsed if key is not None]

    def unique_sample_map(timepoint: str):
        sample_map: dict[str, str] = {}
        duplicate_subject_rows = 0
        for sample, (subject_id, tp) in parsed:
            if tp != timepoint:
                continue
            if subject_id in sample_map:
                duplicate_subject_rows += 1
            else:
                sample_map[subject_id] = sample
        if duplicate_subject_rows:
            raise ValueError(f'duplicate subject/timepoint mapping: {dataset}/{timepoint}; count={duplicate_subject_rows}')
        return sample_map, duplicate_subject_rows

    pre, pre_duplicates = unique_sample_map('BL')
    post, post_duplicates = unique_sample_map(visit)
    ids = sorted(set(pre) & set(post))
    c = clr(mat, genera, pseudo)
    delta = np.vstack([c.loc[post[sid]].to_numpy() - c.loc[pre[sid]].to_numpy() for sid in ids])
    report = {
        'family': f'{dataset}_{visit}', 'baseline_samples': len(pre), 'followup_samples': len(post),
        'matched_pairs': len(ids), 'unpaired_baseline': len(set(pre) - set(post)),
        'unpaired_followup': len(set(post) - set(pre)), 'sample_rows_unparsed': len(mat) - len(parsed),
        'duplicate_sample_rows': duplicate_sample_rows, 'duplicate_baseline_subject_rows': pre_duplicates,
        'duplicate_followup_subject_rows': post_duplicates,
    }
    return ids, delta, report

def exact_median_ci(x: np.ndarray, alpha: float) -> tuple[float, float, bool, int]:
    vals = np.sort(np.asarray(x, dtype=float))
    n = len(vals)
    kstar = 0
    for k in range(1, n // 2 + 1):
        if 2.0 * stats.binom.cdf(k - 1, n, 0.5) <= alpha:
            kstar = k
        else:
            break
    if kstar == 0:
        return -math.inf, math.inf, False, 0
    return float(vals[kstar - 1]), float(vals[n - kstar]), True, kstar

def sign_pvalue(x: np.ndarray) -> tuple[float, int, int]:
    x = np.asarray(x, dtype=float)
    x = x[x != 0]
    n = len(x)
    pos = int(np.sum(x > 0))
    p = 1.0 if n == 0 else float(stats.binomtest(pos, n, 0.5, alternative='two-sided').pvalue)
    return p, pos, n

def holm(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    m = len(p)
    order = np.argsort(p)
    sorted_adj = np.maximum.accumulate((m - np.arange(m)) * p[order])
    out = np.empty(m, dtype=float)
    out[order] = np.minimum(sorted_adj, 1.0)
    return out

def write_df(name: str, rows: list[dict]) -> pd.DataFrame:
    df = pd.DataFrame(rows)
    df.to_csv(OUT / name, index=False)
    return df

def main() -> None:
    if DATA_ROOT is None:
        raise RuntimeError('set BILIARY_DATA_ROOT to the external data root containing work/dada2/{ds1,ds2,ds3,ds4,mao}/genus_table.tsv')
    matrix_paths = {name: DATA_ROOT / rel for name, rel in MATRIX_REL_PATHS.items()}
    input_paths = {**matrix_paths, 'T2_frozen_signature': T2_SIGNATURE_PATH}
    input_labels = {name: str(rel) for name, rel in MATRIX_REL_PATHS.items()}
    input_labels['T2_frozen_signature'] = 'data/reference/T2_frozen_signature.csv'
    missing = [str(path) for path in input_paths.values() if not path.is_file()]
    if missing:
        raise FileNotFoundError('required input file(s) not found: ' + ', '.join(missing))
    before = {name: sha256(path) for name, path in input_paths.items()}
    OUT.mkdir(parents=True, exist_ok=True)
    matrices = {
        name: load_matrix(path) for name, path in matrix_paths.items()
    }
    common = set(matrices['ds1'].columns)
    for df in list(matrices.values())[1:]:
        common &= set(df.columns)
    genera = sorted(common)
    if len(genera) != 112:
        raise RuntimeError(f'expected locked 112-genus intersection; found {len(genera)}')

    target = pd.read_csv(T2_SIGNATURE_PATH)
    if len(target) != 20 or not set(target.genus).issubset(set(genera)):
        raise RuntimeError('frozen target must contain 20 genera within shared 112-genus universe')
    target = target.set_index('genus')
    pair_data: dict[str, tuple[list[str], np.ndarray]] = {}
    pair_rows = []
    for fam, ds, visit in [('ds2_6M', 'ds2', '6M'), ('ds2_12M', 'ds2', '12M'),
                           ('ds3_3M', 'ds3', '3M'), ('ds4_post', 'ds4', 'post'), ('mao_1M', 'mao', '1M')]:
        ids, d, report = make_pairs(matrices[ds], ds, visit, genera)
        if len(ids) != EXPECTED_PAIRS[fam]:
            raise RuntimeError(f'{fam} expected {EXPECTED_PAIRS[fam]} pairs, observed {len(ids)}')
        pair_data[fam] = (ids, d)
        pair_rows.append(report)
    ids6, ids12 = pair_data['ds2_6M'][0], pair_data['ds2_12M'][0]
    pair_rows.append({'family': 'ds2_6M_vs_12M_pairing_check', 'baseline_samples': 10,
                      'followup_samples': 10, 'matched_pairs': len(set(ids6) & set(ids12)),
                      'unpaired_baseline': len(set(ids6) ^ set(ids12)), 'unpaired_followup': 0,
                      'sample_rows_unparsed': 0})
    if set(ids6) != set(ids12):
        raise RuntimeError('ds2 6M/12M participant sets differ; clustered resampling not valid')
    write_df('pairing_and_metadata_counts.csv', pair_rows)

    # Discovery ΔX uses the locked estimand: median PC CLR minus median HC CLR.
    d1 = matrices['ds1']
    clr1 = clr(d1, genera)
    pc_mask = np.array([s.startswith('PC') for s in d1.index])
    hc_mask = np.array([s.startswith('HC') for s in d1.index])
    if pc_mask.sum() != 52 or hc_mask.sum() != 52:
        raise RuntimeError(f'discovery sample count mismatch: PC={pc_mask.sum()}, HC={hc_mask.sum()}')
    pc = clr1.loc[pc_mask].to_numpy()
    hc = clr1.loc[hc_mask].to_numpy()
    dx = np.median(pc, axis=0) - np.median(hc, axis=0)

    # Exact two-sided sign inference and order-statistic simultaneous intervals.
    all_rows: list[dict] = []
    p_all = []
    locs = []
    alpha_cell = ALPHA / (len(genera) * len(FAMILIES))
    for fam in FAMILIES:
        ids, delta = pair_data[fam]
        for j, g in enumerate(genera):
            d = delta[:, j]
            p, npos, nsign = sign_pvalue(d)
            lo, hi, finite, k = exact_median_ci(d, alpha_cell)
            all_rows.append({
                'family': fam, 'genus': g, 'feature_type': ('unassigned_category' if g == 'unassigned' else 'named_genus'),
                'n_pairs': len(ids), 'median_delta_clr': float(np.median(d)),
                'delta_x_pc_minus_hc_median_clr': float(dx[j]), 'p_sign_two_sided': p,
                'n_nonzero_pairs': nsign, 'n_positive_nonzero': npos,
                'ci95_fwer560_lo': lo, 'ci95_fwer560_hi': hi, 'ci_finite_at_fwer560': finite,
                'order_stat_k': k,
            })
            p_all.append(p); locs.append((fam, g))
    p_all = np.asarray(p_all)
    adj_global = holm(p_all)
    for i, row in enumerate(all_rows):
        row['p_holm_global_560'] = float(adj_global[i])
    for fam in FAMILIES:
        ix = [i for i, row in enumerate(all_rows) if row['family'] == fam]
        adj_f = holm(p_all[ix])
        for local_i, global_i in enumerate(ix):
            all_rows[global_i]['p_holm_within_112'] = float(adj_f[local_i])

    # Paired subject bootstrap. Reuse the same ds2 indices at both visits and the
    # same independent discovery draw for every family in a replicate.
    rng = np.random.default_rng(SEED)
    boot_dw = {f: np.empty((B, len(genera)), dtype=float) for f in FAMILIES}
    boot_dx = np.empty((B, len(genera)), dtype=float)
    for b in range(B):
        idx_d2 = rng.integers(0, len(ids6), size=len(ids6))
        idx_d3 = rng.integers(0, len(pair_data['ds3_3M'][0]), size=len(pair_data['ds3_3M'][0]))
        idx_d4 = rng.integers(0, len(pair_data['ds4_post'][0]), size=len(pair_data['ds4_post'][0]))
        idx_mao = rng.integers(0, len(pair_data['mao_1M'][0]), size=len(pair_data['mao_1M'][0]))
        boot_dw['ds2_6M'][b] = np.median(pair_data['ds2_6M'][1][idx_d2], axis=0)
        boot_dw['ds2_12M'][b] = np.median(pair_data['ds2_12M'][1][idx_d2], axis=0)
        boot_dw['ds3_3M'][b] = np.median(pair_data['ds3_3M'][1][idx_d3], axis=0)
        boot_dw['ds4_post'][b] = np.median(pair_data['ds4_post'][1][idx_d4], axis=0)
        boot_dw['mao_1M'][b] = np.median(pair_data['mao_1M'][1][idx_mao], axis=0)
        ip = rng.integers(0, len(pc), size=len(pc)); ih = rng.integers(0, len(hc), size=len(hc))
        boot_dx[b] = np.median(pc[ip], axis=0) - np.median(hc[ih], axis=0)
    point_dw = np.concatenate([np.median(pair_data[f][1], axis=0) for f in FAMILIES])
    boot_dw_flat = np.concatenate([boot_dw[f] for f in FAMILIES], axis=1)
    point_dx_flat = np.tile(dx, len(FAMILIES))
    boot_dx_flat = np.tile(boot_dx, (1, len(FAMILIES)))
    point_contrast = point_dw - point_dx_flat
    boot_contrast = boot_dw_flat - boot_dx_flat
    point_dx_minus_dw = -point_contrast
    boot_dx_minus_dw = -boot_contrast
    point_abs_reduction = np.abs(point_dx_flat) - np.abs(point_dw)
    boot_abs_reduction = np.abs(boot_dx_flat) - np.abs(boot_dw_flat)

    def joint_interval(point: np.ndarray, boot: np.ndarray):
        se = np.std(boot, axis=0, ddof=1)
        safe = np.where(se > 0, se, 1.0)
        tmax = np.max(np.abs((boot - point) / safe), axis=1)
        crit = float(np.quantile(tmax, 0.95))
        return point - crit * se, point + crit * se, crit, se

    dw_lo, dw_hi, dw_crit, dw_se = joint_interval(point_dw, boot_dw_flat)
    con_lo, con_hi, con_crit, con_se = joint_interval(point_contrast, boot_contrast)
    xmw_lo, xmw_hi, xmw_crit, xmw_se = joint_interval(point_dx_minus_dw, boot_dx_minus_dw)
    abs_lo, abs_hi, abs_crit, abs_se = joint_interval(point_abs_reduction, boot_abs_reduction)
    bdw_lo = np.quantile(boot_dw_flat, 0.025, axis=0)
    bdw_hi = np.quantile(boot_dw_flat, 0.975, axis=0)
    bc_lo = np.quantile(boot_contrast, 0.025, axis=0)
    bc_hi = np.quantile(boot_contrast, 0.975, axis=0)
    flat_i = 0
    for fam in FAMILIES:
        for j, g in enumerate(genera):
            row = all_rows[flat_i]
            row.update({
                'boot_pointwise_dw_lo': float(bdw_lo[flat_i]), 'boot_pointwise_dw_hi': float(bdw_hi[flat_i]),
                'boot_joint_maxT_dw_lo': float(dw_lo[flat_i]), 'boot_joint_maxT_dw_hi': float(dw_hi[flat_i]),
                'boot_joint_maxT_deltaW_minus_deltaX_lo': float(con_lo[flat_i]),
                'boot_joint_maxT_deltaW_minus_deltaX_hi': float(con_hi[flat_i]),
                'delta_x_minus_delta_w_point': float(point_dx_minus_dw[flat_i]),
                'boot_joint_maxT_deltaX_minus_deltaW_lo': float(xmw_lo[flat_i]),
                'boot_joint_maxT_deltaX_minus_deltaW_hi': float(xmw_hi[flat_i]),
                'boot_joint_maxT_abs_magnitude_reduction_point': float(point_abs_reduction[flat_i]),
                'boot_joint_maxT_abs_magnitude_reduction_lo': float(abs_lo[flat_i]),
                'boot_joint_maxT_abs_magnitude_reduction_hi': float(abs_hi[flat_i]),
                'joint_delta_x_minus_delta_w_excludes_zero': bool(xmw_lo[flat_i] > 0 or xmw_hi[flat_i] < 0),
                'joint_abs_magnitude_reduction_excludes_zero': bool(abs_lo[flat_i] > 0 or abs_hi[flat_i] < 0),
                'boot_pointwise_deltaW_minus_deltaX_lo': float(bc_lo[flat_i]),
                'boot_pointwise_deltaW_minus_deltaX_hi': float(bc_hi[flat_i]),
                'bootstrap_dw_se': float(dw_se[flat_i]), 'bootstrap_contrast_se': float(con_se[flat_i]),
                'bootstrap_joint_critical_dw_maxT': dw_crit, 'bootstrap_joint_critical_contrast_maxT': con_crit,
            })
            flat_i += 1
    full = write_df('full_112x5_inference.csv', all_rows)

    # Frozen 20 target cells remain a fixed 100-row descriptive table.
    target_rows = []
    for fam in FAMILIES:
        fam_rows = full[full.family == fam].set_index('genus')
        for g, x in target.iterrows():
            r = fam_rows.loc[g]
            if float(x.dx_lo) > 0:
                dclass = 'up_identifiable'
            elif float(x.dx_hi) < 0:
                dclass = 'down_identifiable'
            else:
                dclass = 'unidentifiable_crosses_zero'
            identified = dclass != 'unidentifiable_crosses_zero'
            med = float(r.median_delta_clr)
            dw_boot_lo, dw_boot_hi = float(r.boot_joint_maxT_dw_lo), float(r.boot_joint_maxT_dw_hi)
            target_rows.append({
                'family': fam, 'genus': g, 'feature_type': ('unassigned_category' if g == 'unassigned' else 'named_genus'),
                'n_pairs': int(r.n_pairs), 'delta_w_median_clr': med,
                'delta_w_exact_fwer560_lo': float(r.ci95_fwer560_lo),
                'delta_w_exact_fwer560_hi': float(r.ci95_fwer560_hi),
                'delta_w_joint_bootstrap_lo': float(r.boot_joint_maxT_dw_lo),
                'delta_w_joint_bootstrap_hi': float(r.boot_joint_maxT_dw_hi),
                'delta_x_locked_point': float(x.dx), 'delta_x_locked_lo': float(x.dx_lo),
                'delta_x_locked_hi': float(x.dx_hi), 'frozen_direction_status': dclass,
                'delta_x_recomputed_same_112_point': float(r.delta_x_pc_minus_hc_median_clr),
                'delta_x_recomputed_minus_locked': float(r.delta_x_pc_minus_hc_median_clr) - float(x.dx),
                'directional_comparison_applicable': identified,
                'direction_match_by_median': (med > 0 if dclass == 'up_identifiable' else med < 0 if dclass == 'down_identifiable' else np.nan),
                'fixed_reference_ci_excludes_dx_point': ((float(r.ci95_fwer560_hi) < float(x.dx)) if dclass == 'up_identifiable' else
                                                           (float(r.ci95_fwer560_lo) > float(x.dx)) if dclass == 'down_identifiable' else np.nan),
                'fixed_reference_ci_excludes_dx_uncertainty_bound': ((float(r.ci95_fwer560_hi) < float(x.dx_lo)) if dclass == 'up_identifiable' else
                                                                       (float(r.ci95_fwer560_lo) > float(x.dx_hi)) if dclass == 'down_identifiable' else np.nan),
                'followup_only_joint_ci_below_fixed_dx_point': bool(dw_boot_hi < float(x.dx)),
                'followup_only_joint_ci_above_fixed_dx_point': bool(dw_boot_lo > float(x.dx)),
                'followup_only_joint_ci_disjoint_from_fixed_dx_point': bool(dw_boot_hi < float(x.dx) or dw_boot_lo > float(x.dx)),
                'conditional_followup_only_ci_excludes_dx_in_frozen_direction': ((dw_boot_hi < float(x.dx)) if dclass == 'up_identifiable' else
                                                                                  (dw_boot_lo > float(x.dx)) if dclass == 'down_identifiable' else np.nan),
                'conditional_followup_only_ci_excludes_dx_uncertainty_bound': ((dw_boot_hi < float(x.dx_lo)) if dclass == 'up_identifiable' else
                                                                                (dw_boot_lo > float(x.dx_hi)) if dclass == 'down_identifiable' else np.nan),
                'underlying_both_population_contrast_point_deltaX_minus_deltaW': float(r.delta_x_minus_delta_w_point),
                'underlying_both_population_contrast_joint_lo_deltaX_minus_deltaW': float(r.boot_joint_maxT_deltaX_minus_deltaW_lo),
                'underlying_both_population_contrast_joint_hi_deltaX_minus_deltaW': float(r.boot_joint_maxT_deltaX_minus_deltaW_hi),
                'contrast_two_sided_joint_ci_excludes_zero': bool(r.joint_delta_x_minus_delta_w_excludes_zero),
                'absolute_magnitude_reduction_point': float(r.boot_joint_maxT_abs_magnitude_reduction_point),
                'absolute_magnitude_reduction_joint_lo': float(r.boot_joint_maxT_abs_magnitude_reduction_lo),
                'absolute_magnitude_reduction_joint_hi': float(r.boot_joint_maxT_abs_magnitude_reduction_hi),
                'absolute_magnitude_reduction_joint_ci_excludes_zero': bool(r.joint_abs_magnitude_reduction_excludes_zero),
                'contrast_favors_reduction_by_frozen_sign': ((float(r.boot_joint_maxT_deltaX_minus_deltaW_lo) > 0)
                                                              if dclass == 'up_identifiable' else
                                                              (float(r.boot_joint_maxT_deltaX_minus_deltaW_hi) < 0)
                                                              if dclass == 'down_identifiable' else np.nan),
                'joint_sign_p_holm_560': float(r.p_holm_global_560),
            })
    target_df = write_df('frozen_target_100_conditional.csv', target_rows)

    # Family-level counts with explicit denominators and non-identifiable targets.
    family_rows = []
    for fam in FAMILIES:
        fr = full[full.family == fam]
        tr = target_df[target_df.family == fam]
        direction_n = int(tr.directional_comparison_applicable.sum())
        family_rows.append({
            'family': fam, 'n_pairs': EXPECTED_PAIRS[fam], 'full_universe_features': len(fr), 'full_universe_fwer_significant_holm560': int((fr.p_holm_global_560 < ALPHA).sum()),
            'primary_joint_delta_x_minus_delta_w_ci_excludes_zero_of_112': int(fr.joint_delta_x_minus_delta_w_excludes_zero.sum()),
            'primary_joint_absolute_magnitude_reduction_positive_of_112': int(((fr.boot_joint_maxT_abs_magnitude_reduction_lo > 0)).sum()),
            'family_fwer_significant_holm112': int((fr.p_holm_within_112 < ALPHA).sum()),
            'primary_target_cells_of_100': len(tr), 'frozen_direction_identifiable': direction_n,
            'frozen_direction_unidentifiable_crosses_zero': len(tr) - direction_n,
            'conditional_direction_matches_of_identifiable': int(tr.loc[tr.directional_comparison_applicable, 'direction_match_by_median'].fillna(False).sum()),
            'conditional_fixed_dx_point_excluded_of_identifiable': int(tr.loc[tr.directional_comparison_applicable, 'fixed_reference_ci_excludes_dx_point'].fillna(False).sum()),
            'conditional_fixed_dx_uncertainty_bound_excluded_of_identifiable': int(tr.loc[tr.directional_comparison_applicable, 'fixed_reference_ci_excludes_dx_uncertainty_bound'].fillna(False).sum()),
            'conditional_followup_only_joint_ci_excludes_dx_point_of_identifiable': int(tr.loc[tr.directional_comparison_applicable, 'conditional_followup_only_ci_excludes_dx_in_frozen_direction'].fillna(False).sum()),
            'conditional_followup_only_joint_ci_excludes_dx_uncertainty_bound_of_identifiable': int(tr.loc[tr.directional_comparison_applicable, 'conditional_followup_only_ci_excludes_dx_uncertainty_bound'].fillna(False).sum()),
            'followup_only_joint_ci_disjoint_from_fixed_dx_point_of_20': int(tr.followup_only_joint_ci_disjoint_from_fixed_dx_point.sum()),
            'conditional_contrast_favors_reduction_by_frozen_sign_of_identifiable': int(tr.loc[tr.directional_comparison_applicable, 'contrast_favors_reduction_by_frozen_sign'].fillna(False).sum()),
            'global_exact_ci_finite_cells_of_112': int(fr.ci_finite_at_fwer560.sum()),
        })
    family_df = write_df('family_counts.csv', family_rows)
    write_df('locked_delta_x_reconciliation.csv', [
        {'genus': g, 'feature_type': ('unassigned_category' if g == 'unassigned' else 'named_genus'),
         'delta_x_locked': float(target.loc[g, 'dx']),
         'delta_x_locked_lo': float(target.loc[g, 'dx_lo']), 'delta_x_locked_hi': float(target.loc[g, 'dx_hi']),
         'delta_x_recomputed_same_112_point': float(full.loc[full.genus == g, 'delta_x_pc_minus_hc_median_clr'].iloc[0]),
         'recomputed_minus_locked': float(full.loc[full.genus == g, 'delta_x_pc_minus_hc_median_clr'].iloc[0] - target.loc[g, 'dx'])}
        for g in target.index
    ])

    # Fixed analytical bands are reported separately; none is a validated clinical MCID.
    margin_rows = []
    for fam in FAMILIES:
        fr = full[full.family == fam]
        for margin in (0.5, 1.0, 1.5):
            margin_rows.append({
                'family': fam, 'margin_abs_clr': margin, 'status': 'analytical sensitivity only; no validated clinical MCID',
                'simultaneous_boot_ci_wholly_within_margin': int(((fr.boot_joint_maxT_dw_lo >= -margin) &
                                                                   (fr.boot_joint_maxT_dw_hi <= margin)).sum()),
                'full_universe_denominator': len(fr),
                'frozen_target_simultaneous_ci_wholly_within_margin': int(((fr[fr.genus.isin(target.index)].boot_joint_maxT_dw_lo >= -margin) &
                                                                           (fr[fr.genus.isin(target.index)].boot_joint_maxT_dw_hi <= margin)).sum()),
                'frozen_target_denominator': len(target),
            })
    write_df('fixed_analytical_margin_sensitivity.csv', margin_rows)

    # Pseudocount and depth sensitivity inputs; these do not alter the frozen primary.
    sens_rows = []
    for pseudo in (0.1, 1.0):
        for fam, ds, visit in [('ds2_6M','ds2','6M'), ('ds2_12M','ds2','12M'), ('ds3_3M','ds3','3M'), ('ds4_post','ds4','post'), ('mao_1M','mao','1M')]:
            ids, d, _ = make_pairs(matrices[ds], ds, visit, genera, pseudo=pseudo)
            for j, g in enumerate(genera):
                sens_rows.append({'pseudocount': pseudo, 'family': fam, 'genus': g, 'n_pairs': len(ids), 'median_delta_clr': float(np.median(d[:, j]))})
    write_df('pseudocount_sensitivity.csv', sens_rows)
    depth_rows = []
    for fam, ds, visit in [('ds2_6M','ds2','6M'), ('ds2_12M','ds2','12M'), ('ds3_3M','ds3','3M'), ('ds4_post','ds4','post'), ('mao_1M','mao','1M')]:
        mat = matrices[ds]
        ids, d = pair_data[fam]
        meta = {s: parse_sample(s, ds) for s in mat.index}
        pre = {sid:s for s,(sid,tp) in meta.items() if tp == 'BL'}
        post = {sid:s for s,(sid,tp) in meta.items() if tp == visit}
        depth = mat.drop(columns=['unassigned'], errors='ignore').sum(axis=1)
        pair_depth = np.array([[depth[pre[sid]], depth[post[sid]]] for sid in ids], dtype=float)
        for threshold in (0, 1000, 5000, 10000):
            keep = np.min(pair_depth, axis=1) >= threshold
            depth_rows.append({'family': fam, 'min_assigned_reads_per_sample': threshold,
                               'pairs_retained': int(keep.sum()), 'pairs_original': len(ids),
                               'median_pair_min_depth': float(np.median(np.min(pair_depth, axis=1))),
                               'min_sample_depth': float(pair_depth.min()), 'max_sample_depth': float(pair_depth.max())})
    write_df('depth_sensitivity.csv', depth_rows)

    # Latest-follow-up-only sensitivity removes ds2_6M; it does not change primary 100 cells.
    latest = full[full.family != 'ds2_6M'].copy()
    latest_adj = holm(latest.p_sign_two_sided.to_numpy())
    latest['p_holm_latest_four_families'] = latest_adj
    latest.to_csv(OUT / 'latest_visit_only_4family_sensitivity.csv', index=False)
    loo_rows = []
    for omitted in FAMILIES:
        remain = full[full.family != omitted]
        adj = holm(remain.p_sign_two_sided.to_numpy())
        sig = remain.loc[adj < ALPHA, 'genus'].unique()
        base_sig = full.loc[full.p_holm_global_560 < ALPHA, 'genus'].unique()
        union = set(sig) | set(base_sig)
        loo_rows.append({'omitted_family': omitted, 'remaining_cells': len(remain),
                         'holm_significant_cells': int((adj < ALPHA).sum()),
                         'significant_genera_any_family': len(sig),
                         'jaccard_vs_full_significant_genera': (len(set(sig) & set(base_sig))/len(union) if union else np.nan)})
    write_df('leave_one_family_out_stability.csv', loo_rows)

    # Hash only the input files read by this run; never write to those files.
    after = {name: sha256(path) for name, path in input_paths.items()}
    integrity = [{'source': input_labels[name], 'sha256_before': before[name], 'sha256_after': after[name],
                  'unchanged': before[name] == after[name]} for name in input_paths]
    write_df('source_integrity_check.csv', integrity)
    if not all(row['unchanged'] for row in integrity):
        raise RuntimeError('one or more input files changed during the analysis; see source_integrity_check.csv')

    # Compact narrative without sample identifiers.
    report = [
        '# Biliary primary reanalysis (2026-12-10)', '',
        f'- Shared taxonomic feature universe: {len(genera)} bins ({len(genera)-1} named genera plus `unassigned`); primary frozen target: {len(target)} bins × {len(FAMILIES)} follow-up families = {len(target)*len(FAMILIES)} cells.',
        f'- Primary comparison: two-sided joint max-|t| bootstrap intervals for ΔX−ΔW and |ΔX|−|ΔW| over all {len(genera)*len(FAMILIES)} cells, including discovery and paired-follow-up uncertainty. Exact sign tests of ΔW=0 and Holm FWER counts are supportive.',
        '- The median-change estimand is post minus baseline CLR within person; positive is increase. The discovery estimand is median PC CLR minus median HC CLR; positive is higher in cases. Their difference is descriptive.',
        '- Frozen target directions use the locked discovery interval: wholly positive/negative only. Intervals crossing zero are non-identifiable and remain in the 100-cell table with directional comparisons not applicable.',
        f'- Bootstrap: {B} subject-level replicates, seed {SEED}; ds2 6M and 12M reuse identical participant resamples. `ΔW` intervals use follow-up data only; `ΔW−ΔX` intervals add discovery-sample uncertainty.',
        '- No validated clinically meaningful CLR margin was identified; 0.5, 1.0, and 1.5 CLR are analytical sensitivity bands only.',
        '- The bootstrap for |ΔX|−|ΔW| has a nonregular kink near zero; its three positive intervals (all Megamonas) are exploratory and should not carry the same weight as the signed ΔX−ΔW contrast.',
        '', '## Family results', '',
        '| Family | n pairs | Joint ΔX−ΔW CI excludes 0 /112 | Joint |ΔX|−|ΔW| >0 /112 | ΔW sign-test FWER /112 | Frozen directions identifiable /20 | Direction matches /identifiable |',
        '|---|---:|---:|---:|---:|---:|---:|',
    ]
    for r in family_rows:
        report.append(f"| {r['family']} | {r['n_pairs']} | {r['primary_joint_delta_x_minus_delta_w_ci_excludes_zero_of_112']} | {r['primary_joint_absolute_magnitude_reduction_positive_of_112']} | {r['family_fwer_significant_holm112']} | {r['frozen_direction_identifiable']} | {r['conditional_direction_matches_of_identifiable']} |")
    (OUT / 'SUMMARY.md').write_text('\n'.join(report) + '\n')
    print(f'completed: universe={len(genera)} target_cells={len(target)*len(FAMILIES)} bootstrap={B}', flush=True)
    print(f'outputs={OUT}', flush=True)

if __name__ == '__main__':
    main()
