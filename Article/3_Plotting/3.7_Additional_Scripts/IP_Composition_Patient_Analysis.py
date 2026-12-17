###############################################################################
###############################################################################

# Program: IP_Composition_Patient_Analysis.py
# Date: 10/12/2026
# Version: FINAL
# Additional info: Run before 2I.py, Supplementary_S4E.R, and Supplementary_Table_08.py.
# Machine: Margaret

###############################################################################
###############################################################################

"""Analyze infusion-product cell composition by patient, response, sex, and age."""

# %% Command-line and environment path configuration

import argparse
import os
from pathlib import Path
import sys

_SCRIPT_DIR = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
_ARTICLE_DIR = next(
    (candidate for candidate in (_SCRIPT_DIR, *_SCRIPT_DIR.parents) if candidate.name == "Article"),
    _SCRIPT_DIR / "Article" if (_SCRIPT_DIR / "Article").is_dir() else _SCRIPT_DIR,
)
ATLAS_FILENAME = 'Python_scVI_adata_big_V4_state4.h5ad'

# %% Load libraries
from itertools import product

import h5py
import numpy as np
import pandas as pd
import patsy
import statsmodels.api as sm
from scipy.optimize import linprog, minimize
from scipy.special import betaln, digamma, expit, polygamma
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

# %% Define the analysis inputs
LINEAR_FORMULA = 'is_cr * is_female + is_cr * is_older + C(study)'
BETA_BINOMIAL_FORMULA = 'cr * female + cr * older + C(study)'
DESCRIPTIVE_COHORT = 'descriptive_53'
MODEL_COHORT = 'model_52'
NR_EXPLORATORY = 'NR_exploratory'
CD8_MEMORY = 'CD8 memory'
TOL = 1e-10  # Numerical tolerance for estimability and leave-one-out sign comparisons.

SAMPLE, PATIENT, STUDY = 'Product_norm', 'Norm_Patient_Name', 'orig_ident'
SEX, AGE, RESPONSE = 'Sex', 'Age_Range', 'Max_Response'
CELL_TYPE = 'manual_celltype_annotation_high'
STRATA = [SEX, AGE, RESPONSE]
FILTERS = {'Antigen': 'Blood', 'Time_Point_Ranges': 'Infusion_Product',
           'STATUS': 'DISEASE', 'Stimulated': 'NO'}
EXCLUDED_AGES = ['20-40', '<20']

# %% Read only the required fields in obs


def read_obs(path):
    columns = [*FILTERS, *STRATA, SAMPLE, PATIENT, STUDY, CELL_TYPE, 'Age']
    with h5py.File(path, 'r') as atlas:
        fields = atlas['obs']
        return pd.DataFrame({
            column: pd.Categorical.from_codes(
                fields[column]['codes'][:], fields[column]['categories'].asstr()[:],
                ordered=bool(fields[column].attrs['ordered']),
            )
            for column in columns
        })


# %% Build and verify the patient cohorts

def verify_cohort(obs, base, cohort):
    assert not cohort.isna().any().any()
    assert set(cohort[AGE]) == {'40-60', '>60'} and set(cohort[SEX]) == {'F', 'M'}
    fig2i = base.loc[base[RESPONSE].eq('CR') & ~base[AGE].isin(EXCLUDED_AGES)]
    assert fig2i.index.equals(cohort.loc[cohort[RESPONSE].eq('CR')].index)
    for sex in ['F', 'M']:
        for age in ['40-60', '>60']:
            ed4e = obs.loc[(obs[SEX].eq(sex)) & (obs[AGE].eq(age))
                           & obs[RESPONSE].isin(['NR', 'CR'])]
            for col, value in FILTERS.items():
                ed4e = ed4e.loc[ed4e[col].eq(value)]
            assert ed4e.index.equals(cohort.loc[cohort[SEX].eq(sex) & cohort[AGE].eq(age)].index)


def patient_cohort(obs):
    base = obs
    for column, value in FILTERS.items():
        base = base.loc[base[column].eq(value)]
    cells = base.loc[base[RESPONSE].ne('PR')].copy()
    cells[RESPONSE] = pd.Categorical(cells[RESPONSE], categories=['NR', 'CR'], ordered=True)
    # Fig. 2h grouping drops responses outside the NR/CR levels.
    cells = cells.loc[~cells[AGE].isin(EXCLUDED_AGES) & cells[RESPONSE].notna()]
    fields = [PATIENT, *STRATA, STUDY, 'Age']
    ips = (cells.groupby([SAMPLE, *fields], observed=True).size().rename('n_cells').reset_index()
           .set_index(SAMPLE, verify_integrity=True))
    verify_cohort(obs, base, cells)
    by_patient = ips.groupby(PATIENT, observed=True)
    assert by_patient[fields[1:]].nunique().eq(1).all().all(), 'Inconsistent metadata across IPs'
    metadata = by_patient[fields[1:]].first().assign(n_ip=by_patient.size(), n_cells=by_patient.n_cells.sum())
    counts = cells.groupby([PATIENT, CELL_TYPE], observed=True).size().unstack(fill_value=0)
    # Keep atlas category order independently of pandas' observed-group ordering.
    patient_order = obs[PATIENT].cat.categories.rename(PATIENT)
    cell_type_order = obs[CELL_TYPE].cat.categories.rename(CELL_TYPE)
    metadata = metadata.reindex(patient_order[patient_order.isin(metadata.index)])
    counts = counts.reindex(index=metadata.index, columns=cell_type_order[cell_type_order.isin(counts.columns)])
    assert counts.sum(axis=1).eq(metadata.n_cells).all()
    assert (len(ips), len(metadata), len(cells)) == (54, 53, 83791)
    assert metadata.loc[metadata.n_ip.gt(1), 'n_ip'].to_dict() == {'Har_Pat29': 2}
    metadata = metadata.rename(columns={STUDY: 'study', STRATA[0]: 'sex', STRATA[1]: 'age_group',
                                        STRATA[2]: 'response', 'Age': 'age'})
    return metadata, counts


def study_selection(metadata):
    support = metadata.groupby('study', observed=True)[['sex', 'response']].nunique()
    eligible = support.index[support.eq(2).all(axis=1)]
    main = metadata.loc[metadata.study.isin(eligible)].copy()
    main['study'] = main.study.cat.remove_unused_categories()
    excl = metadata.loc[~metadata.index.isin(main.index)]
    assert len(eligible) == 3 and len(excl) == 1
    assert excl[['sex', 'response']].astype(str).iloc[0].tolist() == ['M', 'CR']
    assert pd.crosstab(main.sex, main.response).loc[['F', 'M'], ['CR', 'NR']].to_numpy().tolist() == [[8, 8], [20, 16]]
    assert (len(main), main.n_ip.sum(), main.n_cells.sum()) == (52, 53, 76855)
    return main, excl


# %% Summarize patient counts by stratum

def stratum_counts(frame, cohort):
    factors = {'study': frame.study.unique(), 'sex': ['F', 'M'],
               'age_group': ['40-60', '>60'], 'response': ['CR', 'NR']}
    dimensions = [[], ['study'], ['sex', 'response'], ['age_group', 'response'],
                  ['sex', 'age_group', 'response'], ['study', 'response'], list(factors)]
    for dims in dimensions:
        if dims:
            index = (
                pd.MultiIndex.from_product([factors[d] for d in dims], names=dims)
                if len(dims) > 1 else pd.Index(factors[dims[0]], name=dims[0])
            )
            counts = frame.groupby(dims, observed=True).agg(n_patients=('n_ip', 'size'),
                                                           n_ip=('n_ip', 'sum'), n_cells=('n_cells', 'sum'))
            counts = counts.reindex(index, fill_value=0).reset_index()
        else:
            counts = pd.DataFrame([{'n_patients': len(frame), 'n_ip': frame.n_ip.sum(),
                                    'n_cells': frame.n_cells.sum()}])
        yield counts.assign(cohort=cohort, grouping='+'.join(dims) or 'total')


# %% Fit linear contrasts with HC3 standard errors

def model_contrasts(design, frame):
    basis = pd.DataFrame(np.eye(design.shape[1]), index=design.columns, columns=design.columns)
    cr, female = basis.loc['is_cr'], basis.loc['is_female']
    sex_int = basis.loc['is_cr:is_female']
    age_int = basis.loc['is_cr:is_older']
    yield 'Fig2i', 'Women - men within CR', female + sex_int, (frame.response.eq('CR') & frame.sex.eq('F'),
                                                           frame.response.eq('CR') & frame.sex.eq('M'))
    for sex, age in product(['F', 'M'], ['40-60', '>60']):
        in_stratum = frame.sex.eq(sex) & frame.age_group.eq(age)
        v = cr + (sex_int if sex == 'F' else 0) + (age_int if age == '>60' else 0)
        yield 'ED4e', f'CR - NR | {sex} | {age}', v, (in_stratum & frame.response.eq('CR'),
                                                      in_stratum & frame.response.eq('NR'))
    yield 'interactions', '(CR - NR) women - men', sex_int, None
    yield 'interactions', '(CR - NR) >60 - 40-60', age_int, None
    in_nr = frame.response.eq('NR')
    yield NR_EXPLORATORY, 'Women - men within NR', female, (
        in_nr & frame.sex.eq('F'), in_nr & frame.sex.eq('M')
    )


def descriptions(frame, counts, proportions, groups):
    a, b = groups
    shared = set(frame.loc[a, 'study']) & set(frame.loc[b, 'study'])
    return {'n_A': a.sum(), 'n_B': b.sum(),
            'n_A_with_cell_type': counts[a].gt(0).sum(), 'n_B_with_cell_type': counts[b].gt(0).sum(),
            'shared_studies': '|'.join(sorted(shared)),
            'pooled_cell_difference_pp': 100 * (counts[a].sum() / frame.loc[a, 'n_cells'].sum()
                                       - counts[b].sum() / frame.loc[b, 'n_cells'].sum()),
            'unadjusted_patient_difference_pp': proportions[a].mean() - proportions[b].mean()}


def linear_contrasts(frame, counts):
    indicators = frame.assign(is_cr=frame.response.eq('CR').astype(int),
                              is_female=frame.sex.eq('F').astype(int),
                              is_older=frame.age_group.eq('>60').astype(int))
    design = patsy.dmatrix(LINEAR_FORMULA, indicators, return_type='dataframe', NA_action='raise')
    x = design.to_numpy()
    inverse = np.linalg.pinv(x)
    rowspace = inverse @ x
    rank = np.linalg.matrix_rank(x)
    leverage = np.einsum('ij,ji->i', x, inverse)
    print(f'Linear model: n={len(frame)}, columns={x.shape[1]}, rank={rank}, residual df={len(frame)-rank}, '
          f'condition number={np.linalg.cond(x):.4f}, maximum leverage={leverage.max():.4f}')
    specs = list(model_contrasts(design, frame))
    for _, label, _, comparison in specs:
        if comparison is not None:
            a, b = comparison
            shared = sorted(set(frame.loc[a, 'study']) & set(frame.loc[b, 'study']))
            print(f'{label}: n A/B={a.sum()}/{b.sum()}, studies with both groups={", ".join(shared)}')

    records = []
    for cell_type in counts.columns:
        n_type = counts[cell_type]
        y = n_type.div(frame.n_cells).mul(100)
        fit = sm.OLS(y, design).fit(cov_type='HC3', use_t=True)
        for family, label, vector, groups in specs:
            if family == NR_EXPLORATORY and cell_type != CD8_MEMORY:
                continue
            v = vector.to_numpy()
            row = {'cell_type': cell_type, 'family': family, 'contrast': label,
                   'n_model': len(frame), 'residual_df': fit.df_resid,
                   'n_with_cell_type': n_type.gt(0).sum(), 'status': 'Estimable'}
            if groups is not None:
                row.update(descriptions(frame, n_type, y, groups))
            if not np.allclose(v, v @ rowspace, rtol=0, atol=TOL):
                row['status'] = 'Not estimable with this design'
            else:
                estimate = float(v @ fit.params)
                row['estimate_pp'] = estimate
                if y.nunique() == 1:
                    row['status'] = 'No between-patient variation'
                else:
                    variance = float(v @ fit.cov_params() @ v)
                    if np.isfinite(variance) and variance > 0:
                        test = fit.t_test(v)
                        lo, hi = test.conf_int(alpha=0.05)[0]
                        row.update(se_HC3_pp=np.sqrt(variance), ci95_lower_pp=lo, ci95_upper_pp=hi,
                                   p_two_sided=float(test.pvalue.item()))
                    else:
                        row['status'] = 'HC3 variance zero or undefined'
                # For a full-rank design, check whether a single patient can change the sign.
                if rank == x.shape[1] and np.all(leverage < 1 - TOL):
                    loo = estimate - (v @ inverse) * fit.resid.to_numpy() / (1 - leverage)
                    row.update(leave_one_out_min_pp=loo.min(), leave_one_out_max_pp=loo.max(),
                               leave_one_out_sign_change=bool(np.any(loo * np.sign(estimate) < -TOL)))
            records.append(row)

    results = pd.DataFrame(records)
    results['q_BH'] = np.nan
    results['n_BH_tests'] = pd.Series(pd.NA, index=results.index, dtype='Int64')
    for family in ['Fig2i', 'interactions']:
        in_family = results.family.eq(family)
        valid = in_family & results.p_two_sided.notna()
        n = valid.sum()
        if n:
            results.loc[valid, 'q_BH'] = multipletests(results.loc[valid, 'p_two_sided'], method='fdr_bh')[1]
        results.loc[in_family, 'n_BH_tests'] = n
        print(f'Benjamini-Hochberg {family}: {n} tests')
    return results


# %% Fit beta-binomial models and estimate contrasts

def negative_loglik(theta, x, y, n, information=False):
    eta = x @ theta[:-1]
    p, q = expit(eta), expit(-eta)
    kappa = np.exp(theta[-1])
    a, b = kappa * p, kappa * q
    common = digamma(kappa) - digamma(n + kappa)
    da = digamma(y + a) - digamma(a) + common
    db = digamma(n - y + b) - digamma(b) + common
    dp = kappa * p * q
    gradient = -np.r_[x.T @ (dp * (da - db)), np.sum(a * da + b * db)]
    loglik = np.sum(betaln(y + a, n - y + b) - betaln(a, b))
    if not information:
        return -loglik, gradient
    ha = polygamma(1, y + a) - polygamma(1, a)
    hb = polygamma(1, n - y + b) - polygamma(1, b)
    hk = polygamma(1, kappa) - polygamma(1, n + kappa)
    he = dp**2 * (ha + hb) + dp * (q - p) * (da - db)
    hl = x.T @ (dp * (a * ha - b * hb + da - db))
    hll = np.sum(a**2 * ha + b**2 * hb + kappa**2 * hk + a * da + b * db)
    h = -np.block([[x.T @ (he[:, None] * x), hl[:, None]], [hl[None, :], np.array([[hll]])]])
    return h


def is_separated(x, y, n):
    # Interior counts require no change in the linear predictor in a separation direction.
    # A pure row can move only toward its observed endpoint.
    pure = (y == 0) | (y == n)
    signed = x[pure] * np.where(y[pure] == 0, -1., 1.)[:, None]
    result = linprog(
        -signed.sum(axis=0),
        A_ub=-signed,
        b_ub=np.zeros(len(signed)),
        A_eq=x[~pure],
        b_eq=np.zeros((~pure).sum()),
        bounds=[(-1., 1.)] * x.shape[1],
        method='highs',
    )
    if not result.success:
        raise RuntimeError(result.message)
    return -result.fun > 1e-8


def fit_beta_binomial(x, y, n):
    if is_separated(x, y, n):
        return {'status': 'Not estimable: separation'}, None
    mean = y.sum() / n.sum()
    start = np.r_[np.log(mean / (1 - mean)), np.zeros(x.shape[1] - 1)]
    bounds = [(-25, 25)] * x.shape[1] + [(-12, 14)]
    fits = [
        minimize(
            negative_loglik, np.r_[start, log_kappa], args=(x, y, n),
            jac=True, method='L-BFGS-B', bounds=bounds,
            options={'ftol': 1e-13, 'gtol': 1e-7, 'maxiter': 4000},
        )
        for log_kappa in [0., 3., 7.]
    ]
    best = min(fits, key=lambda fit: fit.fun)
    converged = [fit for fit in fits if fit.success and fit.fun - best.fun < 1e-8]
    if converged:
        best = min(converged, key=lambda fit: fit.fun)
    theta = best.x
    h = negative_loglik(theta, x, y, n, information=True)
    eigen = np.linalg.eigvalsh(h)
    gradient = np.max(np.abs(best.jac))
    boundary = any(abs(t - lo) < 1e-5 or abs(t - hi) < 1e-5 for t, (lo, hi) in zip(theta, bounds))
    info = {
        'status': 'Estimable',
        'optimizer_converged': best.success,
        'optimizer_message': best.message,
        'max_abs_gradient': gradient,
        'min_hessian_eigenvalue': eigen[0],
        'hessian_condition_number': np.linalg.cond(h),
        'rho': expit(-theta[-1]),
        'parameter_at_bound': boundary,
        'max_loglik_difference_across_starts': max(f.fun for f in fits) - min(f.fun for f in fits),
    }
    if not best.success or gradient > 1e-3 or eigen[0] <= 1e-8 or boundary:
        info['status'] = 'Fit at a boundary or unstable'
        return info, None
    return info, (theta[:-1], np.linalg.inv(h)[:-1, :-1])


def beta_binomial_specs(design, frame):
    coef = pd.DataFrame(np.eye(design.shape[1]), index=design.columns, columns=design.columns)

    def prediction_design(**levels):
        return np.asarray(patsy.build_design_matrices([design.design_info], frame.assign(**levels))[0])

    yield (
        'Fig2i', 'Women - men within CR', coef.loc['female'] + coef.loc['cr:female'],
        [prediction_design(cr=1, female=1), -prediction_design(cr=1, female=0)],
    )
    yield (
        'interactions', '(CR - NR) women - men', coef.loc['cr:female'],
        [prediction_design(cr=1, female=1), -prediction_design(cr=0, female=1),
         -prediction_design(cr=1, female=0), prediction_design(cr=0, female=0)],
    )
    yield (
        'interactions', '(CR - NR) >60 - 40-60', coef.loc['cr:older'],
        [prediction_design(cr=1, older=1), -prediction_design(cr=0, older=1),
         -prediction_design(cr=1, older=0), prediction_design(cr=0, older=0)],
    )
    yield (
        NR_EXPLORATORY, 'Women - men within NR', coef.loc['female'],
        [prediction_design(cr=0, female=1), -prediction_design(cr=0, female=0)],
    )


def summarize_beta_binomial_contrast(beta, cov, v, terms):
    delta = v @ beta
    se = np.sqrt(v @ cov @ v)
    ci = delta + np.array([-1, 1]) * norm.ppf(.975) * se
    pp, slope = 0., np.zeros_like(beta)
    # A negative design row encodes subtraction. The intercept identifies its sign.
    for design in terms:
        sign = design[0, 0]
        unsigned = design * sign
        prob = expit(unsigned @ beta)
        pp += sign * prob.mean() * 100
        slope += sign * (unsigned * (prob * (1 - prob))[:, None]).mean(axis=0) * 100
    ci_pp = pp + np.array([-1, 1]) * norm.ppf(.975) * np.sqrt(slope @ cov @ slope)
    return {
        'estimate_logit': delta,
        'se_logit': se,
        'ci95_lower_logit': ci[0],
        'ci95_upper_logit': ci[1],
        'odds_ratio_or_ratio_of_ors': np.exp(delta),
        'p_two_sided': 2 * norm.sf(abs(delta / se)),
        'predicted_difference_pp': pp,
        'predicted_ci95_lower_pp': ci_pp[0],
        'predicted_ci95_upper_pp': ci_pp[1],
    }


def beta_binomial_contrasts(patients, counts, linear):
    frame = patients.assign(
        cr=patients.response.eq('CR').astype(int),
        female=patients.sex.eq('F').astype(int),
        older=patients.age_group.eq('>60').astype(int),
    )
    design = patsy.dmatrix(BETA_BINOMIAL_FORMULA, frame, return_type='dataframe', NA_action='raise')
    x = design.to_numpy()
    n = patients.n_cells.to_numpy()
    assert np.linalg.matrix_rank(x) == x.shape[1] == 8
    specs = list(beta_binomial_specs(design, frame))
    diagnostics, results = [], []
    for cell_type in counts.columns:
        y = counts[cell_type].to_numpy()
        fit, parameters = fit_beta_binomial(x, y, n)
        diagnostics.append({'cell_type': cell_type, 'n_patients': len(y), 'n_with_cell_type': sum(y > 0), **fit})
        for family, label, v, terms in specs:
            if family == NR_EXPLORATORY and cell_type != CD8_MEMORY:
                continue
            row = {'cell_type': cell_type, 'family': family, 'contrast': label, 'status': fit['status']}
            if parameters is not None:
                row.update(summarize_beta_binomial_contrast(*parameters, v.to_numpy(), terms))
            results.append(row)
    results = pd.DataFrame(results)
    results['q_BH'] = np.nan
    bh_results = results.loc[results.family.isin(['Fig2i', 'interactions'])]
    for _, batch in bh_results.groupby('family'):
        valid = batch.p_two_sided.dropna()
        results.loc[batch.index, 'n_BH_tests'] = len(valid)
        if len(valid):
            results.loc[valid.index, 'q_BH'] = multipletests(valid, method='fdr_bh')[1]
    ref = linear[['cell_type', 'family', 'contrast', 'estimate_pp', 'ci95_lower_pp', 'ci95_upper_pp', 'q_BH']]
    ref = ref.rename(columns={column: f'linear_{column}' for column in ref.columns[3:]})
    results = results.merge(ref, on=['cell_type', 'family', 'contrast'], validate='one_to_one')
    assert len(results) == 34
    return results, pd.DataFrame(diagnostics)


# %% Command-line entry point

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--project-dir',
        type=Path,
        default=os.environ.get('CART_ATLAS_PROJECT_DIR', str(_ARTICLE_DIR)),
        help='Root containing the atlas inputs and composition results.',
    )
    parser.add_argument(
        '--atlas',
        type=Path,
        default=os.environ.get('CART_ATLAS_H5AD'),
        help='Atlas H5AD (default: Input or Resultados/Joined_datasets/Raw_Atlas).',
    )
    if "__file__" in globals() and "ipykernel" not in sys.modules and not hasattr(sys, "ps1"):
        args = parser.parse_args()
    else:
        args, _ = parser.parse_known_args()

    project_dir = args.project_dir.expanduser().resolve()
    if not project_dir.is_dir():
        raise FileNotFoundError(
            f'Project directory does not exist: {project_dir}. '
            'Set --project-dir or CART_ATLAS_PROJECT_DIR.'
        )

    # Read the atlas metadata.
    atlas_paths = (
        project_dir / 'Input' / ATLAS_FILENAME,
        project_dir / 'Resultados' / 'Joined_datasets' / 'Raw_Atlas' / ATLAS_FILENAME,
    )
    if args.atlas:
        atlas_paths = (args.atlas.expanduser(),)
    atlas = next((path for path in atlas_paths if path.is_file()), None)
    if atlas is None:
        raise FileNotFoundError(f'Atlas H5AD not found. Checked: {", ".join(map(str, atlas_paths))}')
    obs = read_obs(atlas)

    # Prepare the descriptive and model cohorts.
    patients, counts = patient_cohort(obs)
    assert len(counts.columns) == 11
    model_cohort, excluded = study_selection(patients)
    model_counts = counts.loc[model_cohort.index]
    print(f'Atlas: {atlas}')
    print(f'Descriptive cohort: {len(patients)} patients, {patients.n_ip.sum()} IPs, {patients.n_cells.sum()} cells')
    print(
        f'Model cohort: {len(model_cohort)} patients, '
        f'{model_cohort.n_ip.sum()} IPs, {model_cohort.n_cells.sum()} cells'
    )
    print('Study excluded from the models:', excluded.study.iloc[0])

    patient_counts = patients.assign(included_in_model=patients.index.isin(model_cohort.index)).join(counts)
    strata = pd.concat(
        [*stratum_counts(patients, DESCRIPTIVE_COHORT), *stratum_counts(model_cohort, MODEL_COHORT)],
        ignore_index=True,
    )
    strata = strata.reindex(columns=[
        'cohort', 'grouping', 'study', 'sex', 'age_group', 'response', 'n_patients', 'n_ip', 'n_cells',
    ])

    # Fit the models, using the original factor encoding for the beta-binomial model.
    linear = linear_contrasts(model_cohort, model_counts)
    assert len(linear) == 78
    model_metadata = model_cohort.astype(
        {column: object for column in ('study', 'sex', 'age_group', 'response')}
    )
    beta, diagnostics = beta_binomial_contrasts(model_metadata, model_counts, linear)

    # Export counts, contrasts, and diagnostics.
    data_dir = project_dir / 'Resultados_Figuras' / 'Data'
    data_dir.mkdir(parents=True, exist_ok=True)
    patient_counts.to_csv(data_dir / 'IP_Composition_Patient_Counts.csv', index_label='patient_id')
    strata.to_csv(data_dir / 'IP_Composition_Stratum_Counts.csv', index=False)
    model_outputs = {
        'IP_Composition_Linear_Contrasts.csv': linear,
        'IP_Composition_Beta_Binomial_Contrasts.csv': beta,
        'IP_Composition_Beta_Binomial_Diagnostics.csv': diagnostics,
    }
    for filename, results in model_outputs.items():
        results.to_csv(data_dir / filename, index=False, float_format='%.10g')


if __name__ == '__main__':
    main()

# %% End of script
