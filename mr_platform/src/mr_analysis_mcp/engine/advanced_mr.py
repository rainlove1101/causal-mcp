"""Advanced MR analysis methods: MVMR, coloc, bidirectional, Phe-MR, drug-target."""

import numpy as np
from scipy import stats
from typing import List, Dict, Optional, Any
import logging

from mr_analysis_mcp.engine.coloc import ColocResult
from mr_analysis_mcp.engine.mr_methods import (
    MRInput, MRAnalysisResult, run_mr_analysis,
    calculate_f_statistics, steiger_directionality_test,
)

logger = logging.getLogger(__name__)


# ============================================================
# 3.1 Multivariable MR (MVMR)
# ============================================================

def multivariable_mr(
    exposures: List[MRInput],  # one MRInput per exposure
    instruments: List[np.ndarray],  # one array of RSIDs per exposure
) -> Dict[str, Any]:
    """Multivariable Mendelian Randomization using IVW framework.

    In MVMR, the causal effect of each exposure is estimated simultaneously
    by regressing the outcome effects on all exposure effects jointly.

    β_outcome = β₁·β_exposure₁ + β₂·β_exposure₂ + ... + ε

    References:
    - Burgess & Thompson (2015) Genetic Epidemiology
    - Sanderson et al. (2019) Nature Communications
    """
    n_exp = len(exposures)
    if n_exp < 2:
        raise ValueError("Need at least 2 exposures for MVMR")

    # Align instruments across exposures (use intersection)
    common_snps = set(exposures[0].snp_ids)
    for exp in exposures[1:]:
        common_snps &= set(exp.snp_ids)

    if len(common_snps) < n_exp + 1:
        return {"error": f"Too few common instruments: {len(common_snps)} (need ≥{n_exp + 1})"}
    common_snps = sorted(common_snps)

    # Build aligned arrays
    aligned_indices = []
    for exp in exposures:
        idx_map = {snp: i for i, snp in enumerate(exp.snp_ids)}
        aligned_indices.append([idx_map[snp] for snp in common_snps])

    # Design matrix: [n_instruments × n_exposures]
    X = np.column_stack([
        exposures[j].beta_exposure[aligned_indices[j]]
        for j in range(n_exp)
    ])

    # Outcome
    y = exposures[0].beta_outcome[aligned_indices[0]]  # all should have same outcome
    y_se = exposures[0].se_outcome[aligned_indices[0]]
    for j in range(1,n_exp):
        if not (np.allclose(exposures[j].beta_outcome[aligned_indices[j]],y,rtol=1e-12,atol=1e-15)
                and np.allclose(exposures[j].se_outcome[aligned_indices[j]],y_se,rtol=1e-12,atol=1e-15)):
            return {"error":"MVMR requires one allele-aligned outcome vector; harmonize every exposure to the same outcome allele convention"}

    n_inst = X.shape[0]

    # Inverse-variance weights (from outcome precision)
    W = np.diag(1.0 / (y_se ** 2))

    # Weighted least squares: β̂ = (XᵀWX)⁻¹ XᵀWy
    try:
        XtWX = X.T @ W @ X
        XtWy = X.T @ W @ y

        # Condition number check
        cond = np.linalg.cond(XtWX)
        if cond > 1e10 or np.isnan(cond):
            return {"error": f"Design matrix ill-conditioned (κ={cond:.1e})", "condition_number": float(cond)}

        beta = np.linalg.solve(XtWX, XtWy)
        cov_beta = np.linalg.inv(XtWX)
        se = np.sqrt(np.diag(cov_beta))
    except np.linalg.LinAlgError as e:
        return {"error": f"Matrix inversion failed: {e}"}

    # Exposure-on-exposure R² is not a Sanderson conditional strength test.
    # The required covariance/strength model is not implemented here.
    cond_f_stats = [None] * n_exp

    results = []
    for j in range(n_exp):
        z = beta[j] / se[j] if se[j] > 0 else 0
        pval = 2 * stats.norm.sf(abs(z))
        results.append({
            "exposure_index": j,
            "beta": float(beta[j]),
            "se": float(se[j]),
            "pval": float(pval),
            "ci_lower": float(beta[j] - stats.norm.ppf(.975) * se[j]),
            "ci_upper": float(beta[j] + stats.norm.ppf(.975) * se[j]),
            "conditional_f_stat": cond_f_stats[j] if j < len(cond_f_stats) else None,
        })

    return {
        "n_instruments": n_inst,
        "n_exposures": n_exp,
        "results": results,
        "condition_number": float(cond),
        "conditional_f_stats": cond_f_stats,
        "conditional_strength_status":"unavailable; an appropriate exposure-association covariance/conditional-strength model is not implemented",
        "inference_scope":"Fixed first-order IVW with independent instrument errors and no exposure-estimation-error correction; not weak-instrument robust",
        "snps_used": list(common_snps),
    }


# ============================================================
# 3.3 Bidirectional MR
# ============================================================

def bidirectional_mr(
    data_forward: MRInput,  # trait_A → trait_B
    data_reverse: MRInput,  # trait_B → trait_A
    methods: List[str] = None,
    sample_size_a: int = None,
    sample_size_b: int = None,
) -> Dict[str, Any]:
    """Bidirectional Mendelian Randomization.

    Estimates causal effects in both directions and uses Steiger
    directionality test to assess which direction is more likely.

    Returns:
        forward: MR analysis of A→B
        reverse: MR analysis of B→A
        steiger tests for both directions
        conclusion about likely causal direction
    """
    if methods is None:
        methods = ["ivw", "mr_egger", "weighted_median"]

    # Forward MR: A → B
    forward = run_mr_analysis(data_forward, methods=methods)

    # Reverse MR: B → A
    reverse = run_mr_analysis(data_reverse, methods=methods)

    # Steiger tests
    steiger_fwd = None
    steiger_rev = None
    if sample_size_a and sample_size_b:
        try:
            steiger_fwd = steiger_directionality_test(
                data_forward.beta_exposure, data_forward.se_exposure,
                data_forward.beta_outcome, data_forward.se_outcome,
                sample_size_a, sample_size_b,
            )
        except Exception as e:
            logger.warning(f"Steiger forward failed: {e}")

        try:
            steiger_rev = steiger_directionality_test(
                data_reverse.beta_exposure, data_reverse.se_exposure,
                data_reverse.beta_outcome, data_reverse.se_outcome,
                sample_size_b, sample_size_a,
            )
        except Exception as e:
            logger.warning(f"Steiger reverse failed: {e}")

    # Synthesize conclusion
    conclusion = synthesize_bidirectional_conclusion(forward, reverse, steiger_fwd, steiger_rev)

    return {
        "forward": _serialize_analysis(forward),
        "reverse": _serialize_analysis(reverse),
        "steiger_forward": steiger_fwd,
        "steiger_reverse": steiger_rev,
        "conclusion": conclusion,
    }


def synthesize_bidirectional_conclusion(
    forward: MRAnalysisResult,
    reverse: MRAnalysisResult,
    steiger_fwd: Optional[Dict],
    steiger_rev: Optional[Dict],
) -> Dict[str, Any]:
    """Synthesize bidirectional MR results into a directional conclusion."""
    fwd_primary = forward.primary_result
    rev_primary = reverse.primary_result

    # Evidence for each direction
    fwd_significant = fwd_primary is not None and not np.isnan(fwd_primary.pval) and fwd_primary.pval < 0.05
    rev_significant = rev_primary is not None and not np.isnan(rev_primary.pval) and rev_primary.pval < 0.05

    # Steiger evidence
    steiger_fwd_correct = steiger_fwd.get("correct_direction", None) if steiger_fwd else None
    steiger_rev_correct = steiger_rev.get("correct_direction", None) if steiger_rev else None

    if fwd_significant and not rev_significant:
        if steiger_fwd_correct is not False:
            direction = "A_causes_B"
            strength = "strong" if steiger_fwd_correct else "moderate"
        else:
            direction = "ambiguous"
            strength = "weak"
    elif rev_significant and not fwd_significant:
        if steiger_rev_correct is not False:
            direction = "B_causes_A"
            strength = "strong" if steiger_rev_correct else "moderate"
        else:
            direction = "ambiguous"
            strength = "weak"
    elif fwd_significant and rev_significant:
        direction = "bidirectional"
        strength = "strong"
    else:
        direction = "no_clear_direction"
        strength = "weak"

    fwd_beta = fwd_primary.beta if fwd_primary else None
    rev_beta = rev_primary.beta if rev_primary else None

    labels={'A_causes_B':'nominal_association_A_to_B','B_causes_A':'nominal_association_B_to_A',
            'bidirectional':'nominal_association_both_directions','ambiguous':'inconclusive','no_clear_direction':'no_clear_nominal_association'}
    return {
        "direction": labels[direction],
        "strength": "not_assessed",
        "causal_direction_identified":False,
        "interpretation_scope":"Nominal association summary conditional on valid direction-specific instruments; significance and Steiger tests do not establish causal direction or exclude pleiotropy/weak-instrument bias",
        "forward_pval": float(fwd_primary.pval) if fwd_primary and not np.isnan(fwd_primary.pval) else None,
        "reverse_pval": float(rev_primary.pval) if rev_primary and not np.isnan(rev_primary.pval) else None,
        "forward_beta": float(fwd_beta) if fwd_beta is not None and not np.isnan(fwd_beta) else None,
        "reverse_beta": float(rev_beta) if rev_beta is not None and not np.isnan(rev_beta) else None,
    }


# ============================================================
# 3.4 Phe-MR (Phenome-wide MR scan)
# ============================================================

# Disease category mapping for organization
DISEASE_CATEGORIES = {
    "Cardiovascular": ["coronary", "heart", "atrial", "stroke", "blood pressure", "hypertension", "myocardial", "cardiovascular"],
    "Metabolic": ["diabetes", "glucose", "insulin", "obesity", "bmi", "metabolic", "lipid", "cholesterol", "triglyceride"],
    "Neurological": ["alzheimer", "parkinson", "cognitive", "dementia", "brain", "neurological"],
    "Psychiatric": ["depression", "anxiety", "schizophrenia", "bipolar", "psychiatric", "mood"],
    "Autoimmune": ["rheumatoid", "arthritis", "lupus", "inflammatory", "crohn", "colitis", "autoimmune", "immune"],
    "Respiratory": ["asthma", "copd", "lung", "respiratory", "pulmonary"],
    "Cancer": ["cancer", "carcinoma", "tumor", "neoplasm", "melanoma", "leukemia", "lymphoma"],
    "Renal": ["kidney", "renal", "nephropathy", "ckd"],
    "Liver": ["liver", "hepatic", "cirrhosis", "nafld"],
    "Bone": ["osteoporosis", "bone", "fracture", "bmd"],
    "Other": [],
}


def classify_outcome_category(trait_name: str) -> str:
    """Classify a trait into a disease category."""
    tl = trait_name.lower()
    for category, keywords in DISEASE_CATEGORIES.items():
        if category == "Other":
            continue
        for kw in keywords:
            if kw in tl:
                return category
    return "Other"


def phenome_wide_mr(
    exposure_data: Optional[MRInput],
    outcomes: List[Dict[str, Any]],  # [{trait, category, data: MRInput}]
    methods: List[str] = None,
    fdr_method: str = "bh",
) -> Dict[str, Any]:
    """Phenome-wide MR scan: single exposure × multiple outcomes.

    Args:
        exposure_data: Legacy argument; each outcome entry now supplies its own complete harmonized pair.
        outcomes: List of outcome entries, each with trait name and MR input
        methods: MR methods to run (default: IVW)
        fdr_method: FDR correction method ("bh" or "bonferroni")

    Returns:
        Per-outcome MR results with FDR-adjusted p-values, grouped by category.
    """
    if methods is None:
        methods = ["ivw"]
    if fdr_method not in {"bh","bonferroni"}:
        raise ValueError("Unknown FDR method")

    scan_results = []
    for out in outcomes:
        try:
            if out.get("error"):
                raise ValueError(out['error'])
            out_data = out["data"]
            # Each entry is already a complete harmonized exposure/outcome pair.
            # Equal array lengths do not establish common SNP identity.
            analysis = run_mr_analysis(out_data, methods=methods)
            primary = analysis.primary_result

            category = out.get("category") or classify_outcome_category(out.get("trait", ""))

            scan_results.append({
                "trait": out.get("trait", "Unknown"),
                "trait_id": out.get("id", ""),
                "category": category,
                "n_instruments": len(out_data.beta_exposure),
                "snps_used": list(out_data.snp_ids),
                "input_evidence":out_data.input_evidence,
                "n_outcome": out_data.sample_size_outcome or 0,
                "beta": float(primary.beta) if primary and not np.isnan(primary.beta) else None,
                "se": float(primary.se) if primary and not np.isnan(primary.se) else None,
                "pval": float(primary.pval) if primary and not np.isnan(primary.pval) else None,
                "method": primary.method if primary else None,
            })
        except Exception as e:
            logger.warning(f"Phe-MR failed for {out.get('trait', '?')}: {e}")
            scan_results.append({
                "trait": out.get("trait", "Unknown"),
                "trait_id": out.get("id", ""),
                "category": classify_outcome_category(out.get("trait", "")),
                "n_instruments": 0, "n_outcome": 0,
                "beta": None, "se": None, "pval": None,
                "method": None, "error": str(e),
            })

    # FDR correction
    pvals = np.array([r["pval"] for r in scan_results if r["pval"] is not None])

    if len(pvals) > 0 and fdr_method == "bh":
        # Benjamini-Hochberg
        n = len(pvals)
        sorted_indices = np.argsort(pvals)
        sorted_pvals = pvals[sorted_indices]
        bh_values = np.minimum(1, sorted_pvals * n / (np.arange(n) + 1))
        # Ensure monotonicity
        for i in range(n - 1, 0, -1):
            bh_values[i - 1] = min(bh_values[i - 1], bh_values[i])

        fdr_map = {}
        for i, idx in enumerate(sorted_indices):
            fdr_map[idx] = float(bh_values[i])

        pval_idx = 0
        for r in scan_results:
            if r["pval"] is not None:
                r["fdr_adjusted_pval"] = fdr_map.get(pval_idx)
                pval_idx += 1
            else:
                r["fdr_adjusted_pval"] = None
    elif len(pvals) > 0 and fdr_method == "bonferroni":
        pval_idx = 0
        for r in scan_results:
            if r["pval"] is not None:
                r["fdr_adjusted_pval"] = min(1.0, r["pval"] * len(pvals))
                pval_idx += 1
            else:
                r["fdr_adjusted_pval"] = None

    # Group by category
    categories: Dict[str, List] = {}
    for r in scan_results:
        cat = r["category"]
        if cat not in categories:
            categories[cat] = []
        categories[cat].append(r)

    n_significant = sum(1 for r in scan_results if r.get("fdr_adjusted_pval") is not None and r["fdr_adjusted_pval"] < 0.05)

    output = {
        "n_outcomes": len(scan_results),
        "n_successful":int(len(pvals)), "n_failed":len(scan_results)-int(len(pvals)),
        "correction_denominator":int(len(pvals)),
        "n_significant_fdr": n_significant,
        "fdr_method": fdr_method,
        "results": scan_results,
        "by_category": {k: {
            "n_total": len(v),
            "n_significant": sum(1 for r in v if r.get("fdr_adjusted_pval") is not None and r["fdr_adjusted_pval"] < 0.05),
            "results": v,
        } for k, v in categories.items()},
    }
    if not len(pvals):output['error']='No valid phenome-wide MR outcome estimate'
    return output


# ============================================================
# 3.5 Drug-target MR
# ============================================================

# Curated druggable genome genes (Finan et al. 2017, extended)
DRUGGABLE_GENES = {
    # Tier 1: Approved drug targets
    "PCSK9": {"mechanism": "inhibitor", "drugs": ["alirocumab", "evolocumab"], "indication": "Hypercholesterolemia"},
    "HMGCR": {"mechanism": "inhibitor", "drugs": ["atorvastatin", "rosuvastatin"], "indication": "Hypercholesterolemia"},
    "ACE": {"mechanism": "inhibitor", "drugs": ["lisinopril", "enalapril"], "indication": "Hypertension"},
    "AGTR1": {"mechanism": "antagonist", "drugs": ["losartan", "valsartan"], "indication": "Hypertension"},
    "SLC5A2": {"mechanism": "inhibitor", "drugs": ["dapagliflozin", "empagliflozin"], "indication": "Type 2 diabetes"},
    "DPP4": {"mechanism": "inhibitor", "drugs": ["sitagliptin"], "indication": "Type 2 diabetes"},
    "PPARG": {"mechanism": "agonist", "drugs": ["pioglitazone"], "indication": "Type 2 diabetes"},
    "TNF": {"mechanism": "inhibitor", "drugs": ["adalimumab", "infliximab"], "indication": "Rheumatoid arthritis"},
    "IL6R": {"mechanism": "antagonist", "drugs": ["tocilizumab"], "indication": "Rheumatoid arthritis"},
    "IL17A": {"mechanism": "inhibitor", "drugs": ["secukinumab"], "indication": "Psoriasis"},
    "JAK1": {"mechanism": "inhibitor", "drugs": ["upadacitinib"], "indication": "Rheumatoid arthritis"},
    "JAK2": {"mechanism": "inhibitor", "drugs": ["ruxolitinib"], "indication": "Myelofibrosis"},
    "BTK": {"mechanism": "inhibitor", "drugs": ["ibrutinib"], "indication": "B-cell malignancies"},
    "EGFR": {"mechanism": "inhibitor", "drugs": ["erlotinib", "gefitinib"], "indication": "Non-small cell lung cancer"},
    "VEGFA": {"mechanism": "inhibitor", "drugs": ["bevacizumab"], "indication": "Various cancers"},
    "SERPINA1": {"mechanism": "replacement", "drugs": ["alpha-1 antitrypsin"], "indication": "AAT deficiency"},
    "F2": {"mechanism": "inhibitor", "drugs": ["dabigatran"], "indication": "Thrombosis"},
    "F10": {"mechanism": "inhibitor", "drugs": ["rivaroxaban", "apixaban"], "indication": "Thrombosis"},
    "NTRK3": {"mechanism": "inhibitor", "drugs": ["larotrectinib"], "indication": "NTRK-fusion cancers"},
    "CDK4": {"mechanism": "inhibitor", "drugs": ["palbociclib"], "indication": "Breast cancer"},
    # Tier 2: Clinical trial targets
    "ANGPTL3": {"mechanism": "inhibitor", "drugs": ["evinacumab"], "indication": "Hypercholesterolemia"},
    "APOC3": {"mechanism": "inhibitor", "drugs": ["volanesorsen"], "indication": "Hypertriglyceridemia"},
    "CETP": {"mechanism": "inhibitor", "drugs": ["obicetrapib"], "indication": "CVD risk reduction"},
    "PCSK9_INCLISIRAN": {"mechanism": "gene_silencing", "drugs": ["inclisiran"], "indication": "Hypercholesterolemia"},
    "TTR": {"mechanism": "stabilizer", "drugs": ["tafamidis"], "indication": "Transthyretin amyloidosis"},
    "CFTR": {"mechanism": "potentiator", "drugs": ["ivacaftor"], "indication": "Cystic fibrosis"},
    "BCL2": {"mechanism": "inhibitor", "drugs": ["venetoclax"], "indication": "CLL"},
    "HDAC": {"mechanism": "inhibitor", "drugs": ["vorinostat"], "indication": "Cutaneous T-cell lymphoma"},
}


def drug_target_mr_analysis(
    protein_qtl_data: MRInput,
    disease_gwas_data: MRInput,
    gene_name: str,
    methods: List[str] = None,
    druggable_genome_filter: bool = True,
    coloc_result: Optional[ColocResult] = None,
    phe_mr_safety: Optional[Dict[str, Any]] = None,
    cross_ancestry_consistent: Optional[bool] = None,
) -> Dict[str, Any]:
    """Drug target MR analysis pipeline.

    1. Cis-MR: protein → disease
    2. Check druggable genome status
    3. Known drug lookup
    4. Target prioritization score (C2 100-point scheme)

    The prioritization score is a weighted composite (plan_v3 §C2):
      MR evidence          0–25
      Multi-method consist 0–15
      Colocalization PP.H4 0–20
      IV strength (F-stat) 0–10
      Cross-ancestry       0–10
      Phe-MR safety        0–10
      Druggability         0–10
                     Total 100
    """
    if methods is None:
        methods = ["ivw", "mr_egger", "weighted_median"]

    gene_upper = gene_name.upper()

    # Step 1: Check druggable status
    druggable_info = DRUGGABLE_GENES.get(gene_upper)
    if druggable_genome_filter and druggable_info is None:
        return {
            "gene": gene_name,
            "druggable": False,
            "message": (f"{gene_name} is not in the known druggable genome. "
                        "Results are provided but should be interpreted with caution."),
        }

    # Step 2: Cis-MR
    analysis = run_mr_analysis(protein_qtl_data, methods=methods)
    primary = analysis.primary_result

    score = 0
    score_breakdown: Dict[str, int] = {}

    # --- MR evidence (0–25) ---
    if primary and not np.isnan(primary.pval):
        pval = primary.pval
        if pval < 1e-10:
            pts = 25
        elif pval < 1e-6:
            pts = 20
        elif pval < 1e-4:
            pts = 15
        elif pval < 0.01:
            pts = 10
        elif pval < 0.05:
            pts = 5
        else:
            pts = 0
    else:
        pval = None
        pts = 0
    score += pts
    score_breakdown["mr_evidence"] = pts

    # --- Multi-method consistency (0–15) ---
    valid = [r for r in analysis.results if not np.isnan(r.pval)]
    n_sig = sum(1 for r in valid if r.pval < 0.05)
    consistent = analysis.diagnostics.get("consistent_across_methods", False)
    if consistent and n_sig >= 3:
        pts = 15
    elif consistent:
        pts = 8
    else:
        pts = 0
    score += pts
    score_breakdown["method_consistency"] = pts

    # --- Colocalization PP.H4 (0–20) ---
    coloc_pp_h4 = None
    if coloc_result is not None:
        coloc_pp_h4 = coloc_result.pp_h4
        if coloc_pp_h4 >= 0.8:
            pts = 20
        elif coloc_pp_h4 >= 0.5:
            pts = 10
        elif coloc_pp_h4 >= 0.2:
            pts = 5
        else:
            pts = 0
    else:
        pts = 0
    score += pts
    score_breakdown["colocalization"] = pts

    # --- IV strength (0–10) ---
    f_stats = calculate_f_statistics(
        protein_qtl_data.beta_exposure,
        protein_qtl_data.se_exposure,
        protein_qtl_data.sample_size_exposure or 1,
    )
    mean_f = float(np.mean(f_stats))
    if mean_f > 100:
        pts = 10
    elif mean_f > 50:
        pts = 7
    elif mean_f > 10:
        pts = 4
    else:
        pts = 0
    score += pts
    score_breakdown["instrument_strength"] = pts

    # --- Cross-ancestry consistency (0–10) ---
    if cross_ancestry_consistent is True:
        pts = 10
    else:
        pts = 0
    score += pts
    score_breakdown["cross_ancestry"] = pts

    # --- Phe-MR safety (0–10) ---
    if phe_mr_safety is not None and phe_mr_safety.get("safe") is True:
        pts = 10
    else:
        pts = 0
    score += pts
    score_breakdown["phe_mr_safety"] = pts

    # --- Druggability (0–10) ---
    if druggable_info:
        mech = druggable_info.get("mechanism", "").lower()
        if "inhibitor" in mech or "antagonist" in mech:
            pts = 10
        else:
            pts = 6
    else:
        pts = 2
    score += pts
    score_breakdown["druggability"] = pts

    priority = "high" if score >= 60 else ("medium" if score >= 35 else "low")

    result: Dict[str, Any] = {
        "gene": gene_name,
        "druggable": druggable_info is not None,
        "druggable_info": druggable_info,
        "cis_mr_result": _serialize_analysis(analysis),
        "prioritization_score": score,
        "prioritization_priority": priority,
        "score_breakdown": score_breakdown,
        "n_instruments": len(protein_qtl_data.beta_exposure),
        "mean_f_statistic": mean_f,
    }
    if coloc_pp_h4 is not None:
        result["coloc_pp_h4"] = coloc_pp_h4
    return result


# ============================================================
# Helpers
# ============================================================

def _serialize_analysis(analysis: MRAnalysisResult) -> Dict[str, Any]:
    """Serialize MRAnalysisOutput to JSON-safe dict."""
    results = []
    for r in analysis.results:
        beta = float(r.beta) if not np.isnan(r.beta) else None
        se = float(r.se) if not np.isnan(r.se) else None
        pval = float(r.pval) if not np.isnan(r.pval) else None
        results.append({
            "method": r.method, "n_snp": r.n_snp,
            "beta": beta, "se": se, "pval": pval,
            "ci_lower": float(r.ci_lower) if not np.isnan(r.ci_lower) else None,
            "ci_upper": float(r.ci_upper) if not np.isnan(r.ci_upper) else None,
            "or": float(r.or_) if r.or_ and not np.isnan(r.or_) else None,
        })

    primary = analysis.primary_result
    primary_beta = float(primary.beta) if primary and not np.isnan(primary.beta) else None
    primary_se = float(primary.se) if primary and not np.isnan(primary.se) else None
    primary_pval = float(primary.pval) if primary and not np.isnan(primary.pval) else None

    return {
        "primary_method": primary.method if primary else None,
        "primary_beta": primary_beta,
        "primary_se": primary_se,
        "primary_pval": primary_pval,
        "primary_ci": [
            float(primary.ci_lower) if primary and not np.isnan(primary.ci_lower) else None,
            float(primary.ci_upper) if primary and not np.isnan(primary.ci_upper) else None,
        ],
        "results": results,
        "heterogeneity": {k: (v if isinstance(v, str) else float(v) if v is not None and np.isfinite(v) else None) for k, v in analysis.heterogeneity.items()},
        "pleiotropy": {k: (float(v) if not np.isnan(v) else None) for k, v in analysis.pleiotropy.items()},
        "diagnostics": analysis.diagnostics,
    }
