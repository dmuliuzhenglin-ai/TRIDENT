# -*- coding: utf-8 -*-
"""
DeMoS - Death-Mode decision System
==================================
A constraint-based, interpretable, fully computational framework that turns
single-cell expression (and, optionally, metabolic fluxes) into a per-cell
*death-mode decision*: the relative probability of cuproptosis, disulfidptosis
and ferroptosis, plus counterfactual in-silico perturbations and observational
causal-discovery helpers. No wet-lab experiment is required.

Public API
----------
DeathDecision      : fit the decision model and obtain per-cell probabilities.
counterfactual     : apply mechanistic execution coefficients (in-silico drugs).
score_signatures   : CP10k + log1p + signature-mean scoring.
pc_algorithm       : constraint-based skeleton / partial orientation.
notears            : continuous DAG learning under the acyclicity constraint.
"""
from .model import DeathDecision, sigmoid, softmax, fit_standardizer, apply_standardizer
from .intervene import counterfactual, DEFAULT_EXECUTION
from .signatures import score_signatures, human_to_mouse, cp10k_log1p
from .causal import pc_algorithm, notears
from .allocation import (constrained_allocation, biochemical_gates,
                         soft_allocation, compare_with_unconstrained)
from .icp import icp, structural_counterfactual
from .conformal import conformal_predict, coverage_curve
from .differentiable import DifferentiableDeathModel
from .robustness import (mixed_effects_model, sample_level_inference,
                         permutation_null, sensitivity_grid, iv_2sls,
                         lagged_time_analysis)
from .drugreposition import (drug_reposition_table, actionable_drugs,
                             named_mechanism_drugs, approved_priority)
from .networkinference import build_regulon, tf_program_links, lr_communication
from .benchmark import (random_geneset_null, two_random_sets_null,
                        method_comparison)
from .perturbation import (sample_scores as perturbation_sample_scores,
                           perturbation_test, validate_predictions)
from .mendelian import (harmonize, mr_summary, coloc_abf, leave_one_out,
                        synthetic_demo)
from .learnable import LearnableDecisionModel
from .simulation import simulate_scrna, benchmark_one, scenario_grid
from .uncertainty import monte_carlo_uncertainty, posterior_true_mode_score
from .identifiability import identifiability_report, identifiable_estimands
from .randomset import (random_set_allocation, smooth_gate_inclusion,
                        collapse_check)
from .structural import (structural_table, tradeoff_ols, tradeoff_bounds,
                         tradeoff_kink)
from .cotransport import (constrained_ot, sinkhorn_ot, stoichiometric_cost,
                          ot_diagnostics, split_fr_groups)
from .ipfa import (structural_sharp_set, conformalize_sharp, ipfa_fit,
                   global_consistent_allocation, minimal_identifying_experiment)
from .decision import (robust_decision, conformal_risk_control,
                       zero_one_loss)
from .ambiguity import (rho_from_bootstrap_anchors, bootstrap_counts_rho)
from .commitment import (infer_pseudotime, commitment_interval,
                         bootstrap_commitment)
from .spectest import (permutation_structure_test, constraint_diagnostics,
                       falsification_frontier, sensitivity_surface,
                       specification_report)
from .conditional import (mondrian_conformal, estimate_density_ratio,
                          weighted_conformal, adaptive_conformal)
from .sequential import (sequential_experiment_plan, random_experiment_plan,
                         policy_comparison)
from .difflp import DifferentiableSharpLayer
from .certbench import (make_goldstandard, build_admitted_ensemble,
                        run_certification_experiment, replicate_study,
                        summarize_replicates, rho_sensitivity,
                        make_confounded_goldstandard, confounding_stress_test)
from .realdata import (load_gene_by_cell_csv, align_labels, anchor_logits,
                       anchor_logits_from_scores, certify_logits,
                       real_certification, condition_consistency,
                       cross_cohort_anchor)

__version__ = "0.6.1"
__all__ = [
    "DeathDecision", "sigmoid", "softmax",
    "fit_standardizer", "apply_standardizer",
    "counterfactual", "DEFAULT_EXECUTION",
    "score_signatures", "human_to_mouse", "cp10k_log1p",
    "pc_algorithm", "notears",
    "constrained_allocation", "biochemical_gates", "soft_allocation",
    "compare_with_unconstrained",
    "icp", "structural_counterfactual",
    "conformal_predict", "coverage_curve",
    "DifferentiableDeathModel",
    "mixed_effects_model", "sample_level_inference", "permutation_null",
    "sensitivity_grid", "iv_2sls", "lagged_time_analysis",
    "drug_reposition_table", "actionable_drugs", "named_mechanism_drugs",
    "approved_priority",
    "build_regulon", "tf_program_links", "lr_communication",
    "random_geneset_null", "two_random_sets_null", "method_comparison",
    "perturbation_sample_scores", "perturbation_test", "validate_predictions",
    "harmonize", "mr_summary", "coloc_abf", "leave_one_out", "synthetic_demo",
    "LearnableDecisionModel",
    "simulate_scrna", "benchmark_one", "scenario_grid",
    "monte_carlo_uncertainty", "posterior_true_mode_score",
    "identifiability_report", "identifiable_estimands",
    "random_set_allocation", "smooth_gate_inclusion", "collapse_check",
    "structural_table", "tradeoff_ols", "tradeoff_bounds", "tradeoff_kink",
    "constrained_ot", "sinkhorn_ot", "stoichiometric_cost",
    "ot_diagnostics", "split_fr_groups",
    "structural_sharp_set", "conformalize_sharp", "ipfa_fit",
    "global_consistent_allocation", "minimal_identifying_experiment",
    "robust_decision", "conformal_risk_control", "zero_one_loss",
    "rho_from_bootstrap_anchors", "bootstrap_counts_rho",
    "infer_pseudotime", "commitment_interval", "bootstrap_commitment",
    "permutation_structure_test", "constraint_diagnostics",
    "falsification_frontier", "sensitivity_surface", "specification_report",
    "mondrian_conformal", "estimate_density_ratio", "weighted_conformal",
    "adaptive_conformal",
    "sequential_experiment_plan", "random_experiment_plan", "policy_comparison",
    "DifferentiableSharpLayer",
    "make_goldstandard", "build_admitted_ensemble",
    "run_certification_experiment", "replicate_study",
    "summarize_replicates", "rho_sensitivity",
    "make_confounded_goldstandard", "confounding_stress_test",
    "load_gene_by_cell_csv", "align_labels", "anchor_logits",
    "anchor_logits_from_scores", "certify_logits", "real_certification",
    "condition_consistency", "cross_cohort_anchor",
]
