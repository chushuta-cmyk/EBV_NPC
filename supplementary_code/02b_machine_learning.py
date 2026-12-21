"""Script 02b: Machine learning analysis (LOOCV classification, label permutation,
feature stability, Naive Bayes diagnostics, and multiplicity audit)."""
from __future__ import annotations

import os
import sys
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.exceptions import ConvergenceWarning
from sklearn.ensemble import ExtraTreesClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression, RidgeClassifier
from sklearn.metrics import accuracy_score, balanced_accuracy_score, confusion_matrix, roc_auc_score
from sklearn.model_selection import LeaveOneOut, cross_val_predict
from sklearn.naive_bayes import GaussianNB
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

base = Path(sys.argv[1] if len(sys.argv) > 1 else os.environ.get("BASE_DIR", ".")).resolve()
in_dir = base / "inputs"
tdir = base / "tables"
tdir.mkdir(parents=True, exist_ok=True)

manifest = pd.read_csv(tdir / "manifest_internal.csv")
cib = pd.read_csv(in_dir / "cibersort_results.csv")
if "Sample_ID" not in cib.columns:
    cib = cib.rename(columns={cib.columns[0]: "Sample_ID"})

df = cib.merge(
    manifest[["sample", "Group_1500", "Group_7800", "Legacy_Group_n22", "Primary_n21_Included"]],
    left_on="Sample_ID", right_on="sample", how="inner"
)
lm22_cols = [c for c in cib.columns if c not in {"Sample_ID", "P-value", "Correlation", "RMSE"}]
assert len(lm22_cols) == 22, f"Expected 22 LM22 columns, got {len(lm22_cols)}"


def get_models():
    def scaled(m):
        return Pipeline([("scale", StandardScaler()), ("model", m)])
    return {
        "Elastic Net": scaled(LogisticRegression(penalty="elasticnet", solver="saga", l1_ratio=0.5, C=0.5, class_weight="balanced", max_iter=5000, random_state=42)),
        "LASSO": scaled(LogisticRegression(penalty="l1", solver="liblinear", C=0.5, class_weight="balanced", random_state=42)),
        "Linear SVM": scaled(SVC(kernel="linear", C=0.1, class_weight="balanced", probability=True, random_state=42)),
        "Ridge": scaled(RidgeClassifier(alpha=1.0, class_weight="balanced")),
        "Extra Trees": ExtraTreesClassifier(n_estimators=500, max_depth=2, min_samples_leaf=2, class_weight="balanced", random_state=42),
        "Random Forest": RandomForestClassifier(n_estimators=500, max_depth=2, min_samples_leaf=2, class_weight="balanced", random_state=42),
        "Naive Bayes": scaled(GaussianNB()),
    }


def fit_enet_fista(X_tr: pd.DataFrame, y_tr: np.ndarray, C: float = 0.5, l1_ratio: float = 0.5, tol: float = 1e-7, max_iter: int = 5000):
    """Exact deterministic FISTA solver for sklearn's weighted Elastic Net logistic objective."""
    sc = StandardScaler()
    Xs = sc.fit_transform(X_tr)
    n, p = Xs.shape
    n0, n1 = int(np.sum(y_tr == 0)), int(np.sum(y_tr == 1))
    w = np.where(y_tr == 1, n / (2.0 * n1), n / (2.0 * n0))
    ys = np.where(y_tr == 1, 1.0, -1.0)
    lam1 = l1_ratio / C
    lam2 = (1.0 - l1_ratio) / C
    Xa = np.hstack([Xs, np.ones((n, 1))])
    Xw = Xa * np.sqrt(w)[:, None]
    L = 0.25 * (np.linalg.norm(Xw, ord=2) ** 2) + lam2
    step = 1.0 / L
    beta = np.zeros(p + 1)
    z = beta.copy()
    t = 1.0
    converged = False
    for it in range(max_iter):
        margin = ys * (Xa @ z)
        prob_neg = 1.0 / (1.0 + np.exp(np.clip(margin, -50.0, 50.0)))
        grad = -(Xa.T @ (w * ys * prob_neg))
        grad[:p] += lam2 * z[:p]
        u = z - step * grad
        beta_new = u.copy()
        beta_new[:p] = np.sign(u[:p]) * np.maximum(np.abs(u[:p]) - step * lam1, 0.0)
        if np.max(np.abs(beta_new - beta)) < tol:
            beta = beta_new
            converged = True
            break
        t_new = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t * t))
        z = beta_new + ((t - 1.0) / t_new) * (beta_new - beta)
        beta = beta_new
        t = t_new
    return sc, beta[:p], float(beta[p]), converged, it + 1


def fit_predict_fold_checked(base_m, mname: str, X_tr: pd.DataFrame, y_tr: np.ndarray, X_te: pd.DataFrame,
                             tag: str, stage: str, perm_idx: int, fold_idx: int, audit_rows: list):
    """Fit a single LOOCV fold; if Elastic Net saga hits max_iter, resolve with deterministic FISTA."""
    m = clone(base_m)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", ConvergenceWarning)
        m.fit(X_tr, y_tr)
        saga_warned = any(issubclass(w.category, ConvergenceWarning) for w in caught)
    pred = int(m.predict(X_te)[0])
    prob = float(m.predict_proba(X_te)[0, 1])
    if saga_warned:
        if mname == "Elastic Net":
            sc, bf, intf, conv, n_it = fit_enet_fista(X_tr, y_tr, C=0.5, l1_ratio=0.5, tol=1e-7, max_iter=5000)
            if not conv:
                raise RuntimeError(f"FISTA failed to converge on {tag} {mname} {stage} perm={perm_idx} fold={fold_idx}")
            logit = float((sc.transform(X_te) @ bf + intf)[0])
            res_prob = float(1.0 / (1.0 + np.exp(-np.clip(logit, -50.0, 50.0))))
            res_pred = int(res_prob >= 0.5)
            audit_rows.append({
                "Cohort": tag, "Model": mname, "Stage": stage,
                "Permutation": perm_idx, "Fold": fold_idx,
                "Saga_Warned": True, "Fallback_Solver": "FISTA_tol1e-7",
                "Fallback_Converged": conv, "Fallback_Iters": n_it,
                "Saga_Prob": round(prob, 8), "Resolved_Prob": round(res_prob, 8),
                "Abs_Prob_Diff": round(abs(res_prob - prob), 8),
            })
            return res_pred, res_prob
        audit_rows.append({
            "Cohort": tag, "Model": mname, "Stage": stage,
            "Permutation": perm_idx, "Fold": fold_idx,
            "Saga_Warned": True, "Fallback_Solver": "None",
            "Fallback_Converged": False, "Fallback_Iters": 0,
            "Saga_Prob": round(prob, 8), "Resolved_Prob": round(prob, 8),
            "Abs_Prob_Diff": 0.0,
        })
    return pred, prob


def evaluate_cohort(sub_df: pd.DataFrame, tag: str, y_col: str, pos_lbl: str, run_perm_and_stab: bool = False):
    X = sub_df[lm22_cols].apply(pd.to_numeric)
    const = X.columns[X.nunique() <= 1].tolist()
    if const:
        print(f"[{tag}] dropping constant columns: {const}")
        X = X.drop(columns=const)
    y = (sub_df[y_col] == pos_lbl).astype(int).to_numpy()
    cv = LeaveOneOut()
    rows = []
    for name, model in get_models().items():
        preds = cross_val_predict(model, X, y, cv=cv, method="predict")
        if hasattr(model, "predict_proba"):
            scores = cross_val_predict(model, X, y, cv=cv, method="predict_proba")[:, 1]
        else:
            scores = cross_val_predict(model, X, y, cv=cv, method="decision_function")
        cm = confusion_matrix(y, preds, labels=[0, 1])
        tn, fp, fn, tp = int(cm[0, 0]), int(cm[0, 1]), int(cm[1, 0]), int(cm[1, 1])
        # Outcome coding: pos_lbl (Higher EBV) = 1; Lower EBV = 0.
        # Class 1 recall is sensitivity (High_CP_Recall_Sens); Class 0 recall is specificity (Low_CP_Recall_Spec).
        spec_low = tn / (tn + fp)
        sens_high = tp / (tp + fn)
        ba = balanced_accuracy_score(y, preds)
        acc = accuracy_score(y, preds)
        auc = roc_auc_score(y, scores)
        # Stratified bootstrap (2,000 resamples) on FIXED held-out LOOCV predictions
        rng = np.random.default_rng(123)
        idx0 = np.where(y == 0)[0]
        idx1 = np.where(y == 1)[0]
        boot_auc, boot_ba = [], []
        for _ in range(2000):
            b_idx = np.concatenate([
                rng.choice(idx0, size=len(idx0), replace=True),
                rng.choice(idx1, size=len(idx1), replace=True),
            ])
            boot_auc.append(roc_auc_score(y[b_idx], scores[b_idx]))
            boot_ba.append(balanced_accuracy_score(y[b_idx], preds[b_idx]))
        rows.append({
            "Cohort": tag, "Positive_Class_1": pos_lbl, "n": len(y),
            "Low_n": int((y == 0).sum()), "High_n": int((y == 1).sum()),
            "Model": name, "Accuracy": acc, "Balanced_Accuracy": ba,
            "BA_CI_low": float(np.percentile(boot_ba, 2.5)),
            "BA_CI_high": float(np.percentile(boot_ba, 97.5)),
            "AUC": auc,
            "AUC_CI_low": float(np.percentile(boot_auc, 2.5)),
            "AUC_CI_high": float(np.percentile(boot_auc, 97.5)),
            "High_CP_Recall_Sens": sens_high, "Low_CP_Recall_Spec": spec_low,
            "TL": tn, "FH": fp, "FL": fn, "TH": tp,
        })
    perf_df = pd.DataFrame(rows)
    perf_df.to_csv(tdir / f"ml_performance_{tag}.csv", index=False)

    if run_perm_and_stab:
        # Fold-level feature selection stability
        stab_rows = []
        for mname in ["LASSO", "Elastic Net"]:
            base_m = get_models()[mname]
            coefs = []
            for tr_idx, _ in cv.split(X):
                m = clone(base_m)
                m.fit(X.iloc[tr_idx], y[tr_idx])
                coefs.append(m.named_steps["model"].coef_[0])
            coef_mat = np.vstack(coefs)
            for j, col in enumerate(X.columns):
                nz = int(np.sum(np.abs(coef_mat[:, j]) > 1e-8))
                stab_rows.append({
                    "Cohort": tag, "Model": mname, "Feature": col,
                    "Selected_Folds": nz, "Total_Folds": len(y),
                    "Selection_Freq": nz / len(y),
                    "Mean_Coef": float(np.mean(coef_mat[:, j])),
                    "SD_Coef": float(np.std(coef_mat[:, j])),
                })
        stab_df = pd.DataFrame(stab_rows).sort_values(["Model", "Selection_Freq", "Mean_Coef"], ascending=[True, False, True])
        stab_df.to_csv(tdir / f"ml_feature_stability_{tag}.csv", index=False)

        # 1,000-iteration label permutation repeating full LOOCV + StandardScaler inside each fold
        # Executed specifically for Elastic Net and LASSO under n = 21 ~1,500 (see Methods 2.7).
        perm_rows = []
        perm_draw_rows = []
        conv_audit_rows = []
        rng_p = np.random.default_rng(42)
        n_perm = 1000
        for mname in ["Elastic Net", "LASSO"]:
            base_m = get_models()[mname]
            # Verify observed LOOCV folds with identical convergence check
            obs_preds = np.empty_like(y)
            obs_scores = np.empty_like(y, dtype=float)
            for f_i, (tr_idx, te_idx) in enumerate(cv.split(X)):
                op, os_p = fit_predict_fold_checked(
                    base_m, mname, X.iloc[tr_idx], y[tr_idx], X.iloc[te_idx],
                    tag, "observed", 0, f_i + 1, conv_audit_rows
                )
                obs_preds[te_idx[0]] = op
                obs_scores[te_idx[0]] = os_p
            obs_auc = float(roc_auc_score(y, obs_scores))
            obs_ba = float(balanced_accuracy_score(y, obs_preds))
            perm_aucs = np.empty(n_perm)
            perm_bas = np.empty(n_perm)
            for p_i in range(n_perm):
                y_perm = rng_p.permutation(y)
                p_preds = np.empty_like(y)
                p_scores = np.empty_like(y, dtype=float)
                for f_i, (tr_idx, te_idx) in enumerate(cv.split(X)):
                    pp, ps = fit_predict_fold_checked(
                        base_m, mname, X.iloc[tr_idx], y_perm[tr_idx], X.iloc[te_idx],
                        tag, "permutation", p_i + 1, f_i + 1, conv_audit_rows
                    )
                    p_preds[te_idx[0]] = pp
                    p_scores[te_idx[0]] = ps
                perm_aucs[p_i] = roc_auc_score(y_perm, p_scores)
                perm_bas[p_i] = balanced_accuracy_score(y_perm, p_preds)
                perm_draw_rows.append({
                    "Cohort": tag,
                    "Model": mname,
                    "Iteration": p_i + 1,
                    "Perm_AUC": float(perm_aucs[p_i]),
                    "Perm_BA": float(perm_bas[p_i]),
                })
            perm_rows.append({
                "Cohort": tag, "Model": mname, "n_perm": n_perm,
                "Observed_AUC": obs_auc, "Null_AUC_mean": float(np.mean(perm_aucs)),
                "Null_AUC_95th": float(np.percentile(perm_aucs, 95)),
                "Perm_p_AUC": float((1 + np.sum(perm_aucs >= obs_auc)) / (n_perm + 1)),
                "Observed_BA": obs_ba, "Null_BA_mean": float(np.mean(perm_bas)),
                "Null_BA_95th": float(np.percentile(perm_bas, 95)),
                "Perm_p_BA": float((1 + np.sum(perm_bas >= obs_ba)) / (n_perm + 1)),
            })
        pd.DataFrame(perm_rows).to_csv(tdir / f"ml_permutation_{tag}.csv", index=False)
        pd.DataFrame(perm_draw_rows).to_csv(tdir / f"ml_permutation_null_draws_{tag}.csv", index=False)
        conv_cols = [
            "Cohort", "Model", "Stage", "Permutation", "Fold",
            "Saga_Warned", "Fallback_Solver", "Fallback_Converged",
            "Fallback_Iters", "Saga_Prob", "Resolved_Prob", "Abs_Prob_Diff",
        ]
        conv_df = pd.DataFrame(conv_audit_rows, columns=conv_cols)
        conv_df.to_csv(tdir / "ml_permutation_convergence_audit.csv", index=False)
        n_unresolved = int((~conv_df["Fallback_Converged"]).sum()) if len(conv_df) else 0
        print(f"=== Convergence audit: {len(conv_df)} warned folds resolved, {n_unresolved} unresolved ===")
    return perf_df


print("=== Running standalone LOOCV ML analyses ===")
df21 = df[df["Primary_n21_Included"]].copy().reset_index(drop=True)
p_n21 = evaluate_cohort(df21, "n21", "Group_1500", "High_CP", run_perm_and_stab=True)
p_n22 = evaluate_cohort(df.copy().reset_index(drop=True), "n22", "Legacy_Group_n22", "High_CP", run_perm_and_stab=False)
p_78 = evaluate_cohort(df21, "n21_7800", "Group_7800", "EBV_high_7800", run_perm_and_stab=False)

# Compatibility columns for downstream tables
p_78_compat = pd.DataFrame({
    "Cohort": p_78["Cohort"], "Model": p_78["Model"], "n": p_78["n"],
    "Accuracy": p_78["Accuracy"].round(3),
    "Balanced_Accuracy": p_78["Balanced_Accuracy"].round(3),
    "AUC": p_78["AUC"].round(3),
    "High_Recall_Sens": p_78["High_CP_Recall_Sens"].round(3),
    "Low_Recall_Spec": p_78["Low_CP_Recall_Spec"].round(3),
    "TL/FH/FL/TH": [f"{int(r['TL'])}/{int(r['FH'])}/{int(r['FL'])}/{int(r['TH'])}" for _, r in p_78.iterrows()],
})
p_78_compat.to_csv(tdir / "ml_performance_n21_7800.csv", index=False)

print("=== n=21 ~1,500 LOOCV (top 3 + NB) ===")
print(p_n21[["Model", "Accuracy", "Balanced_Accuracy", "AUC", "High_CP_Recall_Sens", "Low_CP_Recall_Spec"]].to_string(index=False))
print("\n=== n=21 7,800 copies/mL numerical sensitivity LOOCV ===")
print(p_78_compat.to_string(index=False))

# Naive Bayes sub-chance probability-collapse diagnostics
nb_diag = []
for tag, sub, y_col, pos_lbl in [
    ("n21_1500", df21, "Group_1500", "High_CP"),
    ("n22_1500", df, "Legacy_Group_n22", "High_CP"),
    ("n21_7800", df21, "Group_7800", "EBV_high_7800"),
]:
    X = sub[lm22_cols].apply(pd.to_numeric)
    y = (sub[y_col] == pos_lbl).astype(int).to_numpy()
    nb_probs = cross_val_predict(get_models()["Naive Bayes"], X, y, cv=LeaveOneOut(), method="predict_proba")[:, 1]
    nb_preds = (nb_probs >= 0.5).astype(int)
    low_vars = X.iloc[np.where(y == 0)[0]].var()
    zero_var_low = low_vars[low_vars < 1e-12].index.tolist()
    nb_diag.append({
        "Cohort": tag, "Positive_Class_1": pos_lbl, "n": len(y),
        "Class0_n": int((y == 0).sum()), "Class1_n": int((y == 1).sum()),
        "NB_BA": round(balanced_accuracy_score(y, nb_preds), 3),
        "NB_AUC": round(roc_auc_score(y, nb_probs), 3),
        "NB_Min_Prob": round(float(nb_probs.min()), 4),
        "NB_Max_Prob": round(float(nb_probs.max()), 4),
        "NB_Extreme_0_or_1_Count": int(((nb_probs < 1e-3) | (nb_probs > 0.999)).sum()),
        "Zero_Var_LM22_In_Class0": "; ".join(zero_var_low) if zero_var_low else "None",
        "Zero_Var_Count": len(zero_var_low),
    })
nb_diag_df = pd.DataFrame(nb_diag)
nb_diag_df.to_csv(tdir / "ml_naive_bayes_diagnosis.csv", index=False)

X21 = df21[lm22_cols].apply(pd.to_numeric)
y21 = (df21["Group_1500"] == "High_CP").astype(int).to_numpy()
nb_p21 = cross_val_predict(get_models()["Naive Bayes"], X21, y21, cv=LeaveOneOut(), method="predict_proba")[:, 1]
pd.DataFrame({
    "Sample": df21["sample"], "Group_1500": df21["Group_1500"],
    "y_true_High1": y21, "NB_prob_High1": np.round(nb_p21, 5), "NB_pred": (nb_p21 >= 0.5).astype(int),
}).to_csv(tdir / "ml_naive_bayes_persample_n21.csv", index=False)


# Programmatic 32-Family Multiplicity Summary Table
def count_bh(path: Path, q_col: str = "padj", thresh: float = 0.05):
    d = pd.read_csv(path)
    return (len(d), int((d[q_col].notna() & (d[q_col] < thresh)).sum()))


def count_strict(path: Path):
    d = pd.read_csv(path)
    s = d["padj"].notna() & (d["padj"] < 0.01) & (d["log2FoldChange"].abs() > 2)
    return (len(d), int(s.sum()))


mult_rows = []


def add_fam(family, cohort, method, m_tests, n_bh05, n_strict, note, scope="Sensitivity / Exploratory"):
    mult_rows.append({
        "Scope_Category": scope, "Test_Family": family, "Cohort": cohort, "Adjustment": method,
        "Nominal_m": m_tests, "BH_q_lt_0.05": n_bh05, "Strict_Other": n_strict, "Notes": note,
    })


cont = pd.read_csv(tdir / "continuous_ebv_all730.csv")
add_fam("Continuous EBV DNA Spearman (rlog)", "n=21 numeric", "BH (730 endo.)", len(cont), int((cont["BH_q_730"] < 0.05).sum()), "—", "Recomputed; primary non-dichotomized analysis", scope="Primary")
add_fam("Continuous EBV DNA DESeq2 (~z log10 EBV)", "n=21 numeric", "BH (750 modeled)", 750, count_bh(tdir / "deseq2_n21_continuous_ebv.csv")[1], "—", "Recomputed; 730 endo+20 HK; post-Cooks m in S7E", scope="Primary")
m, st = count_strict(tdir / "deseq2_n21_7800.csv")
add_fam("DESeq2 7,800 copies/mL numerical sensitivity", "n=21 (9v12)", "BH (750 modeled)", 750, count_bh(tdir / "deseq2_n21_7800.csv")[1], f"{st} strict (q<0.01,|LFC|>2)", "Recomputed; 730 endo+20 HK; uncalibrated cp/mL")
m, st = count_strict(tdir / "deseq2_n21_1500.csv")
add_fam("DESeq2 ~1,500 copies/mL post hoc (High vs Low)", "n=21 (4v17)", "BH (750 modeled)", 750, count_bh(tdir / "deseq2_n21_1500.csv")[1], f"{st} strict", "Recomputed; 730 endo+20 HK; 89 w/ endo-only BH")
m, st = count_strict(tdir / "deseq2_n21_bor.csv")
add_fam("DESeq2 BOR (PR vs SD/PD)", "n=21 (8v13)", "BH (750 modeled)", 750, count_bh(tdir / "deseq2_n21_bor.csv")[1], f"{st} strict", "Recomputed; 730 endo+20 HK; clinical endpoint DE")
m, st = count_strict(tdir / "deseq2_n21_age_adj_1500.csv")
add_fam("DESeq2 Age-adjusted (~1,500)", "n=21", "BH (750 modeled)", 750, count_bh(tdir / "deseq2_n21_age_adj_1500.csv")[1], f"{st} strict", "Recomputed; 730 endo+20 HK; 71 w/ endo-only BH")
m, st = count_strict(tdir / "deseq2_n21_stage4c_adj_1500.csv")
add_fam("DESeq2 Stage IVC-adjusted (~1,500)", "n=21", "BH (750 modeled)", 750, count_bh(tdir / "deseq2_n21_stage4c_adj_1500.csv")[1], f"{st} strict", "Recomputed; 730 endo+20 HK; 48 w/ endo-only BH")
m, st = count_strict(tdir / "deseq2_stage4a_4b_n8.csv")
add_fam("DESeq2 Stage IVA-IVB restricted (~1,500)", "n=8 (4v4)", "BH (750 modeled)", 750, count_bh(tdir / "deseq2_stage4a_4b_n8.csv")[1], f"{st} strict", "Recomputed; 730 endo+20 HK; Low 2/2 vs High 1/3")
m, st = count_strict(tdir / "deseq2_n21_batch_adj_1500.csv")
add_fam("DESeq2 Cartridge-adjusted (~1,500)", "n=21", "BH (750 modeled)", 750, count_bh(tdir / "deseq2_n21_batch_adj_1500.csv")[1], f"{st} strict", "Recomputed; 730 endo+20 HK; Cook's warns")
m, st = count_strict(tdir / "deseq2_n21_purity_adj_1500.csv")
add_fam("DESeq2 ESTIMATE Purity-adjusted (~1,500)", "n=21", "BH (750 modeled)", 750, count_bh(tdir / "deseq2_n21_purity_adj_1500.csv")[1], f"{st} strict", "Recomputed; 730 endo+20 HK; same-matrix sens.")

dec = pd.read_csv(tdir / "SuppTable_MultiMethod_Deconv_n21.csv")
for meth in ["CIBERSORT", "MCP-counter", "EPIC", "quanTIseq", "ESTIMATE"]:
    sub = dec[(dec["Method"] == meth) & (dec["Stratification"] == "Group_1500")]
    add_fam(f"{meth} Wilcoxon (~1,500)", "n=21 (4v17)", "BH (per method)", len(sub), int((sub["BH_q"].notna() & (sub["BH_q"] < 0.05)).sum()), "—", "Archived scores; Wilcoxon recomputed")
    sub78 = dec[(dec["Method"] == meth) & (dec["Stratification"] == "Group_7800")]
    add_fam(f"{meth} Wilcoxon (7,800 copies/mL)", "n=21 (9v12)", "BH (per method)", len(sub78), int((sub78["BH_q"].notna() & (sub78["BH_q"] < 0.05)).sum()), "—", "Archived scores; Wilcoxon recomputed")

gc = pd.read_csv(tdir / "gene_lm22_spearman_n21_m528.csv")
add_fam("Gene-LM22 Spearman correlations (24x22)", "n=21", "BH (matrix)", len(gc), int((gc["BH_q_528"] < 0.05).sum()), "—", "Recomputed from archived CIBERSORT matrix")

add_fam("GO BP enrichment (12 Up; org.Hs.eg.db)", "n=21 ~1,500", "BH (BP)", 985, 26, "—", "Archived upstream (module_E_n21_main_figures.R)")
add_fam("GO CC enrichment (12 Up; org.Hs.eg.db)", "n=21 ~1,500", "BH (CC)", 95, 0, "—", "Archived upstream (module_E_n21_main_figures.R)")
add_fam("GO MF enrichment (12 Up; org.Hs.eg.db)", "n=21 ~1,500", "BH (MF)", 74, 0, "—", "Archived upstream (module_E_n21_main_figures.R)")
add_fam("GO BP enrichment (76 Down; org.Hs.eg.db)", "n=21 ~1,500", "BH (BP)", 1776, 1, "—", "Archived upstream (module_E_n21_main_figures.R)")
add_fam("GO CC enrichment (76 Down; org.Hs.eg.db)", "n=21 ~1,500", "BH (CC)", 159, 7, "—", "Archived upstream (module_E_n21_main_figures.R)")
add_fam("GO MF enrichment (76 Down; org.Hs.eg.db)", "n=21 ~1,500", "BH (MF)", 137, 0, "—", "Archived upstream (module_E_n21_main_figures.R)")
add_fam("Offline KEGG.db pathway enrichment (76 Down)", "n=21 ~1,500", "BH (143 pathways)", 143, 0, "IL-17 q=0.077", "Archived upstream (module_E_n21_main_figures.R)")
w21 = pd.read_csv(in_dir / "wgcna_n21.csv")
add_fam("Blind rlog WGCNA eigengenes (~1,500)", "n=21", "BH (7 modules)", len(w21), int((w21["q"] < 0.05).sum()), "—", "Archived upstream (inputs/wgcna_n21.csv)")

cox = pd.read_csv(tdir / "SuppTable_S3_GSE102349_Cox_log2_zscore.csv")
add_fam("GSE102349 Cox PH (log2/z-score, HR/SD)", "n=88, 16 ev.", "BH (17 genes)", len(cox), int((cox["BH_q_SD"] < 0.05).sum()), "—", "Recomputed; no EBV DNA / non-ICB")
add_fam("GSE102349 Median-split Log-rank", "n=88, 16 ev.", "BH (17 genes)", len(cox), int((cox["BH_q_Logrank"] < 0.05).sum()), "—", "Recomputed; exploratory KM")
add_fam("Clinical BOR Fisher tests (7,800 & ~1,500)", "n=21", "Nominal (unadj.)", 2, 0, "p=0.203 / 0.618", "Recomputed; underpowered n=21")

mult_df = pd.DataFrame(mult_rows)
mult_df.to_csv(tdir / "SuppTable_Multiplicity_Audit.csv", index=False)
prim_sum = int(mult_df.loc[mult_df["Scope_Category"] == "Primary", "Nominal_m"].sum())
sens_sum = int(mult_df.loc[mult_df["Scope_Category"] != "Primary", "Nominal_m"].sum())
print(f"\nMultiplicity table saved: {len(mult_df)} families, {mult_df['Nominal_m'].sum()} cumulative nominal hypotheses (Primary={prim_sum}, Sensitivity/Exploratory={sens_sum})")
