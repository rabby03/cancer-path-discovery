#!/usr/bin/env python
"""Corrected flat-feature baselines + calibration audit (Prompt 4).

Uses the identical saved grouped split and the same flat path features as
pipeline.run_evaluation's logistic regression. Reports, over 5 seeds:
majority (train-prevalence, honest) and test-majority proportion (oracle
reference, not a realizable classifier), logistic regression, random forest,
histogram gradient boosting, and an MLP. Also computes MCC / sensitivity /
specificity and calibration (ECE/Brier/log-loss) for the stored Path GNN
test predictions. Writes results/baselines_results.json,
results/baselines_table.csv and results/calibration_bins.csv.
No test labels are used for training or model selection.
"""
import csv, json, statistics, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neural_network import MLPClassifier
from src.common import load_config, read_json, resolve, utc_now, write_json
from src.evaluation.metrics import calibration_metrics, compute_metrics, mcc_sensitivity_specificity
from src.training.pipeline import _flat_features, prepare_labeled

SEEDS = [1, 42, 100, 1000, 2000]


def summarize(rows, key="metrics"):
    out = {}
    keys = ["accuracy", "balanced_accuracy", "macro_f1", "roc_auc", "pr_auc"]
    for k in keys:
        vals = [r[key][k] for r in rows if r[key].get(k) is not None]
        if vals:
            out[k] = {"mean": round(statistics.mean(vals), 4), "std": round(statistics.pstdev(vals), 4),
                      "min": round(min(vals), 4), "max": round(max(vals), 4), "values": [round(v, 4) for v in vals]}
    for k in ("mcc", "sensitivity", "specificity"):
        vals = [r["extra"][k] for r in rows if r.get("extra", {}).get(k) is not None]
        if vals:
            out[k] = {"mean": round(statistics.mean(vals), 4), "std": round(statistics.pstdev(vals), 4),
                      "min": round(min(vals), 4), "max": round(max(vals), 4), "values": [round(v, 4) for v in vals]}
    return out


def evaluate(ytest, prob):
    m = compute_metrics(ytest, prob, 0.5)
    extra = mcc_sensitivity_specificity(ytest, prob, 0.5)
    return m, extra


def main():
    cfg = load_config(None); P = cfg["paths"]
    samples, _vocab, _info = prepare_labeled(cfg, resolve(P["paths_dir"]), resolve(P["graph_dir"]), resolve(P["reviewed_annotations"]))
    by_id = {s["meta"]["path_id"]: s for s in samples}
    split_ids = read_json(resolve(P["results_dir"]) / "metrics" / "split_assignment.json")
    split = {k: [by_id[p] for p in v if p in by_id] for k, v in split_ids.items()}
    Xtr = np.stack([_flat_features(s) for s in split["train"]]); ytr = np.array([s["label"] for s in split["train"]])
    Xte = np.stack([_flat_features(s) for s in split["test"]]); yte = np.array([s["label"] for s in split["test"]])
    print(f"train {len(ytr)} (pos {int((ytr==1).sum())}) test {len(yte)} (pos {int((yte==1).sum())}) features {Xtr.shape[1]}", flush=True)

    results = {}
    # constant baselines (deterministic; seed-independent)
    maj_train = int(round(float(np.mean(ytr))))
    m, extra = evaluate(yte, [float(maj_train)] * len(yte))
    results["majority_train_prevalence"] = [{"seed": None, "metrics": m, "extra": extra,
        "note": f"predicts train-majority class {maj_train} everywhere (no test leakage)"}]
    maj_test = int(round(float(np.mean(yte))))
    m2, extra2 = evaluate(yte, [float(maj_test)] * len(yte))
    results["majority_test_oracle"] = [{"seed": None, "metrics": m2, "extra": extra2,
        "note": "ORACLE reference only: uses the test-set majority class (not a realizable classifier)"}]

    factories = {
        "logistic_regression": lambda s: LogisticRegression(max_iter=1000, class_weight="balanced", random_state=s),
        "random_forest": lambda s: RandomForestClassifier(n_estimators=300, class_weight="balanced", random_state=s, n_jobs=-1),
        "hist_gradient_boosting": lambda s: HistGradientBoostingClassifier(random_state=s),
        "mlp": lambda s: MLPClassifier(hidden_layer_sizes=(128, 64), max_iter=300, early_stopping=False, random_state=s),
    }
    for name, fac in factories.items():
        rows = []
        for seed in SEEDS:
            clf = fac(seed); clf.fit(Xtr, ytr)
            prob = clf.predict_proba(Xte)[:, list(clf.classes_).index(1)] if 1 in clf.classes_ else np.zeros(len(yte))
            m, extra = evaluate(yte, prob)
            rows.append({"seed": seed, "metrics": m, "extra": extra})
            print(f"{name} seed={seed}: balacc={m['balanced_accuracy']:.3f} macroF1={m['macro_f1']:.3f} ROC={m['roc_auc']:.3f} MCC={extra['mcc']:.3f}", flush=True)
        results[name] = rows

    # calibration of stored GNN test predictions
    preds = list(csv.DictReader(open(resolve("results/predictions/path_predictions.csv"))))
    y_p = [int(float(r["label"])) for r in preds]; p_p = [float(r["positive_probability"]) for r in preds]
    calib = calibration_metrics(y_p, p_p)
    gnn_extra = mcc_sensitivity_specificity(y_p, p_p)

    summary = {name: summarize(rows) for name, rows in results.items()}
    out = {
        "generated_at": utc_now(),
        "provenance": ("scripts/run_flat_baselines.py on the fixed saved grouped split "
                       "(train 6,060 / test 1,366); identical flat features to pipeline._flat_features."),
        "n_train": int(len(ytr)), "n_test": int(len(yte)),
        "train_positive_fraction": float(np.mean(ytr)), "test_positive_fraction": float(np.mean(yte)),
        "majority_baseline_explanation": (
            "The stored path_evaluation.json majority baseline predicts the TRAIN-majority class. "
            "Because grouping by source gene makes the train split negative-majority while the test "
            "split is 66% positive, it scores accuracy 0.338. The test-majority proportion (0.663) is an "
            "oracle reference that requires test labels and is not a realizable classifier."),
        "summary_mean_std_min_max": summary,
        "gnn_test_predictions_extra": gnn_extra,
        "gnn_calibration": calib,
        "per_seed": results,
    }
    write_json(resolve("results/baselines_results.json"), out)
    with open(resolve("results/baselines_table.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["method", "accuracy_mean", "balanced_accuracy_mean", "balanced_accuracy_std",
                                       "macro_f1_mean", "roc_auc_mean", "pr_auc_mean", "mcc_mean", "sensitivity_mean", "specificity_mean"])
        for name, s in summary.items():
            w.writerow([name, s.get("accuracy", {}).get("mean"), s.get("balanced_accuracy", {}).get("mean"),
                        s.get("balanced_accuracy", {}).get("std"), s.get("macro_f1", {}).get("mean"),
                        s.get("roc_auc", {}).get("mean"), s.get("pr_auc", {}).get("mean"),
                        s.get("mcc", {}).get("mean"), s.get("sensitivity", {}).get("mean"), s.get("specificity", {}).get("mean")])
    with open(resolve("results/calibration_bins.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["bin", "n", "mean_predicted", "observed_frequency"])
        for b in calib["bins"]:
            w.writerow([b["bin"], b["n"], b["mean_predicted"], b["observed_frequency"]])
    print(f"GNN calibration: ECE={calib['ece']:.4f} Brier={calib['brier']:.4f} logloss={calib['log_loss']:.4f}; MCC={gnn_extra['mcc']:.3f} sens={gnn_extra['sensitivity']:.3f} spec={gnn_extra['specificity']:.3f}")
    print("wrote results/baselines_results.json, baselines_table.csv, calibration_bins.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
