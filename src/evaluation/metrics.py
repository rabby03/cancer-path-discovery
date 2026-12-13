from __future__ import annotations
import numpy as np
from sklearn.metrics import (accuracy_score, average_precision_score, balanced_accuracy_score, confusion_matrix,
                             log_loss, matthews_corrcoef, precision_recall_fscore_support, roc_auc_score)


def mcc_sensitivity_specificity(y_true, y_prob, threshold=0.5):
    """MCC, sensitivity (recall of class 1) and specificity (recall of class 0)."""
    y = np.asarray(y_true).astype(int); p = np.asarray(y_prob, dtype=float)
    if len(y) == 0 or len(set(y.tolist())) < 2:
        return {"mcc": None, "sensitivity": None, "specificity": None}
    pred = (p >= threshold).astype(int)
    cm = confusion_matrix(y, pred, labels=[0, 1])
    tn, fp, fn, tp = (int(cm[0][0]), int(cm[0][1]), int(cm[1][0]), int(cm[1][1]))
    return {"mcc": float(matthews_corrcoef(y, pred)),
            "sensitivity": tp / (tp + fn) if (tp + fn) else None,
            "specificity": tn / (tn + fp) if (tn + fp) else None}


def calibration_metrics(y_true, y_prob, n_bins=10):
    """Expected calibration error (equal-width bins), Brier score and log-loss."""
    y = np.asarray(y_true).astype(float); p = np.asarray(y_prob, dtype=float)
    if len(y) == 0:
        return {"ece": None, "brier": None, "log_loss": None, "bins": []}
    bins, ece = [], 0.0
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    for i in range(n_bins):
        m = (p >= edges[i]) & (p < edges[i + 1] if i < n_bins - 1 else p <= edges[i + 1])
        if m.sum() == 0:
            bins.append({"bin": i, "n": 0, "mean_predicted": None, "observed_frequency": None})
            continue
        mp, of = float(p[m].mean()), float(y[m].mean())
        ece += (m.sum() / len(y)) * abs(mp - of)
        bins.append({"bin": i, "n": int(m.sum()), "mean_predicted": mp, "observed_frequency": of})
    return {"ece": float(ece), "brier": float(np.mean((p - y) ** 2)),
            "log_loss": float(log_loss(y, np.clip(p, 1e-15, 1 - 1e-15), labels=[0, 1])), "bins": bins}


def compute_metrics(y_true, y_prob, threshold=0.5) -> dict:
    y = np.asarray(y_true).astype(int); p = np.asarray(y_prob, dtype=float)
    if len(y) == 0:
        return {"n_evaluated": 0, "n_positive": 0, "n_negative": 0, "threshold": threshold,
                "accuracy": None, "balanced_accuracy": None, "macro_precision": None, "macro_recall": None,
                "macro_f1": None, "roc_auc": None, "pr_auc": None,
                "confusion_matrix": {"labels": [0, 1], "matrix": [[0, 0], [0, 0]]},
                "per_class": {}, "auc_note": "undefined: empty input"}
    pred = (p >= threshold).astype(int)
    two = len(set(y.tolist())) == 2
    pr, rc, f1, sup = precision_recall_fscore_support(y, pred, labels=[0, 1], average=None, zero_division=0)
    mp, mr, mf, _ = precision_recall_fscore_support(y, pred, labels=[0, 1], average="macro", zero_division=0)
    return {"n_evaluated": int(len(y)), "n_positive": int((y == 1).sum()), "n_negative": int((y == 0).sum()),
            "threshold": threshold, "accuracy": float(accuracy_score(y, pred)),
            "balanced_accuracy": float(balanced_accuracy_score(y, pred)) if two else None,
            "macro_precision": float(mp), "macro_recall": float(mr), "macro_f1": float(mf),
            "roc_auc": float(roc_auc_score(y, p)) if two else None,
            "pr_auc": float(average_precision_score(y, p)) if two else None,
            "confusion_matrix": {"labels": [0, 1], "matrix": confusion_matrix(y, pred, labels=[0, 1]).tolist()},
            "per_class": {str(c): {"precision": float(pr[c]), "recall": float(rc[c]), "f1": float(f1[c]), "support": int(sup[c])} for c in (0, 1)},
            "auc_note": None if two else "ROC-AUC/PR-AUC undefined: only one class present"}
