from __future__ import annotations
import copy
import numpy as np
import torch
import torch.nn.functional as F

from src.common import set_seed, software_versions, utc_now
from src.dataset.path_dataset import PathDataset, collate, feature_dims
from src.models.path_gnn import PathGNN, to_device

try:
    from tqdm import tqdm
except Exception:  # tqdm optional: training still works without a progress bar
    tqdm = None


def get_device(prefer="auto"):
    if prefer == "cpu":
        return torch.device("cpu")
    return torch.device("cuda" if torch.cuda.is_available() else "cpu")


def make_model(cfg: dict, cancer_vocab=()) -> PathGNN:
    m = cfg["model"]
    return PathGNN(**feature_dims(cancer_vocab), hidden_dim=m["hidden_dim"], num_layers=m["num_layers"],
                   dropout=m["dropout"], relation_specific=m["relation_specific"])


def loader(samples, batch_size, shuffle, seed, ablation=None):
    g = torch.Generator(); g.manual_seed(seed)
    return torch.utils.data.DataLoader(PathDataset(samples, ablation), batch_size=batch_size, shuffle=shuffle,
                                       collate_fn=collate, generator=g)


def pos_weight_from(labels) -> torch.Tensor:
    y = np.asarray(labels); pos = max(int((y == 1).sum()), 1); neg = max(int((y == 0).sum()), 1)
    return torch.tensor(neg / pos, dtype=torch.float32)


def run_epoch(model, dl, device, pos_weight, opt=None):
    train = opt is not None
    model.train(train); tot, n = 0.0, 0
    with torch.set_grad_enabled(train):
        for b in dl:
            b = to_device(b, device)
            logit = model(b)
            loss = F.binary_cross_entropy_with_logits(logit, b["label"].float(), pos_weight=pos_weight.to(device))
            if train:
                opt.zero_grad(); loss.backward(); opt.step()
            tot += float(loss.detach()) * b["num_graphs"]; n += b["num_graphs"]
    return tot / max(n, 1)


def train_model(train_s, val_s, cfg, ablation=None, cancer_vocab=(), device=None, verbose=False):
    """Returns (model_with_best_weights, history, info). Early stopping on validation loss."""
    t = cfg["training"]
    if int(t.get("epochs", 0)) < 1:
        raise ValueError(f"training.epochs must be >= 1 (got {t.get('epochs')!r})")
    set_seed(t["seed"]); device = device or get_device()
    _model_over = {}
    if (ablation or {}).get("no_relation"):
        _model_over["relation_specific"] = False
    if (ablation or {}).get("no_message_passing"):
        _model_over["num_layers"] = 0
    model = make_model({**cfg, "model": {**cfg["model"], **_model_over}}, cancer_vocab).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=t["lr"], weight_decay=t["weight_decay"])
    pw = pos_weight_from([s["label"] for s in train_s])
    tl = loader(train_s, t["batch_size"], True, t["seed"], ablation)
    vl = loader(val_s, t["batch_size"], False, t["seed"], ablation)
    best, best_state, bad, hist = float("inf"), None, 0, []
    epoch_iter = (tqdm(range(1, t["epochs"] + 1), total=t["epochs"], desc="Epochs", unit="epoch",
                       disable=not verbose) if tqdm is not None else range(1, t["epochs"] + 1))
    for ep in epoch_iter:
        trl = run_epoch(model, tl, device, pw, opt); vl_ = run_epoch(model, vl, device, pw)
        hist.append({"epoch": ep, "train_loss": trl, "val_loss": vl_})
        if tqdm is not None and verbose:
            epoch_iter.set_postfix_str(f"train {trl:.4f} val {vl_:.4f} best {min(best, vl_):.4f}")
        if verbose and ep % 10 == 0:
            msg = f"epoch {ep} train {trl:.4f} val {vl_:.4f}"
            tqdm.write(msg) if tqdm is not None else print(msg)
        if vl_ < best - 1e-6:
            best, best_state, bad = vl_, copy.deepcopy(model.state_dict()), 0
        else:
            bad += 1
            if bad >= t["patience"]:
                if tqdm is not None and verbose:
                    tqdm.write(f"early stopping at epoch {ep} (patience {t['patience']})")
                break
    if best_state is not None:
        model.load_state_dict(best_state)
    return model, hist, {"best_val_loss": best, "epochs_run": len(hist), "device": str(device),
                         "pos_weight": float(pw), "ablation": ablation}


@torch.no_grad()
def predict_samples(model, samples, device=None, ablation=None, batch_size=64, mc_samples=0, threshold=0.5):
    device = device or next(model.parameters()).device
    out = []
    for b in loader(samples, batch_size, False, 0, ablation):
        b = to_device(b, device)
        preds = model.predict(b, threshold, mc_samples)
        for p, lab in zip(preds, b["label"].tolist()):
            p["label"] = lab
        out += preds
    return out


def save_checkpoint(path, model, cfg, extra=None):
    torch.save({"state_dict": model.state_dict(), "model_config": model.cfg, "config": cfg,
                "software_versions": software_versions(), "saved_at": utc_now(), "extra": extra or {}}, path)


def load_checkpoint(path, device="cpu"):
    ck = torch.load(path, map_location=device, weights_only=False)
    model = PathGNN(**ck["model_config"]); model.load_state_dict(ck["state_dict"]); model.eval()
    return model, ck
