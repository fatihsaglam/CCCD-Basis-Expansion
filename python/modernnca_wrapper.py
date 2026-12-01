"""ModernNCA (Ye, Yin, Zhan & Chao, ICLR 2025) for binary classification.

Uses the authors' model class from TALENT (TALENT/model/models/modernNCA.py) and its
default configuration (TALENT/configs/default/modernNCA.json). The training loop mirrors
TALENT's ModernNCAMethod: AdamW, mini-batches whose neighbour candidates are the remaining
training points, NLL loss, standard scaling, batch size 1024, at most 200 epochs and early
stopping after 20 epochs without validation improvement (TALENT selects on accuracy).
Differences: float32 instead of float64 (needed for Apple MPS) and the validation set is a
stratified split of the training fold.
"""
import copy
import json
import os

import numpy as np
import torch
import torch.nn.functional as F
from sklearn.preprocessing import StandardScaler

from common import as_xy, pick_device, set_seed, train_val_split, val_score


def _default_config(talent_root):
    path = os.path.join(talent_root, "TALENT", "configs", "default", "modernNCA.json")
    with open(path) as f:
        return json.load(f)["modernNCA"]


def _logprob(model, x, cand_x, cand_y, batch_size):
    out = []
    with torch.no_grad():
        for i in range(0, x.shape[0], batch_size):
            out.append(model(x=x[i:i + batch_size], y=None, candidate_x=cand_x,
                             candidate_y=cand_y, is_train=False))
    return torch.cat(out, 0)


def fit(X, y, talent_root, seed=0, max_epoch=200, batch_size=1024, patience=20,
        val_size=0.2, val_metric="accuracy", device="auto", config=None, verbose=False):
    import sys
    if talent_root not in sys.path:
        sys.path.insert(0, talent_root)
    from TALENT.model.models.modernNCA import ModernNCA

    set_seed(seed)
    dev = pick_device(device)
    cfg = copy.deepcopy(config) if config is not None else _default_config(talent_root)

    X, y = as_xy(X, y)
    Xtr, Xva, ytr, yva = train_val_split(X, y, val_size, seed)
    scaler = StandardScaler().fit(Xtr)
    Ntr = torch.tensor(scaler.transform(Xtr), dtype=torch.float32, device=dev)
    Nva = torch.tensor(scaler.transform(Xva), dtype=torch.float32, device=dev)
    Ytr = torch.tensor(ytr, dtype=torch.long, device=dev)

    p = X.shape[1]
    model = ModernNCA(d_in=p, d_num=p, d_out=2, **cfg["model"]).to(dev).float()
    opt = torch.optim.AdamW(model.parameters(), lr=cfg["training"]["lr"],
                            weight_decay=cfg["training"]["weight_decay"])

    n = Ntr.shape[0]
    all_idx = torch.arange(n, device=dev)
    best, best_state, wait = -np.inf, None, 0
    for epoch in range(int(max_epoch)):
        model.train()
        for idx in torch.randperm(n, device=dev).split(int(batch_size)):
            cand = all_idx[~torch.isin(all_idx, idx)]
            if cand.numel() == 0:      # tiny data: whole set in one batch
                cand = all_idx
            logp = model(x=Ntr[idx], y=Ytr[idx], candidate_x=Ntr[cand],
                         candidate_y=Ytr[cand], is_train=True)
            loss = F.nll_loss(logp, Ytr[idx])
            opt.zero_grad()
            loss.backward()
            opt.step()
        model.eval()
        pva = _logprob(model, Nva, Ntr, Ytr, int(batch_size))[:, 1].exp().cpu().numpy()
        score = val_score(val_metric, yva, pva)
        if verbose:
            print(f"epoch {epoch} val {val_metric} {score:.4f}")
        if score >= best or best_state is None:
            best, best_state, wait = score, copy.deepcopy(model.state_dict()), 0
        else:
            wait += 1
            if wait > patience:
                break
    model.load_state_dict(best_state)
    model.eval()
    return {"model": model, "scaler": scaler, "Ntr": Ntr, "Ytr": Ytr,
            "batch_size": int(batch_size), "best_val": float(best), "epochs": epoch + 1}


def predict_proba(obj, X):
    X = as_xy(X)
    dev = obj["Ntr"].device
    N = torch.tensor(obj["scaler"].transform(X), dtype=torch.float32, device=dev)
    lp = _logprob(obj["model"], N, obj["Ntr"], obj["Ytr"], obj["batch_size"])
    return lp[:, 1].exp().cpu().numpy().astype(np.float64)
