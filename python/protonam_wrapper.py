"""ProtoNAM (Xiong, Sinha & Zhang, ACM TKDD 2025) for binary classification.

Uses the authors' model class (ProtoNAM/src/model.py). The training loop mirrors their
Config.train_session: quantile preprocessing (OurPreprocessor: QuantileTransformer with
normal output), prototype initialisation from training percentiles, AdamW with cosine
annealing, the temperature schedule T = 1 / (1 + exp((epoch - max_epoch // 2) / tau)) during
training and T = 1e-8 at evaluation, and selection of the best epoch on validation AUC.
Defaults are the command-line defaults of their run.py (lr 1e-4, 50 epochs, batch 256,
h_dim 64, 8 prototypes, 4 layers, 2 predictor layers, tau 16, p = 1: no interactions).
The validation set is a stratified 20% split of the training fold, as in their code.
"""
import copy
import math
import sys
import types

import numpy as np
import torch
from sklearn.preprocessing import QuantileTransformer

from common import as_xy, pick_device, set_seed, train_val_split, val_score


def _fast_predict(self, clf, agg, z):
    """Equivalent to ProtoNAM.predict when p == 1 (mask = identity).

    The original builds z_comp of shape (batch, n_feat, n_feat, h_dim) in which only the block
    of feature c is non-zero in component c, flattens it and applies clf[0] (a Linear layer on
    n_feat * h_dim inputs). That equals applying, for each feature c, the slice of clf[0]'s weight
    that belongs to feature c, which costs O(n_feat * h_dim) instead of O(n_feat^2 * h_dim).
    """
    first = clf[0]
    W = first.weight.view(first.out_features, self.n_feat, self.h_dim)
    h = torch.einsum("bch,och->bco", z, W) + first.bias       # (batch, n_comp, out)
    res = clf[1:](h)
    res = self.dropout_output(res)
    loss = res.pow(2).mean()
    res = (res * agg.weight[0, None, :, None]).mean(-2) + agg.bias[None, :]
    return res.squeeze(-1), loss


def _logits(model, X, batch_size):
    out = []
    with torch.no_grad():
        for i in range(0, X.shape[0], batch_size):
            xb = X[i:i + batch_size]
            _, lg = model(xb, torch.zeros(xb.shape[0], device=xb.device), T=1e-8)
            out.append(lg.reshape(-1))
    return torch.cat(out, 0)


def fit(X, y, protonam_src, seed=0, lr=1e-4, max_epoch=50, batch_size=256, h_dim=64,
        n_proto=8, n_layers=4, n_layers_pred=2, tau=16.0, dropout=0.0, dropout_output=0.0,
        output_penalty=0.0, weight_decay=1e-8, p=1, batch_norm=False, val_size=0.2,
        val_metric="auc", device="auto", verbose=False):
    if protonam_src not in sys.path:
        sys.path.insert(0, protonam_src)
    from model import ProtoNAM

    set_seed(seed)
    dev = pick_device(device)
    X, y = as_xy(X, y)
    Xtr, Xva, ytr, yva = train_val_split(X, y, val_size, seed)

    qt = QuantileTransformer(output_distribution="normal", n_quantiles=min(2000, Xtr.shape[0]),
                             random_state=int(seed), copy=True).fit(Xtr)
    Xtr = qt.transform(Xtr).astype(np.float32)
    Xva = qt.transform(Xva).astype(np.float32)

    model = ProtoNAM("classification", Xtr.shape[1], int(h_dim), int(n_proto), int(n_layers), 1,
                     dropout=dropout, dropout_output=dropout_output, output_penalty=output_penalty,
                     p=int(p), n_layers_pred=int(n_layers_pred), batch_norm=bool(batch_norm))
    model.initialize(Xtr)
    if int(p) == 1:
        model.predict = types.MethodType(_fast_predict, model)
    model.to(dev)

    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer=opt, T_max=int(max_epoch))
    Xt = torch.tensor(Xtr, device=dev)
    Yt = torch.tensor(ytr, dtype=torch.float32, device=dev)
    Xv = torch.tensor(Xva, device=dev)

    best, best_state, best_epoch = -np.inf, None, 0
    n = Xt.shape[0]
    for epoch in range(int(max_epoch)):
        model.train()
        T = 1.0 / (1.0 + math.exp((epoch - int(max_epoch) // 2) / tau))
        for idx in torch.randperm(n, device=dev).split(int(batch_size)):
            loss, _ = model(Xt[idx], Yt[idx], T=T)
            loss = loss.mean()
            opt.zero_grad()
            loss.backward()
            opt.step()
        sched.step()
        model.eval()
        pva = torch.sigmoid(_logits(model, Xv, int(batch_size))).cpu().numpy()
        score = val_score(val_metric, yva, pva)
        if verbose:
            print(f"epoch {epoch} val {val_metric} {score:.4f}")
        if score > best or best_state is None:
            best, best_state, best_epoch = score, copy.deepcopy(model.state_dict()), epoch
    model.load_state_dict(best_state)
    model.eval()
    return {"model": model, "qt": qt, "device": dev, "batch_size": int(batch_size),
            "best_val": float(best), "best_epoch": best_epoch}


def predict_proba(obj, X):
    X = obj["qt"].transform(as_xy(X)).astype(np.float32)
    Xt = torch.tensor(X, device=obj["device"])
    return torch.sigmoid(_logits(obj["model"], Xt, obj["batch_size"])).cpu().numpy().astype(np.float64)
