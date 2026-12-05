"""KAN (Liu et al., ICLR 2025) for binary classification with the authors' pykan package.

Network width [p, hidden, 1] with B-spline edge functions (grid, order k); the single output is
a logit trained with the logistic (BCE-with-logits) loss. Inputs are standardised on the
fitting part of the training fold. Training uses pykan's own fit() (LBFGS by default, with its
adaptive grid update; skipped if pykan's least-squares step fails) in blocks of `steps_per_check` steps; after each block the validation
loss is checked and the best state is kept.
"""
import contextlib
import copy
import os

import numpy as np
import torch
from sklearn.preprocessing import StandardScaler

from common import as_xy, set_seed, train_val_split, val_score


def fit(X, y, seed=0, hidden=8, grid=5, k=3, opt="LBFGS", steps=100, steps_per_check=10,
        lamb=0.0, lr=1.0, val_size=0.2, val_metric="logloss", device="cpu", verbose=False):
    from kan import KAN

    set_seed(seed)
    X, y = as_xy(X, y)
    Xtr, Xva, ytr, yva = train_val_split(X, y, val_size, seed)
    scaler = StandardScaler().fit(Xtr)
    to_t = lambda a: torch.tensor(a, dtype=torch.float32, device=device)
    data = {"train_input": to_t(scaler.transform(Xtr)),
            "train_label": to_t(ytr.reshape(-1, 1).astype(np.float32)),
            "test_input": to_t(scaler.transform(Xva)),
            "test_label": to_t(yva.reshape(-1, 1).astype(np.float32))}

    width = [X.shape[1], int(hidden), 1] if int(hidden) > 0 else [X.shape[1], 1]
    loss_fn = torch.nn.BCEWithLogitsLoss()

    def train(opt, lr, grid_update=True):
        model = KAN(width=width, grid=int(grid), k=int(k), seed=int(seed), device=device,
                    auto_save=False, save_act=lamb > 0)
        best, best_state, done = -np.inf, None, 0
        while done < int(steps):
            block = min(int(steps_per_check), int(steps) - done)
            with open(os.devnull, "w") as devnull, \
                    contextlib.redirect_stdout(devnull), contextlib.redirect_stderr(devnull):
                model.fit(data, opt=opt, steps=block, lamb=lamb, lr=lr, loss_fn=loss_fn,
                          update_grid=grid_update and done == 0, log=10 ** 9)
            done += block
            with torch.no_grad():
                pva = torch.sigmoid(model(data["test_input"])).cpu().numpy().ravel()
            if not np.all(np.isfinite(pva)):   # diverged: keep the best state so far
                break
            score = val_score(val_metric, yva, pva)
            if verbose:
                print(f"{opt} step {done} val {val_metric} {score:.4f}")
            if score > best or best_state is None:
                best, best_state = score, copy.deepcopy(model.state_dict())
        if best_state is not None:
            model.load_state_dict(best_state)
        return model, best, best_state is not None

    def train_safe(opt, lr):
        # pykan's grid update solves a least-squares problem that can fail (e.g. a constant input
        # in the fold) and then raises UnboundLocalError; retrain without the grid update then.
        try:
            return train(opt, lr, True)
        except (UnboundLocalError, RuntimeError):
            return train(opt, lr, False)

    model, best, ok = train_safe(opt, lr)
    used = opt
    if not ok:   # diverged in the first block: retrain with Adam
        model, best, ok = train_safe("Adam", 1e-2)
        used = "Adam"
        if not ok:
            raise RuntimeError("KAN training diverged with both LBFGS and Adam.")
    return {"model": model, "scaler": scaler, "device": device, "best_val": float(best),
            "optimizer": used}


def predict_proba(obj, X):
    Xs = torch.tensor(obj["scaler"].transform(as_xy(X)), dtype=torch.float32, device=obj["device"])
    with torch.no_grad():
        return torch.sigmoid(obj["model"](Xs)).cpu().numpy().ravel().astype(np.float64)
