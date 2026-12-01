"""Shared helpers for the Python competitors (called from R via reticulate)."""
import random

import numpy as np
import torch
from sklearn.model_selection import train_test_split


def set_seed(seed):
    seed = int(seed)
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def pick_device(device="auto"):
    if device != "auto":
        return device
    if torch.cuda.is_available():
        return "cuda"
    if getattr(torch.backends, "mps", None) is not None and torch.backends.mps.is_available():
        return "mps"
    return "cpu"


def as_xy(X, y=None):
    X = np.ascontiguousarray(np.asarray(X, dtype=np.float32))
    if y is None:
        return X
    return X, np.asarray(y).astype(np.int64).ravel()


def train_val_split(X, y, val_size, seed):
    """Stratified split of the training fold into a fitting part and a validation part
    used only for early stopping / model selection. Falls back to an unstratified split
    when a class is too small to stratify."""
    try:
        return train_test_split(X, y, test_size=val_size, random_state=int(seed), stratify=y)
    except ValueError:
        return train_test_split(X, y, test_size=val_size, random_state=int(seed))


def val_score(metric, y, p):
    """Higher is better."""
    from sklearn.metrics import accuracy_score, log_loss, roc_auc_score
    p = np.clip(p, 1e-7, 1 - 1e-7)
    if metric == "accuracy":
        return accuracy_score(y, (p >= 0.5).astype(int))
    if metric == "auc":
        return roc_auc_score(y, p) if len(np.unique(y)) == 2 else -log_loss(y, p, labels=[0, 1])
    if metric == "logloss":
        return -log_loss(y, p, labels=[0, 1])
    raise ValueError("Unknown validation metric: " + metric)
