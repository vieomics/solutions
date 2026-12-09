"""Pipeline components shared by training and figure scripts.

Keeping `CorrelationPruner` in an importable module (rather than in the
`__main__` script) lets `joblib` reload the fitted pipeline in another process.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import rankdata
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.pipeline import Pipeline
from xgboost import XGBClassifier

SEED = 2025
K_BEST = 500
CORR_THRESHOLD = 0.7

PARAM_GRID = {
    "classifier__n_estimators": [300, 1000],
    "classifier__max_depth": [3],
    "classifier__learning_rate": [0.1],
}


class CorrelationPruner(BaseEstimator, TransformerMixin):
    """Greedy removal of features with |Spearman r| >= threshold.

    The authors' code removed only positive correlations (r >= 0.7).  We use
    the absolute value, because strongly anti-correlated features are just as
    redundant for a tree model.
    """

    def __init__(self, threshold: float = 0.7):
        self.threshold = threshold

    def fit(self, X, y=None):
        values = np.asarray(X, dtype=float)
        # Spearman = Pearson on column ranks.  numpy's corrcoef is much faster
        # than pandas' pairwise implementation for ~4,000 columns.
        ranks = np.apply_along_axis(rankdata, 0, values)
        with np.errstate(invalid="ignore", divide="ignore"):
            corr = np.corrcoef(ranks, rowvar=False)
        corr = np.nan_to_num(np.abs(corr), nan=0.0, posinf=0.0, neginf=0.0)
        if corr.ndim == 0:
            corr = np.array([[1.0]])
        keep = np.ones(corr.shape[0], dtype=bool)
        for i in range(corr.shape[0]):
            if not keep[i]:
                continue
            redundant = np.flatnonzero(corr[i] >= self.threshold)
            redundant = redundant[redundant > i]
            keep[redundant] = False
        self.support_ = keep
        self.n_features_in_ = values.shape[1]
        return self

    def transform(self, X):
        return np.asarray(X)[:, self.support_]

    def get_feature_names_out(self, input_features=None):
        if input_features is None:
            return np.arange(self.support_.sum()).astype(str)
        return np.asarray(input_features, dtype=object)[self.support_]


def make_pipeline(random_state: int = SEED) -> Pipeline:
    return Pipeline(
        steps=[
            ("prune", CorrelationPruner(threshold=CORR_THRESHOLD)),
            ("select", SelectKBest(score_func=f_classif, k=K_BEST)),
            (
                "classifier",
                XGBClassifier(
                    objective="binary:logistic",
                    random_state=random_state,
                    n_jobs=1,
                ),
            ),
        ]
    )


def selected_names(model: Pipeline, all_names: list[str]) -> list[str]:
    prune = model.named_steps["prune"]
    select = model.named_steps["select"]
    names = np.asarray(all_names, dtype=object)[prune.support_]
    return names[select.get_support()].tolist()
