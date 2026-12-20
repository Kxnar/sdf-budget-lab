"""Trial-level diagnostics for validation of fixed menus."""

import numpy as np
from verification import require


def choose(scores, sizes):
    a = np.asarray(scores, dtype=float)
    sizes = np.asarray(sizes)
    require(a.ndim == 2 and a.size and np.isfinite(a).all() and (a >= 0).all(), "Invalid MAEs")
    require(
        sizes.shape == (a.shape[1],) and (sizes > 0).all() and np.isfinite(sizes).all(),
        "Invalid sizes",
    )
    order = np.argsort(sizes, kind="stable")
    return order[a[:, order].argmin(axis=1)]


def variance_pseudo(scores):
    """Jackknife pseudovalues of mean field variance, one per randomisation."""
    n = len(scores)
    require(n >= 3, "At least three randomisations required")
    squared = ((scores - scores.mean(axis=0)) ** 2).mean(axis=1)
    variance = squared.sum() / (n - 1)
    # Removing a row moves the mean in every field.
    omitted = (squared.sum() - n / (n - 1) * squared) / (n - 2)
    return n * variance - (n - 1) * omitted


def se(values):
    return float(np.std(values, ddof=1) / np.sqrt(len(values)))


def compare(scores, baseline, sizes, reference, *, paired):
    """Reference rows are per-point absolute errors, columns are fields."""
    require(
        reference.ndim == 2
        and len(reference) > 1
        and reference.shape[1] == len(sizes)
        and np.isfinite(reference).all()
        and (reference >= 0).all(),
        "Invalid reference",
    )
    chosen = choose(scores, sizes)
    other = choose(baseline, sizes)
    require(not paired or len(chosen) == len(other), "Unpaired trials")
    means = reference.mean(axis=0)
    regret = means - means.min()
    delta = np.bincount(chosen, minlength=len(sizes)) / len(chosen) - np.bincount(
        other, minlength=len(sizes)
    ) / len(other)
    # The common hindsight minimum cancels in this contrast.
    reference_se = se((reference * delta).sum(axis=1))

    def contrast(a, b):
        uncertainty = se(a - b) if paired else np.hypot(se(a), se(b))
        return a.mean() - b.mean(), uncertainty

    pseudo = variance_pseudo(scores)
    dv, dv_se = contrast(pseudo, variance_pseudo(baseline))
    dr, dr_se = contrast(regret[chosen], regret[other])
    return dict(
        variance=pseudo.mean(),
        bias=(scores - means).mean(),
        mse=((scores - means) ** 2).mean(),
        regret=regret[chosen].mean(),
        variance_delta=dv,
        variance_trial_se=dv_se,
        regret_delta=dr,
        regret_trial_se=dr_se,
        regret_reference_se=reference_se,
    )


def aggregate(cases):
    """Equal fixed-case weights and independent randomisation streams across cases."""
    result = {}
    for key in cases[0]:
        values = [case[key] for case in cases]
        result[key] = (
            np.linalg.norm(values) / len(values) if key.endswith("_se") else np.mean(values)
        )
    result["rmse"] = np.sqrt(result.pop("mse"))
    return result
