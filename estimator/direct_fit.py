"""Whole-target absolute-deviation estimates and a confidence bound for unknown reads."""
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from scipy.stats import beta


def counts(references, target):
    r = np.asarray(references, dtype=float)
    y = np.asarray(target, dtype=float)
    if r.ndim != 2 or y.ndim != 1 or r.shape[1] != y.size or not len(r):
        raise ValueError("Supply a source-by-taxon matrix and an aligned target vector.")
    for values in (r, y):
        if not np.all(np.isfinite(values) & (values >= 0) & (values == np.floor(values))):
            raise ValueError("Read counts must be nonnegative integers.")
    if y.sum() == 0 or np.any(r.sum(axis=1) == 0):
        raise ValueError("Every library must have positive depth.")
    return r, y


def fit(references, target, standardized=False):
    """One optimum of the absolute-deviation objective on the sub-simplex."""
    r, y = counts(references, target)
    # Outside-reference taxa add a constant to the unweighted objective.
    present = r.any(axis=0)
    p = r[:, present] / r.sum(axis=1, keepdims=True)
    q = y[present] / y.sum()
    if standardized:
        scale = np.sqrt(p.mean(axis=0))
        p = p / scale
        q = q / scale
    k, n = p.shape
    # The dual linear program has only k inequality rows. Its shadow prices
    # are the primal source fractions, even with thousands of observed taxa.
    matrix = sparse.hstack((sparse.csr_matrix(p), -np.ones((k, 1))), format="csc")
    solution = linprog(np.r_[-q, 1.], A_ub=matrix, b_ub=np.zeros(k),
                       bounds=[(-1., 1.)] * n + [(0., None)], method="highs")
    if not solution.success:
        raise RuntimeError(solution.message)
    named = np.maximum(-solution.ineqlin.marginals, 0.)
    if named.sum() > 1 + 1e-8:
        raise RuntimeError("Invalid source total from linear program.")
    named /= max(1., named.sum())
    return np.r_[named, max(0., 1. - named.sum())]


def unknown_lower_bound(references, target, confidence=0.95, seed=407):
    """Simultaneous one-sided binomial bound, with discovery in reference reads only."""
    r, y = counts(references, target)
    if not 0 < confidence < 1:
        raise ValueError("Confidence must lie strictly between zero and one.")
    r = r.astype(np.int64)
    n = r.sum(axis=1)
    if np.any(n < 2):
        return 0.  # Such a source cannot be validated independently.
    rng = np.random.default_rng(seed)
    discovery = np.zeros_like(r)
    for j, row in enumerate(r):
        active = row > 0
        discovery[j, active] = rng.multivariate_hypergeometric(row[active], n[j] // 2)
    outside = ~discovery.any(axis=0)
    # All reads in these taxa are necessarily in the validation part.
    missed = r[:, outside].sum(axis=1)
    validation = n - n // 2
    tail = (1. - confidence) / (len(r) + 1)
    upper = np.ones(len(r))
    interior = missed < validation
    upper[interior] = beta.isf(tail, missed[interior] + 1, validation[interior] - missed[interior])
    observed = y[outside].sum()
    lower = beta.ppf(tail, observed, y.sum() - observed + 1) if observed else 0.
    worst = upper.max()
    return max(0., (lower - worst) / (1. - worst)) if worst < 1 else 0.


def main():
    import argparse
    import pandas as pd

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts", help="Tab-separated count matrix with taxa in rows and samples in columns")
    parser.add_argument("metadata", help="Tab-separated SampleID and SourceSink columns")
    parser.add_argument("output", help="Fraction estimates and a separate 95% lower bound on unknown")
    args = parser.parse_args()
    table = pd.read_csv(args.counts, sep="\t", index_col=0)
    meta = pd.read_csv(args.metadata, sep="\t", dtype=str).set_index("SampleID", verify_integrity=True)
    if (not table.index.is_unique or set(table.columns) != set(meta.index)
            or not meta.SourceSink.isin(["Source", "Sink"]).all()):
        raise ValueError("Provide aligned unique sample and taxon identifiers and Source/Sink roles.")
    refs = meta.index[meta.SourceSink == "Source"]
    sinks = meta.index[meta.SourceSink == "Sink"]
    if refs.empty or sinks.empty or set(refs) & {"Unknown", "Unknown_lower95"}:
        raise ValueError("Supply named references and targets. Unknown and Unknown_lower95 are reserved.")
    r = table[refs].to_numpy().T
    rows = []
    for sink in sinks:
        y = table[sink].to_numpy()
        rows.append(np.r_[fit(r, y), unknown_lower_bound(r, y)])
    pd.DataFrame(rows, index=sinks, columns=[*refs, "Unknown", "Unknown_lower95"]).to_csv(args.output, sep="\t")


if __name__ == "__main__":
    main()
