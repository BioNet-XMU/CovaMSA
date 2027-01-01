"""Reproduce the paired T2DM scale comparison in Table S10 (Material S5)."""

import numpy as np

from covamsa_reference import bh_adjust, group_distance, set_indices_and_degrees


PRIMARY = 999
EXTENDED = 99_999
RIDGE = 1e-4
HEADINGS = [
    "Set ID", "Set name", "k", "Log squared Bures distance (dB²)", "Log p", "Log q",
    "Pooled-z squared Bures distance (dB²)", "Pooled-z p", "Pooled-z q", "q < 0.10 status",
    "Log p (99,999 permutations)", "Log q (99,999 permutations)",
    "Pooled-z p (99,999 permutations)", "Pooled-z q (99,999 permutations)",
    "q < 0.10 status (99,999 permutations)",
]


def _covariances(moments, size, k):
    """Recover unbiased covariance matrices from sums and cross-products."""
    sums = moments[:, :k]
    cross = moments[:, k:].reshape(-1, k, k)
    return (cross - sums[:, :, None] * sums[:, None, :] / size) / (size - 1)


def _distances(a, b):
    # For A = LLᵀ, LᵀBL has the same eigenvalues as sqrt(A) B sqrt(A).
    # This avoids forming two matrix square roots for every permutation.
    lower = np.linalg.cholesky(a)
    eigenvalues = np.linalg.eigvalsh(lower.swapaxes(1, 2) @ b @ lower)
    trace_root = np.sqrt(np.maximum(eigenvalues, 0)).sum(axis=1)
    return np.maximum(0, (a + b).trace(axis1=1, axis2=2) - 2 * trace_root)


def paired_p_values(logs, n_case, degrees, pooled_sd, observed, seed, checkpoints,
                    *, batch_size=2048):
    """Use one stream of case-index draws for both scales and all checkpoints.

    Rows in logs are cases followed by controls, in source order within group.
    Columns are the compounds of one set. Degrees and SDs stay fixed.
    """
    if batch_size < 1 or any(b <= a for a, b in zip((0, *checkpoints), checkpoints)):
        raise ValueError("Use a positive batch size and strictly increasing positive checkpoints.")
    n, k = logs.shape
    rng = np.random.Generator(np.random.PCG64(seed))
    # Pooled centering reduces cancellation without changing group covariances.
    x = logs - logs.mean(axis=0)
    products = (x[:, :, None] * x[:, None, :]).reshape(n, k * k)
    moments = np.column_stack((x, products))
    total = moments.sum(axis=0)
    # Scaling the columns by w scales their covariance by the outer product.
    factors = [np.outer(w, w) for w in (1 / degrees, 1 / degrees / pooled_sd)]
    ridge = RIDGE * np.eye(k)
    exceed = np.zeros(2, dtype=np.int64)
    completed = 0
    results = []
    for stop in checkpoints:
        while completed < stop:
            size = min(batch_size, stop - completed)
            membership = np.zeros((size, n))
            for row in membership:
                row[rng.permutation(n)[:n_case]] = 1
            case_moments = membership @ moments
            a = _covariances(case_moments, n_case, k)
            b = _covariances(total - case_moments, n - n_case, k)
            for scale, factor in enumerate(factors):
                distances = _distances(a * factor + ridge, b * factor + ridge)
                exceed[scale] += np.count_nonzero(distances >= observed[scale])
            completed += size
        results.append((1 + exceed) / (1 + stop))
    return np.array(results)


def status(log_q, z_q):
    return {
        (True, True): "Significant on both scales",
        (True, False): "Log scale only",
        (False, True): "Pooled z scale only",
        (False, False): "Not significant on either scale",
    }[log_q < 0.10, z_q < 0.10]


def table_s10(log_values, labels, pathways, names, *, extended=True):
    """Return the Table S10 columns and rows, computed from the cohort inputs."""
    case = labels == "D"
    n_case = int(case.sum())
    if n_case != 100 or (labels == "H").sum() != 200 or len(labels) != 300 or len(pathways) != 40:
        raise ValueError("Table S10 requires 100 T2DM cases, 200 controls and all 40 tested sets.")
    ordered = dict(sorted(pathways.items()))
    sets, degrees = set_indices_and_degrees(ordered, log_values.shape[1])
    pooled_sd = log_values.std(axis=0, ddof=1)
    if np.any(pooled_sd[degrees > 0] <= 0):
        raise ValueError("Pooled standardization requires positive SD for each tested compound.")
    centered = log_values - log_values.mean(axis=0)
    z_values = np.divide(centered, pooled_sd, out=np.zeros_like(centered), where=pooled_sd > 0)
    checkpoints = (PRIMARY, EXTENDED) if extended else (PRIMARY,)
    observed = np.empty((len(sets), 2))
    p = np.empty((len(checkpoints), 2, len(sets)))
    for seed, ids in enumerate(sets):
        ridge = RIDGE * np.eye(len(ids))
        # Use the reference statistic for both reported, unrounded distances.
        observed[seed] = [group_distance(x[:, ids] / degrees[ids], case, ridge)
                          for x in (log_values, z_values)]
        logs = log_values[:, ids]
        p[:, :, seed] = paired_p_values(
            np.vstack((logs[case], logs[~case])), n_case, degrees[ids], pooled_sd[ids],
            observed[seed], seed, checkpoints,
        )

    # Adjust across sets separately at each checkpoint and on each scale.
    q = np.array([[bh_adjust(values) for values in pair] for pair in p])
    rows = []
    for i, pid in enumerate(ordered):
        row = [pid, names[pid], len(sets[i])]
        for scale in range(2):
            row.extend([observed[i, scale], f"{p[0, scale, i]:.4f}", f"{q[0, scale, i]:.4f}"])
        row.append(status(*q[0, :, i]))
        if extended:
            for scale in range(2):
                row.extend([f"{p[1, scale, i]:.5f}", q[1, scale, i]])
            row.append(status(*q[1, :, i]))
        rows.append(row)
    return HEADINGS[:len(rows[0])], rows
