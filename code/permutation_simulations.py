"""Gaussian shift sweep and paired CovaMSA permutation studies (Materials S2–S3).

A job's stream is a function of its seed, condition ID, replicate and purpose.
Worker scheduling, subset selection and resuming do not change the draws.
"""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import tempfile

import numpy as np

B = 1999
SHIFTS = (0., .2, .5, .8, 1., 1.5, 2.)
SIZES = ((60, 60), (100, 200))
SWEEP, CHECK, VALIDATION, BOOTSTRAP, REPEAT = range(20270102, 20270107)
P = 6
BASE = .45 ** np.abs(np.subtract.outer(np.arange(P), np.arange(P)))
RIDGE = 1e-4 * np.eye(P)


def correlation_alternative():
    """Equations S3 and S4, including the rescaling after spectral truncation."""
    changed = BASE.copy()
    changed[[0, 1, 2, 3], [1, 0, 3, 2]] = -.45
    eigenvalues, vectors = np.linalg.eigh(changed)
    projected = (vectors * np.maximum(.15, eigenvalues)) @ vectors.T
    return projected / np.sqrt(np.outer(projected.diagonal(), projected.diagonal()))


CORRELATION = correlation_alternative()


@dataclass(frozen=True)
class Condition:
    seed: int
    index: int
    sizes: tuple
    n: int
    law: str = "Gaussian"
    effect: str = "null"
    strength: float = 0.

    @property
    def covariance(self):
        if self.effect == "variance":
            sd = np.ones(P)
            sd[:3] = np.sqrt(self.strength)
            return BASE * np.outer(sd, sd)
        if self.effect == "correlation":
            return (1 - self.strength) * BASE + self.strength * CORRELATION
        return BASE


def validation_designs():
    # The indices are part of the published randomization, including the
    # original 16 and 21 for the independent skewed-null replication.
    jobs = []
    for sizes in SIZES:
        jobs.append(Condition(VALIDATION, len(jobs), sizes, 10000))
        for effect, strength, n in (
            ("variance", 3., 2000), ("correlation", 1., 2000),
            ("variance", 1.5, 3000), ("variance", 2., 3000),
            ("correlation", .3, 3000), ("correlation", .5, 3000),
        ):
            jobs.append(Condition(VALIDATION, len(jobs), sizes, n, "Gaussian", effect, strength))
    for sizes in SIZES:
        for law in ("Heavy-tailed", "Right-skewed"):
            jobs.append(Condition(VALIDATION, len(jobs), sizes, 5000, law))
            jobs.append(Condition(VALIDATION, len(jobs), sizes, 2000, law, "correlation", .5))
        jobs.append(Condition(VALIDATION, len(jobs), sizes, 5000, "t(8) / Gaussian"))
    jobs.append(Condition(VALIDATION, 24, SIZES[1], 5000, "Gaussian / t(8)"))
    jobs.append(Condition(VALIDATION, 25, (20, 40), 5000))
    jobs.append(Condition(VALIDATION, 26, (170, 50), 5000))
    return tuple(jobs)


VALIDATIONS = validation_designs()
SWEEPS = tuple(Condition(SWEEP, i, sizes, 5000) for i, sizes in enumerate(SIZES))
CHECKS = tuple(Condition(CHECK, i, sizes, 20000) for i, sizes in enumerate(SIZES))
REPEATS = tuple(Condition(REPEAT, i, VALIDATIONS[i].sizes, 5000, "Right-skewed")
                for i in (16, 21))


def designs(mode):
    if mode == "figure_s2":
        return SWEEPS
    if mode == "table_s14":
        return SWEEPS + CHECKS + (VALIDATIONS[0], VALIDATIONS[7])
    if mode == "table_s15":
        return CHECKS + VALIDATIONS + REPEATS
    if mode == "calibration":
        return SWEEPS + CHECKS + VALIDATIONS + REPEATS
    raise ValueError(f"Unknown simulation mode: {mode}")


def sample(job, replicate):
    def stream(purpose):
        seq = np.random.SeedSequence([job.seed, job.index, replicate, purpose])
        return np.random.Generator(np.random.PCG64(seq))

    a, b = job.sizes
    rng = stream(0)
    x = rng.standard_normal((a + b, P))
    if job.law == "Right-skewed":
        x = np.expm1(.6 * x - .18) / np.sqrt(np.expm1(.36))
    elif job.law != "Gaussian":
        subset = {"Heavy-tailed": slice(None), "t(8) / Gaussian": slice(a),
                  "Gaussian / t(8)": slice(a, None)}[job.law]
        x[subset] *= np.sqrt(6 / rng.chisquare(8, size=(len(x[subset]), 1)))
    x[:a] = x[:a] @ np.linalg.cholesky(job.covariance).T
    x[a:] = x[a:] @ np.linalg.cholesky(BASE).T
    mask = np.empty((B + 1, len(x)), bool)
    mask[0] = np.arange(len(x)) < a
    stream(1).permuted(np.broadcast_to(mask[0], (B, len(x))), axis=1, out=mask[1:])
    return x, mask


def _covariance_terms(products, size):
    # Joint covariance of the six features and the original case indicator u.
    q = P + 1
    sums = products[:, :q]
    cross = products[:, q:].reshape(-1, q, q)
    cov = (cross - sums[:, :, None] * sums[:, None, :] / size) / (size - 1)
    return cov[:, :P, :P] + RIDGE, cov[:, :P, P:], cov[:, P:, P:]


def _moved(terms, h):
    # Cov(X + u h') within a reassigned group, with its own estimated mean.
    xx, xu, uu = terms
    if h is None:
        return xx
    cross = xu * h
    return xx + cross + cross.swapaxes(-1, -2) + uu * np.outer(h, h)


def scores(x, mask, sweep):
    """Row zero of mask is observed. Columns in the result follow mask rows.

    The centered contrast is equivalent to translating the original cases by
    mean(control) - mean(case). A common translation cancels in every assignment.
    """
    z = np.column_stack((x, mask[0]))
    products = np.column_stack((z, (z[:, :, None] * z[:, None, :]).reshape(len(x), -1)))
    case_products = mask.astype(float) @ products
    a = int(mask[0].sum())
    case = _covariance_terms(case_products, a)
    control = _covariance_terms(products.sum(0) - case_products, len(x) - a)
    if sweep:
        shifts = [np.full(P, s) for s in SHIFTS]
    else:
        shifts = [None, np.full(P, .8), x[~mask[0]].mean(0) - x[mask[0]].mean(0)]
    result = np.empty((len(shifts), len(mask)))
    for j, h in enumerate(shifts):
        left, right = _moved(case, h), _moved(control, h)
        # For A=LL', L'BL and sqrt(A) B sqrt(A) have the same eigenvalues.
        root = np.linalg.cholesky(left)
        eig = np.linalg.eigvalsh(root.swapaxes(-1, -2) @ right @ root)
        tr = left.trace(axis1=1, axis2=2) + right.trace(axis1=1, axis2=2)
        result[j] = np.maximum(0, tr - 2 * np.sqrt(np.maximum(eig, 0)).sum(-1))
    return result


def replicate(job, i):
    sweep = job.seed == SWEEP
    t = scores(*sample(job, i), sweep)
    observed, perm = t[:, 0], t[:, 1:]
    if np.ptp(observed) > 1e-9 or not np.isfinite(t).all():
        raise ArithmeticError(f"Invalid distances for {job}, replicate {i}")
    exceedances = (perm >= observed[:, None]).sum(1)
    if not sweep:
        # Columns: original shift 0, original shift 0.8, centered (both shifts).
        return exceedances.astype(np.int16)
    return np.column_stack((exceedances, observed, perm.mean(1),
                            np.quantile(perm, .95, axis=1, method="linear")))


def _block(task):
    job, start, stop, folder = task
    shape = (stop - start, 7, 4) if job.seed == SWEEP else (stop - start, 3)
    path = folder / f"{job.seed}_{job.index}_{start}_{stop}.npy"
    if path.is_file():
        values = np.load(path, allow_pickle=False)
    else:
        values = np.stack([replicate(job, i) for i in range(start, stop)])
        with tempfile.NamedTemporaryFile(dir=folder, delete=False) as f:
            np.save(f, values, allow_pickle=False)
        Path(f.name).replace(path)
    counts = values[:, :, 0] if job.seed == SWEEP else values
    if (values.shape != shape or not np.isfinite(values).all() or
            np.any((counts < 0) | (counts > B) | (counts % 1 != 0))):
        raise ValueError(f"Invalid simulation block: {path}")
    return job, start, values


def simulate(mode, workers, cache=None):
    """Run all replicates from seeds, optionally reusing completed 50-row blocks."""
    jobs = designs(mode)
    total = sum(job.n for job in jobs)
    digest = sha256(Path(__file__).read_bytes() + np.__version__.encode()).hexdigest()[:16]
    data = {}
    with tempfile.TemporaryDirectory() as tmp:
        folder = (Path(cache) if cache is not None else Path(tmp)) / digest
        folder.mkdir(exist_ok=True, parents=True)
        tasks = ((job, i, min(job.n, i + 50), folder)
                 for job in jobs for i in range(0, job.n, 50))
        done = 0
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for job, start, block in pool.map(_block, tasks):
                if start == 0:
                    data[job] = np.empty((job.n, *block.shape[1:]), dtype=block.dtype)
                data[job][start:start + len(block)] = block
                done += len(block)
                if done % 5000 == 0 or done == total:
                    print(f"Simulated {done:,}/{total:,} datasets", flush=True)
    return data
