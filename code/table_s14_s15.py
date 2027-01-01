"""Summarize permutation experiments into the five panels of Tables S14 and S15."""
from math import isclose, sqrt

import numpy as np

from permutation_simulations import (
    B, BOOTSTRAP, CHECKS, REPEATS, SHIFTS, SIZES, SWEEPS, VALIDATIONS,
)

# Four historical counts are comparator inputs, not reruns of Table S2. Its
# original random seed is unavailable. Each row has 2,000 replicates.
# Within design: (cell, count) at 0 SD, then at 0.8 SD.
S2_REFERENCE = ((("D3", 97), ("D4", 55)), (("D8", 90), ("D9", 55)))
N_BOOT = 2000
S14_BASE = ("Cases / controls", "Shift (SD)", "Replicates", "Rejections",
            "Rejection rate", "Wilson 95% lower", "Wilson 95% upper")
CALIBRATION_COLUMNS = (
    "Cases / controls", "Case / control distributions", "Series", "Shift (SD)",
    "Replicates", "Original rejections", "Original rate", "Original 95% lower",
    "Original 95% upper", "Centered rejections", "Centered rate",
    "Centered 95% lower", "Centered 95% upper", "Difference (pp)",
)
# The header row is followed by the indicated number of data rows in the workbook.
PANELS = {
    "S14A": (4, 14, S14_BASE + ("Mean observed T", "Mean permuted T",
                                "Mean permutation P95", "Change in P95 (%)", "Rate change (pp)")),
    "S14B": (22, 16, S14_BASE + ("Simulation series", "Seed", "Reference rate",
                                 "Difference from S2 (pp)", "S2 cell")),
    "S15A": (5, 16, CALIBRATION_COLUMNS),
    "S15B": (24, 32, (
        "Cases / controls", "Distribution and effect", "Shift (SD)", "Replicates",
        "Original rejections", "Original power", "Centered rejections", "Centered power",
        "Power difference (pp)", "Matched original power", "Matched centered power",
        "Matched difference (pp)", "Matched 95% lower (pp)", "Matched 95% upper (pp)",
    )),
    "S15C": (61, 22, CALIBRATION_COLUMNS),
}


def _group(sizes):
    return f"{sizes[0]}/{sizes[1]}"


def rejected(exceedances):
    """Strict plus-one p < 0.05, including ties in the exceedance count."""
    return (1 + exceedances) / (B + 1) < .05


def _rate(k, n):
    """Count, proportion and limits of the pointwise Wilson 95% interval."""
    p = k / n
    z = 1.959963984540054
    a = z ** 2 / n
    radius = z * sqrt((p * (1 - p) + a / 4) / n)
    return k, p, max(0., (p + a / 2 - radius) / (1 + a)), min(1., (p + a / 2 + radius) / (1 + a))


def shift_rows(data):
    """Table S14A, also the sole source for both panels of Figure S2."""
    rows = []
    for job in SWEEPS:
        v = data[job]
        counts = rejected(v[:, :, 0]).sum(0)
        # One percentile per replicate. Never pool the 1,999 permutation draws.
        mean_t, mean_perm, p95 = v[:, :, 1:].mean(0).T
        for j, shift in enumerate(SHIFTS):
            estimates = _rate(int(counts[j]), len(v))
            rows.append((_group(job.sizes), shift, len(v), *estimates, mean_t[j],
                         mean_perm[j], p95[j], p95[j] / p95[0] - 1,
                         100 * (estimates[1] - counts[0] / len(v))))
    return rows


def check_rows(data, sweep_rows):
    paired = {(r[0], r[1]): (r[2], r[3]) for r in sweep_rows}
    rows = []
    for d, sizes in enumerate(SIZES):
        group = _group(sizes)
        series = (CHECKS[d], VALIDATIONS[7 * d])
        for j, shift in enumerate((0., .8)):
            cell, original = S2_REFERENCE[d][j]
            reference = original / 2000
            estimates = [
                ("Table S2", "n.a.", 2000, original),
                ("Seven shifts", SWEEPS[d].seed, *paired[group, shift]),
            ]
            for label, job in zip(("First check", "Second check"), series, strict=True):
                k = int(rejected(data[job][:, j]).sum())
                estimates.append((label, job.seed, len(data[job]), k))
            for name, seed, n, k in estimates:
                rows.append((group, shift, n, *_rate(k, n), name, seed, reference,
                             100 * (k / n - reference), f"Table S2!{cell}"))
    return rows


def _calibration(job, series, counts):
    law = {"Gaussian": "Gaussian / Gaussian", "Heavy-tailed": "t(8) / t(8)",
           "Right-skewed": "Right skew / right skew"}.get(job.law, job.law)
    hits = rejected(counts).sum(0)
    n = len(counts)
    centered = _rate(int(hits[2]), n)
    for j, shift in enumerate((0., .8)):
        raw = _rate(int(hits[j]), n)
        yield (_group(job.sizes), law, series, shift, n, *raw, *centered,
               100 * (centered[1] - raw[1]))


def _two_batches(data, first, second, names):
    yield from _calibration(first, names[0], data[first])
    yield from _calibration(second, names[1], data[second])
    pooled = np.concatenate((data[first], data[second]))
    yield from _calibration(first, "Combined", pooled)


def gaussian_rows(data):
    rows = []
    for i, check in enumerate(CHECKS):
        rows.extend(_two_batches(data, check, VALIDATIONS[i * 7], ("First check", "Second check")))
    for job in VALIDATIONS[25:27]:
        rows.extend(_calibration(job, "Validation", data[job]))
    return rows


def stress_rows(data):
    rows = []
    for repeat in REPEATS:
        rows.extend(_two_batches(data, VALIDATIONS[repeat.index], repeat, ("Validation", "Replication")))
    for i in (14, 19, 18, 23, 24):
        rows.extend(_calibration(VALIDATIONS[i], "Validation", data[VALIDATIONS[i]]))
    return rows


def boundary(null):
    """An independent 5% operating point per column, with fractional weight at ties."""
    if len(null) % 20:
        raise ValueError("Calibration sample size must be a multiple of 20.")
    goal = len(null) // 20
    thresholds = np.empty(3, int)
    weights = np.empty(3)
    for j in range(3):
        freq = np.bincount(null[:, j], minlength=B + 1)
        cum = freq.cumsum()
        k = np.searchsorted(cum, goal)
        thresholds[j] = k
        weights[j] = 1 - (cum[k] - goal) / freq[k]
    return thresholds, weights


def matched_rates(counts, k, w):
    return np.mean((counts < k) + (counts == k) * w, axis=0)


def _bootstrap_boundaries(null, null_id):
    rng = np.random.Generator(np.random.PCG64([BOOTSTRAP, null_id, 0]))
    limits = np.empty((N_BOOT, 3), dtype=int)
    weights = np.empty((N_BOOT, 3))
    for i in range(N_BOOT):
        sample = null[rng.integers(len(null), size=len(null))]
        limits[i], weights[i] = boundary(sample)
    return limits, weights


def _bootstrap_power(alt, alt_id, limits, weights):
    rng = np.random.Generator(np.random.PCG64([BOOTSTRAP, alt_id, 1]))
    out = np.empty_like(weights)
    for i in range(N_BOOT):
        sample = alt[rng.integers(len(alt), size=len(alt))]
        out[i] = matched_rates(sample, limits[i], weights[i])
    return out


def power_rows(data):
    # Bootstrap stream IDs for the two independent Gaussian checks are the
    # corresponding validation null IDs (0 and 7). No alternative enters its null.
    batches = [(CHECKS[0], 0, range(1, 7)), (CHECKS[1], 7, range(8, 14))]
    batches.extend((VALIDATIONS[i], i, [i + 1]) for i in (14, 16, 19, 21))
    rows = []
    for null_job, null_id, alt_ids in batches:
        null = data[null_job]
        cut = boundary(null)
        if not np.allclose(matched_rates(null, *cut), .05, rtol=0, atol=1e-12):
            raise ArithmeticError("Failed to match empirical false-positive rates.")
        boot = _bootstrap_boundaries(null, null_id)
        for alt_id in alt_ids:
            job = VALIDATIONS[alt_id]
            alt = data[job]
            effect = (f"variance × {job.strength:g}" if job.effect == "variance"
                      else f"corr. {job.strength:.0%}")
            label = f"{job.law} {effect}"
            hits = rejected(alt).sum(0)
            power = matched_rates(alt, *cut)
            sampled = _bootstrap_power(alt, alt_id, *boot)
            # The source analysis stored matched percentages to eight decimals.
            # S15B then divides by 100 and takes differences of these rates.
            matched = [round(float(p * 100), 8) / 100 for p in power]
            for j, shift in enumerate((0., .8)):
                low, high = np.quantile(sampled[:, 2] - sampled[:, j], [.025, .975])
                raw, centered = int(hits[j]), int(hits[2])
                rows.append((_group(job.sizes), label, shift, len(alt),
                             raw, raw / len(alt), centered, centered / len(alt),
                             100 * (centered / len(alt) - raw / len(alt)),
                             matched[j], matched[2], 100 * (matched[2] - matched[j]),
                             round(float(100 * low), 8), round(float(100 * high), 8)))
    return rows


def tables(data, mode):
    panels = {}
    if mode in ("calibration", "table_s14", "figure_s2"):
        panels["S14A"] = shift_rows(data)
        if mode != "figure_s2":
            panels["S14B"] = check_rows(data, panels["S14A"])
    if mode in ("calibration", "table_s15"):
        panels.update(S15A=gaussian_rows(data), S15B=power_rows(data), S15C=stress_rows(data))
    for name, rows in panels.items():
        _, count, labels = PANELS[name]
        if len(rows) != count or any(len(r) != len(labels) for r in rows):
            raise ValueError(f"Incomplete Table {name}.")
    return panels


def check_workbook(panels, path):
    """Optional read-only check. The workbook never supplies simulation inputs."""
    from openpyxl import load_workbook
    from openpyxl.utils import get_column_letter

    book = load_workbook(path, read_only=True, data_only=True)
    compared = 0
    try:
        for name, rows in panels.items():
            first, _, header = PANELS[name]
            sheet = book["Table " + name[:3]]
            matrix = sheet.iter_rows(min_row=first, max_row=first + len(rows),
                                     max_col=len(header), values_only=True)
            for i, (saved, actual) in enumerate(zip(matrix, [header, *rows], strict=True), first):
                for j, (expected, value) in enumerate(zip(saved, actual, strict=True), 1):
                    if isinstance(expected, (int, float)) and isinstance(value, (int, float)):
                        equal = isclose(expected, value, rel_tol=0, abs_tol=1e-10)
                    else:
                        equal = expected == value
                    if not equal:
                        address = f"{sheet.title}!{get_column_letter(j)}{i}"
                        raise ValueError(f"{address}: workbook {expected!r}, calculated {value!r}")
                    compared += 1
            print(f"Table {name}: {len(rows)} rows matched")
    finally:
        book.close()
    return compared
