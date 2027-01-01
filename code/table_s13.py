"""CRC sensitivity to repeated patient IDs (Table S13, Material S5)."""

from collections import Counter
from hashlib import sha256

import numpy as np
from scipy import stats

from covamsa_reference import bh_adjust, group_distance, set_indices_and_degrees
from table_s10 import _covariances, _distances
from table_s12 import RIDGE, member_scores, pooled_z


CONTRASTS = (("C", "H"), ("P", "H"), ("C", "P"))
CHECKPOINTS = (999, 9_999, 99_999)
SEED = 20261119

# ST000284 raw workbook, Sheet1, Patient ID. Both records of each repeated
# ID are excluded. Positions in CRC.csv are one-based, excluding the header.
REPEATED_ID_ROWS = (36, 37, 60, 65, 106, 107, 108, 109, 110, 111,
                    128, 129, 130, 131, 132, 133, 134, 135, 139, 158)
CRC_SHA256 = "9e9bc9fd75c4866c3b0546ecc48a6dc0dfc5eb990fa31466ab38cf45cf8c0d3d"

KEY = ["Contrast", "Set ID", "KEGG-derived set"]
A_COLUMNS = KEY + [
    "Table S3 CovaMSA q (999)", "Full CovaMSA q (99999)", "Unique ID CovaMSA q (99999)",
    "After exclusion", "Full Global Test q (99999)", "Unique ID Global Test q (99999)",
    "Full ORA q", "Unique ID ORA q", "Full CovaMSA q (999)", "Unique ID CovaMSA q (999)",
    "Full CovaMSA q (9999)", "Unique ID CovaMSA q (9999)",
]
B_COLUMNS = KEY + [
    "Sample", "Global Test leading member", "Score share", "Primary CovaMSA leading member",
    "Primary distance reduction", "Standardized CovaMSA leading member",
    "Standardized distance reduction",
]
C_COLUMNS = KEY + [
    "Sample", "Group sizes (n / n)", "Members (n)", "ORA p", "ORA q",
    "Global Test p (99999)", "Global Test q (99999)", "Squared Bures distance",
    "CovaMSA p (99999)", "CovaMSA q (99999)", "Global Test q (999)", "CovaMSA q (999)",
    "Global Test q (9999)", "CovaMSA q (9999)",
]


def unique_id_mask(path, labels):
    """Guard the row-based exclusion against reordered or replaced measurements."""
    if sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest() != CRC_SHA256:
        raise ValueError("Table S13 requires the bundled data/CRC.csv in its original order.")
    keep = np.ones(len(labels), dtype=bool)
    keep[np.asarray(REPEATED_ID_ROWS) - 1] = False
    if (Counter(labels[~keep]) != {"C": 4, "H": 16} or
            Counter(labels[keep]) != {"C": 62, "H": 76, "P": 76}):
        raise ValueError("Unexpected CRC group sizes after excluding repeated IDs.")
    return keep


def ora(logs, case, sets, degrees):
    """CRC has one feature per mapped ID. Screen all 113 before restricting to 94."""
    p = stats.ttest_ind(logs[case], logs[~case], equal_var=False).pvalue
    hits = (bh_adjust(p) < 0.05) & (degrees > 0)
    counts = [hits[ids].sum() for ids in sets]
    tail = stats.hypergeom.sf(np.asarray(counts) - 1, np.count_nonzero(degrees),
                              hits.sum(), [len(ids) for ids in sets])
    return tail, bh_adjust(tail)


def permutation_tests(logs, z, case, sets, degrees, checkpoints=CHECKPOINTS, *, batch_size=2048):
    """Return observed squared distances and (p, q) arrays for each checkpoint.

    Each array has two rows (Global Test, CovaMSA) and one column per set.
    A new stream starts for each contrast and sample, in original record order.
    """
    if batch_size < 1 or any(b <= a for a, b in zip((0, *checkpoints), checkpoints)):
        raise ValueError("Use a positive batch size and increasing positive checkpoints.")
    n, n_case = len(case), int(case.sum())
    membership = np.zeros((logs.shape[1], len(sets)))
    observed = np.empty(len(sets))
    prepared = []
    for j, ids in enumerate(sets):
        membership[ids, j] = 1
        k = len(ids)
        ridge = RIDGE * np.eye(k)
        x = logs[:, ids] / degrees[ids]
        observed[j] = group_distance(x, case, ridge)
        # Pooled centering preserves each group covariance and limits cancellation.
        x -= x.mean(axis=0)
        moments = np.column_stack((x, (x[:, :, None] * x[:, None, :]).reshape(n, k * k)))
        prepared.append((moments, moments.sum(axis=0), ridge))

    # The Global Test denominator is invariant to shuffling fixed-size groups.
    mean = case.mean()
    gt_observed = ((case - mean) @ z) ** 2 @ membership
    rng = np.random.Generator(np.random.PCG64(SEED))
    exceed = np.zeros((2, len(sets)), dtype=np.int64)
    done = 0
    results = {}
    for stop in checkpoints:
        while done < stop:
            size = min(batch_size, stop - done)
            shuffled = np.array([rng.permutation(case) for _ in range(size)], dtype=float)
            gt = ((shuffled - mean) @ z) ** 2 @ membership
            exceed[0] += (gt >= gt_observed * (1 - 1e-14)).sum(axis=0)
            for j, (moments, total, ridge) in enumerate(prepared):
                sums = shuffled @ moments
                a = _covariances(sums, n_case, len(ridge)) + ridge
                b = _covariances(total - sums, n - n_case, len(ridge)) + ridge
                exceed[1, j] += np.count_nonzero(_distances(a, b) >= observed[j])
            done += size
        p = (1 + exceed) / (1 + stop)
        results[stop] = p, np.array([bh_adjust(row) for row in p])
    return observed, results


def leading_members(logs, z, case, ids, degrees, names):
    """Use the Table S12 scores for the two CRC settings, with a common GT ranking."""
    shares, primary = member_scores(z[:, ids], logs[:, ids] / degrees[ids], case)
    _, standardized = member_scores(z[:, ids], z[:, ids], case)
    row = []
    for scores in (shares, primary, standardized):
        best = scores.argmax()
        if np.count_nonzero(scores == scores[best]) != 1:
            raise ValueError("Ambiguous leading member in Table S13.")
        row.extend([names[ids[best]], scores[best]])
    return row


def table_s13(inputs, features, archive, crc_path):
    """Compute all three panels. Only the selection and S3 column use archived q."""
    labels, records, mapping, compounds, pathways, members, raw_logs, logs, gt = inputs
    unique = unique_id_mask(crc_path, labels)
    sets, degrees = set_indices_and_degrees(pathways, len(compounds))
    if (len(records) != 113 or [mapping[f] for f in records] != compounds or
            len(sets) != 42 or np.count_nonzero(degrees) != 94 or
            not np.array_equal(raw_logs, logs) or not np.array_equal(gt, logs)):
        raise ValueError("Table S13 requires the original CRC mapping, log inputs and 42 sets.")
    titles = {r["KEGG_pathway"]: r["Pathway_name"] for r in members}
    annotations = {r["Compound"]: r["Name"] for r in features if r["Cohort"] == "CRC"}
    annotations["C01089"] = "Malonic acid/3HBA"  # Single jointly annotated feature, as in S12.
    names = [f"{cid} {annotations[cid]}" for cid in compounds]
    crc = [r for r in archive if r["Comparison"].startswith("CRC ")]
    expected = {(f"CRC {a}/{b}", pid): len(ids) for a, b in CONTRASTS
                for pid, ids in zip(pathways, sets, strict=True)}
    if (len(crc) != len(expected) or
            {(r["Comparison"], r["Pathway_ID"]): int(r["Members"]) for r in crc} != expected):
        raise ValueError("CRC sets or member counts disagree with the Table S3 archive.")
    primary = {(r["Comparison"], r["Pathway_ID"]): float(r["CovaMSA_q"])
               for r in crc if float(r["CovaMSA_q"]) < 0.10}
    if len(primary) != 4:
        raise ValueError("Expected four primary CRC comparisons in Table S3.")

    samples = {"Full": np.ones(len(labels), dtype=bool), "Unique ID": unique}
    panel_a, panel_b, panel_c = [], [], []
    for case, control in CONTRASTS:
        comparison = f"CRC {case}/{control}"
        results, leaders = {}, {}
        for sample, keep in samples.items():
            use = keep & np.isin(labels, [case, control])
            y = labels[use] == case
            x = logs[use]
            z = pooled_z(x)
            for pid, ids in zip(pathways, sets, strict=True):
                if (comparison, pid) in primary:
                    leaders[pid, sample] = leading_members(x, z, y, ids, degrees, names)
            op, oq = ora(x, y, sets, degrees)
            distance, runs = permutation_tests(x, z, y, sets, degrees)
            p, q = runs[99_999]
            gt_999, cov_999 = runs[999][1]
            gt_9999, cov_9999 = runs[9_999][1]
            results[sample] = {
                "sizes": f"{y.sum()} / {(~y).sum()}", "ORA p": op, "ORA q": oq,
                "Global Test p (99999)": p[0], "Global Test q (99999)": q[0],
                "Squared Bures distance": distance, "CovaMSA p (99999)": p[1],
                "CovaMSA q (99999)": q[1], "Global Test q (999)": gt_999,
                "CovaMSA q (999)": cov_999, "Global Test q (9999)": gt_9999,
                "CovaMSA q (9999)": cov_9999,
            }

        for j, pid in enumerate(pathways):
            key = [comparison, pid, titles[pid]]
            for sample, r in results.items():
                panel_c.append([*key, sample, r["sizes"], len(sets[j]),
                                *(r[field][j] for field in C_COLUMNS[6:])])
            if (comparison, pid) in primary:
                full, subset = (r["CovaMSA q (99999)"][j] for r in results.values())
                status = {
                    (True, True): "Remained significant", (True, False): "Lost significance",
                    (False, True): "Gained significance", (False, False): "Not significant",
                }[full < 0.10, subset < 0.10]
                fields = ("Global Test q (99999)", "ORA q", "CovaMSA q (999)", "CovaMSA q (9999)")
                pairs = [r[field][j] for field in fields for r in results.values()]
                panel_a.append([*key, primary[comparison, pid], full, subset, status, *pairs])
                for sample in samples:
                    panel_b.append([*key, sample, *leaders[pid, sample]])
    return {"A": (A_COLUMNS, panel_a), "B": (B_COLUMNS, panel_b), "C": (C_COLUMNS, panel_c)}
