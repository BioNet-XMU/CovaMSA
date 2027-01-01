"""Reproduce Table S12 (Materials S4–S5) with python run_analysis.py --table-s12.

Table_S12.csv contains the 36 comparisons, Table_S12_summary.csv reports the
counts in row 39, and Table_S12_BCAA.csv gives all seven T2DM member rankings.
Display shares, distance reductions and summary fractions as percentages to
one decimal place. Only score shares must sum to one. The archived Table S3
tests determine eligibility. Both rankings are calculated from cohort data.
"""

import numpy as np

from covamsa_reference import group_distance, set_indices_and_degrees


RIDGE = 1e-4
SETTINGS = ("Primary", "Standardized")
LEADER_COLUMNS = ["Comparison", "Set ID", "KEGG-derived set", "Members (n)"] + [
    f"{setting} {field}" for setting in SETTINGS for field in (
        "Global Test leading member", "Score share", "CovaMSA leading member",
        "Distance reduction", "Leading members",
    )
]
MEMBER_COLUMNS = ["Comparison", "Set ID", "Member", "KEGG ID"] + [
    f"{setting} {field}" for setting in SETTINGS for field in (
        "Global Test score share", "Global Test rank", "CovaMSA distance reduction",
        "CovaMSA rank", "CovaMSA weight",
    )
]


def pooled_z(x):
    """Autoscale across the two groups in this contrast, using the sample SD."""
    sd = x.std(axis=0, ddof=1)
    if not np.all(np.isfinite(sd) & (sd > 0)):
        raise ValueError("Table S12 requires positive, finite pooled standard deviations.")
    return (x - x.mean(axis=0)) / sd


def member_scores(gt_z, weighted, case):
    """Global Test numerator shares and relative decreases in squared Bures distance."""
    # In global_test.R the denominator and factor 100 are common to all members.
    numerator = ((case - case.mean()) @ gt_z) ** 2
    total = numerator.sum()
    if total <= 0:
        raise ValueError("Cannot compute shares of a zero Global Test score.")
    shares = numerator / total

    def distance(x):
        return group_distance(x, case, RIDGE * np.eye(x.shape[1]))

    full = distance(weighted)
    if full <= 0:
        raise ValueError("Cannot compute relative reductions for a zero distance.")
    # Omission leaves the weights of the retained members and the ridge unchanged.
    reduced = np.array([distance(np.delete(weighted, j, axis=1))
                        for j in range(weighted.shape[1])])
    return shares, (full - reduced) / full


def ranks(values):
    """Descending ranks on unrounded scores, with ties as in Excel RANK."""
    return 1 + (values[:, None] > values[None, :]).sum(axis=0)


def cohort_rankings(name, contrasts, inputs, features, tests):
    """Return the shared comparisons and, for T2DM, the seven hsa00280 members."""
    labels, _, _, compounds, pathways, members, _, logs, gt = inputs
    # Compute degrees before filtering the tested sets for significance.
    _, degrees = set_indices_and_degrees(pathways, len(compounds))
    titles = {r["KEGG_pathway"]: r["Pathway_name"] for r in members}
    names = {r["Compound"]: r["Name"] for r in features if r["Cohort"] == name}
    if name == "CRC":
        # The original study assigned this peak jointly. Keep the existing ID and data.
        names["C01089"] = "Malonic acid/3HBA"

    leaders, bcaa = [], []
    for case, control in contrasts:
        comparison = f"{name} {case}/{control}"
        records = tests[comparison]
        if len(records) != len(pathways) or {r["Pathway_ID"] for r in records} != set(pathways):
            raise ValueError(f"Incomplete or duplicate Table S3 tests for {comparison}.")
        use = np.isin(labels, [case, control])
        y = labels[use] == case
        if min(y.sum(), (~y).sum()) < 2:
            raise ValueError(f"Too few observations for {comparison}.")
        pair_logs, pair_gt = logs[use], gt[use]
        for record in records:
            pid = record["Pathway_ID"]
            ids = np.asarray(pathways[pid])
            if len(set(ids)) != len(ids) or len(ids) != int(record["Members"]):
                raise ValueError(f"Inconsistent membership for {comparison} {pid}.")
            if not (float(record["Global_Test_q"]) < 0.10 and float(record["CovaMSA_q"]) < 0.10):
                continue

            codes = [compounds[j] for j in ids]
            x = pair_logs[:, ids]
            # Primary GT uses concentrations for T2DM and logs for CRC and METH.
            # The second analysis uses the same pooled log z scores in both tests.
            z = pooled_z(x)
            primary = member_scores(pooled_z(pair_gt[:, ids]), x / degrees[ids], y)
            standardized = member_scores(z, z, y)
            row = [comparison, pid, titles[pid], len(ids)]
            detail = []
            if name == "T2DM" and pid == "hsa00280":
                detail = [[comparison, pid, names[c], c] for c in codes]
            for (shares, drops), weights in ((primary, 1 / degrees[ids]),
                                             (standardized, np.ones(len(ids)))):
                gt_rank, cov_rank = ranks(shares), ranks(drops)
                if (gt_rank == 1).sum() != 1 or (cov_rank == 1).sum() != 1:
                    raise ValueError(f"Ambiguous leading member for {comparison} {pid}.")
                g, c = shares.argmax(), drops.argmax()
                gt_id, cov_id = codes[g], codes[c]
                row.extend([f"{gt_id} {names[gt_id]}", shares[g],
                            f"{cov_id} {names[cov_id]}", drops[c],
                            "Same" if gt_id == cov_id else "Different"])
                for j, member in enumerate(detail):
                    member.extend([shares[j], gt_rank[j], drops[j], cov_rank[j], weights[j]])
            leaders.append(row)
            bcaa.extend(detail)
    bcaa.sort(key=lambda row: row[MEMBER_COLUMNS.index("Primary Global Test rank")])
    return leaders, bcaa


def summarize(leaders):
    """Count discordant leaders on the same set–contrast rows in both settings."""
    total = len(leaders)
    different = []
    summary = []
    for setting in SETTINGS:
        column = LEADER_COLUMNS.index(f"{setting} Leading members")
        indices = {i for i, row in enumerate(leaders) if row[column] == "Different"}
        different.append(indices)
        summary.append([setting, total, len(indices), len(indices) / total])
    return summary, len(different[0] & different[1])
