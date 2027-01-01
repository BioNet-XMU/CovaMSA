"""Run CovaMSA cohort analyses or reproduce Figure S2 and Tables S10, S12–S15."""

import argparse
import csv
import os
from collections import Counter, defaultdict
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "code"))
from covamsa_reference import covamsa
from table_s10 import EXTENDED, PRIMARY, table_s10
from table_s12 import LEADER_COLUMNS, MEMBER_COLUMNS, cohort_rankings, summarize

CONTRASTS = {
    "CRC": (("C", "H"), ("C", "P"), ("P", "H")),
    "METH": (("M", "H"),),
    "T2DM": (("D", "H"),),
}


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def read_table_s3(path=ROOT / "reference/cohort_pathway_tests.csv"):
    """Normalize the archived covariance columns without changing the source CSV."""
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        # The original and current headings each use one prefix for all three fields.
        cov_fields = [f for f in fields if f.startswith("Cova")]
        if len(cov_fields) != 3:
            raise ValueError("Expected three covariance columns in Table S3.")
        prefix = cov_fields[0].rsplit("_", 1)[0]
        aliases = {f"{prefix}_{key}": f"CovaMSA_{key}" for key in ("distance", "p", "q")}
        if aliases.keys() != set(cov_fields):
            raise ValueError("Incomplete or inconsistent covariance columns in Table S3.")
        if "Pathway_ID" not in fields:
            aliases["Metabolite_set_ID"] = "Pathway_ID"
        reader.fieldnames = [aliases.get(f, f) for f in fields]
        return list(reader)


def write_csv(path, headings, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(headings)
        writer.writerows(rows)


def cohort_inputs(name):
    data = ROOT / "data"
    paths = [data / name_file for name_file in (
        f"{name}.csv", "feature_map.csv", "pathway_memberships.csv"
    )]
    for path in paths:
        if not path.is_file():
            raise SystemExit(f"Missing data/{path.name}. See README.md for cohort inputs.")
    cohort = read_csv(paths[0])
    features = list(cohort[0])
    features.remove("Group")
    labels = np.array([row["Group"] for row in cohort])
    raw = np.array([[float(row[name]) for name in features] for row in cohort])
    if not np.isfinite(raw).all():
        raise ValueError(f"{name} contains nonfinite measurements.")
    mapping = {
        row["Feature"]: row["Compound"] for row in read_csv(paths[1])
        if row["Cohort"] == name
    }
    members = [row for row in read_csv(paths[2]) if row["Cohort"] == name]
    columns = defaultdict(list)
    for j, feature in enumerate(features):
        if compound := mapping[feature]:
            columns[compound].append(j)
    compounds = list(columns)
    lookup = {compound: j for j, compound in enumerate(compounds)}
    pathways = defaultdict(list)
    for row in members:
        pathways[row["KEGG_pathway"]].append(lookup[row["KEGG_compound"]])
    if name == "CRC":
        log_values = np.log(np.maximum(raw, 1e-12))
    else:
        # METH source Table 2 and the deposited T2DM matrix have positive
        # values for the mapped features used in CovaMSA and Global Test.
        if any(np.any(raw[:, indices] <= 0) for indices in columns.values()):
            raise ValueError(f"{name} has nonpositive mapped abundances. Supply prepared inputs.")
        log_values = np.zeros_like(raw)
        np.log(raw, out=log_values, where=raw > 0)
    log_compounds = np.column_stack([log_values[:, idx].mean(axis=1) for idx in columns.values()])
    # Averaging duplicate records on the log scale becomes a geometric mean
    # on the reported-concentration scale used for the T2DM Global Test.
    gt = np.exp(log_compounds) if name == "T2DM" else log_compounds
    ora = raw if name == "T2DM" else log_values
    return labels, features, mapping, compounds, pathways, members, ora, log_compounds, gt


def compare(args, name, case, control, inputs):
    labels, features, mapping, compounds, pathways, members, ora, log_compounds, gt = inputs
    selected = np.isin(labels, [case, control])
    labels = labels[selected]
    if set(labels) != {case, control}:
        raise ValueError(f"Cannot find both groups for {name} {case}/{control}.")
    cov = covamsa(log_compounds[selected], labels, pathways,
                  permutations=args.permutations, seed=args.seed)
    with tempfile.TemporaryDirectory(prefix=".run-", dir=ROOT) as folder:
        tmp = Path(folder)
        write_csv(tmp / "gt.csv", ["Group", *compounds], zip(labels, *gt[selected].T, strict=True))
        write_csv(tmp / "features.csv", ["Group", *features], zip(labels, *ora[selected].T, strict=True))
        write_csv(tmp / "map.csv", ["Feature", "Compound"], ((f, mapping[f]) for f in features))
        write_csv(tmp / "membership.csv", ["KEGG_pathway", "KEGG_compound"],
                  ((r["KEGG_pathway"], r["KEGG_compound"]) for r in members))
        # The METH archive reports a 91-compound background. The verified map
        # resolves 90 IDs, including all measured pathway members and observed hits.
        background = compounds if name == "METH" else sorted({r["KEGG_compound"] for r in members})
        universe_size = 91 if name == "METH" else len(background)
        (tmp / "background.txt").write_text("\n".join(background), encoding="ascii")
        inputs = [str((tmp / f).relative_to(ROOT)) for f in
                  ("gt.csv", "features.csv", "map.csv", "membership.csv", "background.txt")]
        command = [args.rscript, "code/run_comparators.R", *inputs,
                   str(args.permutations), str(args.seed), str(universe_size)]
        env = os.environ | ({"LC_ALL": "C"} if os.name == "nt" else {})
        try:
            result = subprocess.run(command, cwd=ROOT, env=env, check=True,
                                    stdout=subprocess.PIPE, text=True, encoding="utf-8")
        except FileNotFoundError as exc:
            raise SystemExit("Rscript is required. Use --rscript to give its full path.") from exc
        comparators = {r.pop("pathway"): r for r in csv.DictReader(result.stdout.splitlines())}
    dest = args.output / f"{name}_{case}_vs_{control}.csv"
    columns = ["Pathway", "Pathway_name", "Measured_members", "CovaMSA_distance_squared",
               "CovaMSA_p", "CovaMSA_q", *next(iter(comparators.values()))]
    path_names = {r["KEGG_pathway"]: r["Pathway_name"] for r in members}
    write_csv(dest, columns, (
        [pid, path_names[pid], len(pathways[pid]), distance, p, q, *comparators[pid].values()]
        for pid, distance, p, q in cov
    ))
    print(f"{name} {case}/{control}: {len(labels)} samples, {len(pathways)} metabolite sets -> {dest}")


def run_table_s10(output, extended):
    labels, _, _, _, pathways, members, _, logs, _ = cohort_inputs("T2DM")
    names = {r["KEGG_pathway"]: r["Pathway_name"] for r in members}
    headings, rows = table_s10(logs, labels, pathways, names, extended=extended)
    output.mkdir(parents=True, exist_ok=True)
    dest = output / ("Table_S10.csv" if extended else "Table_S10_999.csv")
    write_csv(dest, headings, rows)
    for count, column in [(PRIMARY, 9), (EXTENDED, 14)]:
        if column < len(headings):
            counts = Counter(row[column] for row in rows)
            log_only, z_only = counts["Log scale only"], counts["Pooled z scale only"]
            print(f"{count:,} permutations: {log_only + z_only}/{len(rows)} sets changed status "
                  f"({log_only} log only, {z_only} pooled z only)")
    print(f"Table S10 -> {dest}")


def run_table_s12(output):
    # Use the original Table S3 selection for both analyses, without new permutations.
    tests = defaultdict(list)
    for row in read_table_s3():
        tests[row["Comparison"]].append(row)
    features = read_csv(ROOT / "data" / "feature_map.csv")
    leaders, bcaa = [], []
    for name, contrasts in CONTRASTS.items():
        rows, members = cohort_rankings(name, contrasts, cohort_inputs(name), features, tests)
        leaders.extend(rows)
        bcaa.extend(members)
    if len(leaders) != 36 or len(bcaa) != 7:
        raise ValueError("Table S12 requires 36 shared comparisons and seven T2DM hsa00280 members.")

    summary, both = summarize(leaders)
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "Table_S12.csv", LEADER_COLUMNS, leaders)
    write_csv(output / "Table_S12_BCAA.csv", MEMBER_COLUMNS, bcaa)
    write_csv(output / "Table_S12_summary.csv",
              ["Analysis", "Comparisons", "Different", "Fraction different"], summary)
    for setting, total, different, fraction in summary:
        print(f"{setting}: {different}/{total} ({fraction:.1%}) with different leading members")
    print(f"Different in both analyses: {both} of the {summary[0][2]} primary differences")
    print(f"Table S12 -> {output} (Table_S12.csv, Table_S12_BCAA.csv, Table_S12_summary.csv)")


def run_table_s13(output):
    try:
        from table_s13 import table_s13
    except ModuleNotFoundError as exc:
        if exc.name != "scipy":
            raise
        raise SystemExit("Table S13 requires SciPy. Run python -m pip install -r requirements.txt.") from exc

    panels = table_s13(cohort_inputs("CRC"), read_csv(ROOT / "data/feature_map.csv"),
                       read_table_s3(), ROOT / "data/CRC.csv")
    output.mkdir(parents=True, exist_ok=True)
    for panel, (columns, rows) in panels.items():
        dest = output / f"Table_S13_{panel}.csv"
        write_csv(dest, columns, rows)
        print(f"Table S13{panel}: {len(rows)} rows -> {dest}")


def run_calibration(args):
    # Keep linear algebra single-threaded in the worker processes.
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[key] = "1"
    from permutation_simulations import simulate
    from table_s14_s15 import PANELS, check_workbook, tables

    plot = args.simulation in ("calibration", "figure_s2")
    if plot:
        try:
            from figure_s2 import draw_figure
        except ModuleNotFoundError as exc:
            if exc.name != "reportlab":
                raise
            raise SystemExit("Figure S2 requires ReportLab. Run python -m pip install -r requirements.txt.") from exc
    if args.check_workbook:
        from importlib.util import find_spec
        if not args.check_workbook.is_file():
            raise SystemExit(f"Missing comparison workbook: {args.check_workbook}")
        if find_spec("openpyxl") is None:
            raise SystemExit("--check-workbook requires openpyxl. Run python -m pip install -r requirements.txt.")
    args.output.mkdir(parents=True, exist_ok=True)
    workers = args.workers or min(4, os.cpu_count() or 1)
    data = simulate(args.simulation, workers, args.cache_dir)
    panels = tables(data, args.simulation)
    if args.check_workbook:
        cells = check_workbook(panels, args.check_workbook)
        print(f"Matched {cells:,} workbook cells including headers.")
    if args.simulation != "figure_s2":
        for key, rows in panels.items():
            path = args.output / f"Table_{key}.csv"
            write_csv(path, PANELS[key][2], rows)
            print(f"Table {key}: {len(rows)} rows -> {path}")
    if plot:
        path = args.output / "FigureS2.pdf"
        draw_figure(path, panels["S14A"])
        print(f"Figure S2 -> {path}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    tables = cli.add_mutually_exclusive_group()
    tables.add_argument("--table-s10", action="store_true",
                        help="reproduce both T2DM scales at 999 and 99,999 permutations (no R required)")
    tables.add_argument("--table-s12", action="store_true",
                        help="reproduce primary and standardized member rankings, BCAA details "
                             "and counts for the fixed Table S3 selection (no R required)")
    tables.add_argument("--table-s13", action="store_true",
                        help="reproduce CRC repeated-ID sensitivity and rankings at all three "
                             "permutation counts (SciPy required, no R required)")
    for flag, help_text in (
        ("calibration", "reproduce Figure S2 and Tables S14 and S15 in one run"),
        ("figure-s2", "simulate the seven mean shifts and draw Figure S2"),
        ("table-s14", "reproduce the mean-shift sweep and independent checks"),
        ("table-s15", "reproduce the original and centered calibration and power comparisons"),
    ):
        tables.add_argument("--" + flag, dest="simulation", action="store_const",
                            const=flag.replace("-", "_"), help=help_text)
    options = cli.add_argument_group("Figure S2 and Tables S14–S15")
    options.add_argument("--workers", type=int, help="parallel processes (default: up to four)")
    options.add_argument("--cache-dir", type=Path, help="save simulation blocks for reuse or restart")
    options.add_argument("--check-workbook", type=Path, metavar="XLSX",
                         help="compare computed panels with the supplementary workbook (read-only)")
    cli.add_argument("--cohort", choices=[*CONTRASTS, "all"], help="default: all cohorts")
    cli.add_argument("--permutations", type=int,
                     help="default: 999 for cohorts, both checkpoints for --table-s10")
    cli.add_argument("--seed", type=int, help="cohort seed (default: 20261119)")
    cli.add_argument("--rscript", default="Rscript")
    cli.add_argument("--output", type=Path, default=ROOT / "results")
    args = cli.parse_args()
    if args.simulation:
        if any(x is not None for x in (args.seed, args.permutations, args.cohort)):
            cli.error("Simulations use fixed designs. Omit --cohort, --seed and --permutations.")
        if args.workers is not None and args.workers < 1:
            cli.error("--workers must be positive.")
        run_calibration(args)
        return
    if any(x is not None for x in (args.workers, args.cache_dir, args.check_workbook)):
        cli.error("Simulation options require --calibration, --figure-s2, --table-s14 or --table-s15.")
    if args.table_s13:
        if args.cohort not in (None, "CRC") or args.seed is not None or args.permutations is not None:
            cli.error("--table-s13 uses CRC and fixed permutations. Omit --seed and --permutations.")
        run_table_s13(args.output)
        return
    if args.table_s12:
        if args.cohort not in (None, "all") or args.seed is not None or args.permutations is not None:
            cli.error("--table-s12 uses all cohorts and fixed Table S3 results. "
                      "Omit --cohort, --seed and --permutations.")
        run_table_s12(args.output)
        return
    if args.table_s10:
        if args.cohort not in (None, "T2DM") or args.seed is not None:
            cli.error("--table-s10 uses T2DM and fixed per-set seeds 0-39. Omit --seed.")
        if args.permutations not in (None, PRIMARY, EXTENDED):
            cli.error("--table-s10 supports --permutations 999 or 99999")
        run_table_s10(args.output, extended=args.permutations != PRIMARY)
        return
    args.cohort = args.cohort or "all"
    args.permutations = 999 if args.permutations is None else args.permutations
    args.seed = 20261119 if args.seed is None else args.seed
    if args.permutations < 1:
        cli.error("--permutations must be positive")
    args.output.mkdir(parents=True, exist_ok=True)
    for name in CONTRASTS if args.cohort == "all" else (args.cohort,):
        inputs = cohort_inputs(name)
        for case, control in CONTRASTS[name]:
            compare(args, name, case, control, inputs)


if __name__ == "__main__":
    main()
