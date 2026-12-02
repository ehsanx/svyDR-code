"""Render the reported tables and fold-pairing diagram."""

import argparse
from decimal import Decimal
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


SOURCE = Path(__file__).resolve().parent
ROOT = SOURCE.parent
SETTINGS = ("A", "B", "C", "E", "E4", "E4w", "stress-A", "stress-B")


def report_text(path):
    data = path.read_bytes()
    encoding = "utf-16" if data.startswith((b"\xff\xfe", b"\xfe\xff")) else "utf-8-sig"
    return data.decode(encoding).replace("\r\n", "\n")


def extract(pattern, text):
    match = re.search(pattern, text, re.MULTILINE)
    if not match:
        raise ValueError(f"Missing report field: {pattern}")
    return match


def write_rows(path, rows):
    path.write_text("\n".join(" & ".join(row) + r" \\" for row in rows) + "\n", encoding="utf-8")


def simulation_tables(report, directory):
    if "PART III: baseline coverage at 60 blocks" not in report:
        raise ValueError("The completed main simulation report is required.")
    sections = re.split(r"^-- (?:baseline|stress test), scenario ([\w-]+), (\d+) blocks --$", report, flags=re.M)
    cells = {}
    for name, blocks, body in zip(sections[1::3], sections[2::3], sections[3::3]):
        oracle = extract(r"^1 oracle:.*?\n([\s\S]*?)^2 AIPW", body)[1]
        fitted = extract(r"^3 TMLE, rule \(S\), weighted fits .*?: (\d+) replicates, \d+ populations\n([\s\S]*?)^4 AIPW", body)
        sample_count, summary = fitted.groups()
        bias, ratio = extract(r"^   model centre:  bias ([-+.\d]+) .*?mean variance estimate / MSE ([.\d]+)", summary).groups()
        coverage, mcse, classification, design = extract(
            r"^   coverage, t on \d+ df:  model centre ([.\d]+) \(([.\d]+)\) \[[^]]+\] "
            r"(adequate|inconclusive|inadequate) \| design centre ([.\d]+)", summary).groups()
        oracle_t = extract(r"coverage, t on \d+ df:  model centre ([.\d]+)", oracle)[1]
        normal = extract(r"coverage, normal: +model centre ([.\d]+)", summary)[1]
        key = (name, int(blocks))
        if key in cells:
            raise ValueError(f"Duplicate cell {key}")
        cells[key] = (sample_count, bias, ratio, coverage, mcse, design, oracle_t, normal, classification)

    expected = [(name, h) for name in SETTINGS for h in (30, 60) if (name, h) != ("stress-B", 30)]
    if set(cells) != set(expected):
        raise ValueError("Simulation cells differ from the frozen plan.")
    primary, extended = [], []
    for name, h in expected:
        n, bias, ratio, coverage, mcse, design, oracle, normal, classification = cells[name, h]
        first = [name, str(h), f"{int(n):,}"]
        mark = {"adequate": "", "inconclusive": r"\textsuperscript{*}", "inadequate": r"\textsuperscript{**}"}[classification]
        extended.append(first + [f"${bias}$", ratio, coverage + mark, mcse, design])
        if name in ("A", "B"):
            primary.append(first + [oracle, normal, coverage, mcse, design])
    write_rows(directory / "baseline-rows.tex", primary)
    write_rows(directory / "simulation-rows.tex", extended)


def application_table(report, directory, interaction_report):

    labels = ("Primary", "1. Unweighted training", "2. Add PHQ-9", "3. Sleep period at most 9 h",
              "4. Reported income", "5. Exclude unknown pregnancy", "6. 2015--2016 only",
              "6. 2017--2018 only", "9. Whole-pair folds", "10. Exclude filled-in values")
    keys = ["primary:", "1.", "2.", "3.", "4.", "5.", "6. cycle 9", "6. cycle 10", "9.", "10."]
    fit = re.compile(r"^(.*?)\s+n\s+(\d+) \| TMLE ([-+.\d]+) \(se ([.\d]+); t on \d+ df "
                     r"\[([-+.\d]+), ([-+.\d]+)\].*?\| AIPW ([-+.\d]+)", re.M)
    matches = fit.findall(report)
    if len(matches) != len(labels) or "7. Availability sensitivity" not in report or "8. twenty further fold draws" not in report:
        raise ValueError("Expected the complete primary and sensitivity report.")
    comparison = fit.findall(interaction_report)
    if (len(comparison) != 2 or comparison[0] != matches[0]
            or not comparison[1][0].startswith("Random forest: primary library plus SL.ranger")
            or comparison[1][1] != matches[0][1]
            or "all four independent ensemble refits reproduced the held-out predictions" not in interaction_report):
        raise ValueError("The learner sensitivity must reproduce the primary analysis and its saved folds.")
    matches.append(comparison[1])
    keys.append("Random forest:")
    labels += ("Random forest sensitivity",)
    rows = []
    for (name, count, estimate, se, lo, hi, aipw), key, label in zip(matches, keys, labels):
        if not name.startswith(key):
            raise ValueError(f"Expected {key}, found {name}")
        est, error, low, high, aug = [Decimal(x) * 100 for x in (estimate, se, lo, hi, aipw)]
        rows.append([label, f"{int(count):,}", f"${est:+.2f}$", f"{error:.2f}",
                     f"$[{low:+.2f},{high:+.2f}]$", f"${aug:+.2f}$"])
    write_rows(directory / "application-rows.tex", rows)


def masking_tables(report, directory):
    sections = re.split(r"^(ensemble|logistic)$", report, flags=re.M)
    if sections[1::2] != ["ensemble", "logistic"]:
        raise ValueError("Expected both methods in the masking report.")

    def cell(value, mcse, digits, scale=1):
        return f"${value * scale:.{digits}f}$ ({mcse * scale:.{digits}f})"

    def numbers(line):
        return [Decimal(x) for x in re.findall(r"[-+]?\d+(?:\.\d+)?", line)]

    performance, changes = [], []
    for method, section in zip(sections[1::2], sections[2::2]):
        absolute, paired = section.split("Paired changes from intact:")
        absolute_rows = re.findall(r"^\s*(\d+%[^\n]+)", absolute, re.M)
        paired_rows = re.findall(r"^\s*(\d+%[^\n]+)", paired, re.M)
        expected = [0, 5, 10, 20]
        for rows in (absolute_rows, paired_rows):
            if [numbers(row)[0] for row in rows] != expected:
                raise ValueError(f"Unexpected masking rates for {method}")

        for absolute_line, paired_line in zip(absolute_rows, paired_rows):
            rate, n, _, _, bias, bias_se, ratio, ratio_se, cov, cov_se, lo, hi = numbers(absolute_line)
            _, mean, mean_se, rms, group, group_se, refit, refit_se, delta, delta_se = numbers(paired_line)
            if n != 400:
                raise ValueError(f"Incomplete masking cell for {method} at {rate}%")
            first = [method.capitalize() if rate == 0 else "", rf"{rate}\%"]
            performance.append(first + [cell(bias, bias_se, 3, 100), cell(ratio, ratio_se, 3),
                                        cell(cov, cov_se, 2, 100), f"[{lo * 100:.2f}, {hi * 100:.2f}]"])
            if rate > 0:
                changes.append([method.capitalize() if rate == 5 else "", rf"{rate}\%",
                                cell(mean, mean_se, 3, 100), f"{rms * 100:.3f}", cell(group, group_se, 2),
                                cell(refit, refit_se, 2), cell(delta, delta_se, 2)])
    write_rows(directory / "masking-performance.tex", performance)
    write_rows(directory / "masking-changes.tex", changes)


def render(work, names):
    for name in names:
        result = subprocess.run(["pdflatex", "-halt-on-error", "-no-shell-escape",
                                 "-interaction=nonstopmode", f"{name}.tex"],
                                cwd=work, capture_output=True)
        if result.returncode:
            raise RuntimeError(result.stdout.decode(errors="replace")[-3000:])
        log = (work / f"{name}.log").read_text(encoding="latin1")
        if "Overfull" in log:
            raise RuntimeError(f"Overfull box in {name}.tex")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--simulation-report", type=Path, default=ROOT / "results/main-simulation.txt")
    parser.add_argument("--application-report", type=Path, default=ROOT / "results/nhanes.txt")
    parser.add_argument("--forest-report", type=Path, default=ROOT / "results/nhanes-random-forest.txt")
    parser.add_argument("--masking-report", type=Path, default=ROOT / "results/segment-swapping.txt")
    parser.add_argument("--output", type=Path, default=ROOT / "output/displays")
    parser.add_argument("--rows-only", action="store_true", help="Generate table rows without requiring TeX.")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        simulation_tables(report_text(args.simulation_report), work)
        application_table(report_text(args.application_report), work, report_text(args.forest_report))
        masking_tables(report_text(args.masking_report), work)
        outputs = sorted(work.glob("*.tex"))
        if not args.rows_only:
            names = ("tables", "fold-pairing")
            for name in names:
                shutil.copyfile(SOURCE / f"{name}.tex", work / f"{name}.tex")
            render(work, names)
            outputs.extend(work / f"{name}.pdf" for name in names)
        args.output.mkdir(parents=True, exist_ok=True)
        for output in outputs:
            shutil.copyfile(output, args.output / output.name)


if __name__ == "__main__":
    main()
