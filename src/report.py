"""
report.py
---------
Generate summary outputs from QC results:
- Text summary
- TSV summary (optional later)
- HTML and PDF summaries (with decision breakdown from fixes.json)
"""

import logging
from pathlib import Path
import json
import pandas as pd
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib import colors


def _load_fixes(fixes_json_path: Path):
    if not fixes_json_path.exists():
        return None, None
    with open(fixes_json_path, "r") as f:
        data = json.load(f)
    fixes = data.get("fixes", [])
    # Build breakdowns
    decision_counts = {}
    by_issue_decision = {}  # {(issue_type, decision): count}
    for fx in fixes:
        decision = fx.get("decision", "unknown")
        issue_type = fx.get("issue_type", "unknown")
        decision_counts[decision] = decision_counts.get(decision, 0) + 1
        key = (issue_type, decision)
        by_issue_decision[key] = by_issue_decision.get(key, 0) + 1
    return decision_counts, by_issue_decision


def _format_issue_decision_table(by_issue_decision: dict):
    """
    Returns:
      header list, rows (list of [issue_type, applied, skipped, error, other])
    """
    issue_types = sorted({k[0] for k in by_issue_decision.keys()})
    decisions = ["applied", "skipped", "error", "unknown"]
    rows = []
    for it in issue_types:
        row = [it]
        for d in decisions:
            row.append(by_issue_decision.get((it, d), 0))
        rows.append(row)
    header = ["Issue type"] + decisions
    return header, rows


def generate_summary(df, config, pdf=True, html=True):
    base = Path(config["base_dir"])
    text_out = base / "qc_summary.txt"
    html_out = base / "qc_summary.html"
    pdf_out = base / "qc_summary.pdf"
    fixes_json = base / "fixes.json"

    # Basic summaries from classified table
    total = len(df)
    by_type = df["issue_type"].value_counts().to_dict() if "issue_type" in df.columns else {}
    by_class = df["qc_classification"].value_counts().to_dict() if "qc_classification" in df.columns else {}

    # Fix decision breakdown (from fixes.json)
    decision_counts, by_issue_decision = _load_fixes(fixes_json)
    have_fixes = decision_counts is not None

    # ---------------- Text summary ----------------
    lines = []
    lines.append("=== Mpox Assembly QC Summary ===\n")
    lines.append(f"Total issues analyzed: {total}\n")

    lines.append("By issue type:")
    if by_type:
        for k, v in by_type.items():
            lines.append(f"  {k}: {v}")
    else:
        lines.append("  (no issue type data)")
    lines.append("")

    lines.append("By classification:")
    if by_class:
        for k, v in by_class.items():
            lines.append(f"  {k}: {v}")
    else:
        lines.append("  (no classification data)")
    lines.append("")

    if have_fixes:
        lines.append("Fix decisions (from fixes.json):")
        for k, v in decision_counts.items():
            lines.append(f"  {k}: {v}")
        lines.append("")

        # Decision x issue_type matrix
        header, rows = _format_issue_decision_table(by_issue_decision)
        widths = [max(len(str(x)) for x in [h] + [r[i] for r in rows]) for i, h in enumerate(header)]
        lines.append("Decision breakdown by issue type:")
        lines.append("  " + " | ".join(str(h).ljust(widths[i]) for i, h in enumerate(header)))
        lines.append("  " + "-+-".join("-" * w for w in widths))
        for r in rows:
            lines.append("  " + " | ".join(str(r[i]).ljust(widths[i]) for i in range(len(header))))
        lines.append("")
    else:
        lines.append("No fixes.json found — decision breakdown unavailable.\n")

    with open(text_out, "w") as f:
        f.write("\n".join(lines))
    logging.info(f"Wrote text summary → {text_out}")

    # ---------------- HTML summary ----------------
    if html:
        html_parts = []
        html_parts.append("<html><head><title>Mpox QC Summary</title></head><body>")
        html_parts.append("<h1>Mpox Assembly QC Summary</h1>")
        html_parts.append(f"<p><b>Total issues analyzed:</b> {total}</p>")

        html_parts.append("<h2>By issue type</h2>")
        if by_type:
            html_parts.append("<ul>")
            for k, v in by_type.items():
                html_parts.append(f"<li>{k}: {v}</li>")
            html_parts.append("</ul>")
        else:
            html_parts.append("<p>(no issue type data)</p>")

        html_parts.append("<h2>By classification</h2>")
        if by_class:
            html_parts.append("<ul>")
            for k, v in by_class.items():
                html_parts.append(f"<li>{k}: {v}</li>")
            html_parts.append("</ul>")
        else:
            html_parts.append("<p>(no classification data)</p>")

        if have_fixes:
            html_parts.append("<h2>Fix decisions</h2>")
            html_parts.append("<ul>")
            for k, v in decision_counts.items():
                html_parts.append(f"<li>{k}: {v}</li>")
            html_parts.append("</ul>")

            header, rows = _format_issue_decision_table(by_issue_decision)
            html_parts.append("<h3>Decision breakdown by issue type</h3>")
            html_parts.append("<table border='1' cellpadding='4' cellspacing='0'>")
            html_parts.append("<tr>" + "".join(f"<th>{h}</th>" for h in header) + "</tr>")
            for r in rows:
                html_parts.append("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>")
            html_parts.append("</table>")
        else:
            html_parts.append("<p><i>No fixes.json found — decision breakdown unavailable.</i></p>")

        html_parts.append("</body></html>")
        with open(html_out, "w") as f:
            f.write("".join(html_parts))
        logging.info(f"Wrote HTML summary → {html_out}")

    # ---------------- PDF summary ----------------
    if pdf:
        doc = SimpleDocTemplate(str(pdf_out))
        styles = getSampleStyleSheet()
        flow = []

        flow.append(Paragraph("Mpox Assembly QC Summary", styles["Title"]))
        flow.append(Spacer(1, 12))
        flow.append(Paragraph(f"Total issues analyzed: {total}", styles["Normal"]))
        flow.append(Spacer(1, 12))

        # By issue type
        flow.append(Paragraph("By issue type:", styles["Heading2"]))
        if by_type:
            tdata = [["Type", "Count"]] + [[k, str(v)] for k, v in by_type.items()]
            table = Table(tdata)
            table.setStyle(_basic_table_style())
            flow.append(table)
        else:
            flow.append(Paragraph("(no issue type data)", styles["Normal"]))
        flow.append(Spacer(1, 12))

        # By classification
        flow.append(Paragraph("By classification:", styles["Heading2"]))
        if by_class:
            cdata = [["Classification", "Count"]] + [[k, str(v)] for k, v in by_class.items()]
            ctable = Table(cdata)
            ctable.setStyle(_basic_table_style())
            flow.append(ctable)
        else:
            flow.append(Paragraph("(no classification data)", styles["Normal"]))
        flow.append(Spacer(1, 12))

        # Decisions
        if have_fixes:
            flow.append(Paragraph("Fix decisions:", styles["Heading2"]))
            ddata = [["Decision", "Count"]] + [[k, str(v)] for k, v in decision_counts.items()]
            dtable = Table(ddata)
            dtable.setStyle(_basic_table_style())
            flow.append(dtable)
            flow.append(Spacer(1, 12))

            # Decision × issue_type
            header, rows = _format_issue_decision_table(by_issue_decision)
            flow.append(Paragraph("Decision breakdown by issue type:", styles["Heading2"]))
            mdata = [header] + rows
            mtable = Table(mdata)
            mtable.setStyle(_basic_table_style())
            flow.append(mtable)
        else:
            flow.append(Paragraph("No fixes.json found — decision breakdown unavailable.", styles["Italic"]))

        doc.build(flow)
        logging.info(f"Wrote PDF summary → {pdf_out}")


def _basic_table_style():
    return TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.grey),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.whitesmoke),
        ("ALIGN", (0, 0), (-1, -1), "CENTER"),
        ("GRID", (0, 0), (-1, -1), 0.5, colors.black),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
    ])
