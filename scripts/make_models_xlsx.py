#!/usr/bin/env python3
"""One Excel workbook with EVERY model the pipeline ran, rejected and infeasible ones included.

usage: make_models_xlsx.py --outdir <results dir> [--out <file.xlsx>]
Works for a normal run (tables directly in outdir) and for DESIGN=per_target (tables in outdir/by_target/<target>/).

Sheets
  README           what each sheet / column / status means
  Summary          per target: source sets tried, qpAdm models run, counts by status, models that errored (no row at all)
  All_models       every qpAdm model (one row per target x source set), with named weights and why it failed
  qpWave_screen    every candidate source set tested by the qpWave screen, including those dropped before qpAdm (not distinguishable)
  Best_by_size     best model at each size per target
  Selected_models  the reported top models with weights, SE, z and the right set used
  One_source_fits  targets statistically indistinguishable from one candidate
Uses openpyxl when available, otherwise a small built-in writer (no styling), so it also works in a bare conda env.
"""
import argparse, csv, glob, os, re, sys, zipfile
from xml.sax.saxutils import escape

STATUS_TEXT = {
    "FEASIBLE": "accepted: p >= threshold, all weights in [0,1] (and weight +- Z*SE inside [0,1] where required), every source >= min weight",
    "WEIGHT_CI_FAIL": "p passes and weights in [0,1], but weight +- Z*SE leaves [0,1] (paper criterion)",
    "NEGLIGIBLE_SOURCE": "p passes but a source contributes less than the minimum weight (really an n-1 way model)",
    "REJECTED_p": "weights in [0,1] but p below threshold: the model is rejected",
    "INFEASIBLE_weights": "at least one weight is negative or above 1 (target lies outside the span of the sources)",
}


def read(path):
    if not os.path.exists(path):
        return []
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))


def num(x):
    if x in (None, "", "NA", "NaN", "nan"):
        return None
    try:
        v = float(x)
        return int(v) if v.is_integer() and re.fullmatch(r"-?\d+", x.strip()) else v
    except ValueError:
        return x


def boolv(x):
    return {"TRUE": True, "FALSE": False}.get(x, x if x not in ("NA", "") else None)


def target_dirs(outdir):
    d = sorted(glob.glob(os.path.join(outdir, "by_target", "*", "")))
    return [(os.path.basename(x.rstrip("/")), x) for x in d] if d else [(None, outdir)]


def named_weights(left, w):
    src, ws = left.split("+"), w.split(";")
    if len(src) != len(ws):
        return w
    return "; ".join(f"{s}={float(x):.3f}" for s, x in zip(src, ws))


def why(r, pthresh):
    st = r["status"]
    if st == "FEASIBLE":
        return "accepted"
    if st == "REJECTED_p":
        return f"p = {float(r['p']):.2g} < {pthresh:g}" if r["p"] not in ("NA", "") else "rejected"
    if st == "INFEASIBLE_weights":
        return "weights outside [0,1]: " + named_weights(r["left"], r["weights"])
    if st == "WEIGHT_CI_FAIL":
        return f"weight +- Z*SE outside [0,1] (range {num(r.get('w_lo'))}..{num(r.get('w_hi'))})"
    if st == "NEGLIGIBLE_SOURCE":
        return f"smallest weight {float(r['min_weight']):.3f} below minimum"
    return st


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True); ap.add_argument("--out")
    ap.add_argument("--pthresh", type=float, default=float(os.environ.get("PTHRESH", "0.05")))
    a = ap.parse_args()
    out = a.out or os.path.join(a.outdir, "all_qpadm_models.xlsx")

    allm, screen, bys, sel, one, summ = [], [], [], [], [], []
    for tname, d in target_dirs(a.outdir):
        m = read(os.path.join(d, "qpadm_all_models.tsv"))
        sc = read(os.path.join(d, "qpwave_source_screen.tsv"))
        if not m:
            print(f"WARNING: no qpadm_all_models.tsv in {d}", file=sys.stderr); continue
        thr = a.pthresh
        for r in m:
            allm.append([r["target"], int(r["nsrc"]), r["left"], num(r["n_right"]), num(r["chisq"]), num(r["dof"]), num(r["p"]),
                         r["status"], why(r, thr), named_weights(r["left"], r["weights"]), num(r["min_weight"]), boolv(r["feasible"]),
                         num(r.get("w_lo")), num(r.get("w_hi")), boolv(r.get("ci_ok")), r.get("competition") if r.get("competition") not in ("NA", "") else None])
        for r in sc:
            screen.append([tname or "(all targets)", int(r["nsrc"]), r["left"], num(r["rank_tested"]), num(r["chisq"]), num(r["dof"]),
                           num(r["p_rankdrop"]), boolv(r["distinguishable"]),
                           "kept for qpAdm" if r["distinguishable"] == "TRUE" else "dropped before qpAdm: sources not distinguishable (rank k-2 not rejected)"])
        passed = {r["left"] for r in sc if r["distinguishable"] == "TRUE"}
        for t in dict.fromkeys(r["target"] for r in m):
            rows = [r for r in m if r["target"] == t]
            cnt = {k: sum(r["status"] == k for r in rows) for k in STATUS_TEXT}
            summ.append([t, len(sc), len(passed), len(rows), len(passed) - len(rows)] + [cnt[k] for k in STATUS_TEXT]
                        + [sum(r["status"] == "FEASIBLE" and int(r["nsrc"]) >= 2 for r in rows)])
        for r in read(os.path.join(d, "qpadm_best_by_size.tsv")):
            bys.append([r["target"], int(r["nsrc"]), num(r["n_models"]), num(r["n_feasible"]), r["best_model"], num(r["p"]), r["status"], boolv(r["weights_valid"]),
                        named_weights(r["best_model"], r["weights"]) if r["weights"] not in ("", "NA") else None])
        for r in read(os.path.join(d, "qpadm_selected_models.tsv")):
            sel.append([r["target"], int(r["rank"]), int(r["nsrc"]), num(r["p"]), r["selection"], r["source"], num(r["weight"]), num(r["se"]), num(r["z"]),
                        r.get("competition") if r.get("competition") not in ("NA", "") else None, r["right"]])
        for r in read(os.path.join(d, "qpadm_one_source_fits.tsv")):
            one.append([r["target"], r["source"], num(r["p"]), num(r["chisq"]), num(r["dof"])])
    if not allm:
        sys.exit("ERROR: no qpadm_all_models.tsv found under " + a.outdir)
    allm.sort(key=lambda r: (r[0], r[1], -(r[6] if isinstance(r[6], (int, float)) else -1)))

    sheets = {
        "README": [["All qpAdm models of this run"], [""],
                   ["All_models: one row per target x source set that qpAdm fitted. p = chi-square p-value of the rank test (low = rejected). weights are in the order of the sources in 'left'."],
                   ["qpWave_screen: every candidate source set tested for distinguishability; sets that fail it never reach qpAdm. Single sources are always kept."],
                   ["Summary: 'errored' = source sets that passed the screen but gave no qpAdm result (fit error); those have no row in All_models."],
                   ["Best_by_size / Selected_models / One_source_fits: the same results as reported in the figures."],
                   [""], ["Status values (All_models):"]] + [[f"  {k}: {v}"] for k, v in STATUS_TEXT.items()]
                  + [[""], ["Statistics caveat: many models are tested per target and they are not independent, so a passing p-value is not evidence that the model is true."]],
        "Summary": [["target", "source sets in qpWave screen", "passed screen", "qpAdm models run", "errored (no result)"] + list(STATUS_TEXT) + ["accepted with >= 2 sources"]] + summ,
        "All_models": [["target", "n_sources", "sources (left)", "n_right_pops", "chisq", "dof", "p", "status", "why", "weights", "min_weight", "weights_in_0_1",
                        "weight_minus_Zse_min", "weight_plus_Zse_max", "ci_ok", "competition"]] + allm,
        "qpWave_screen": [["target design", "n_sources", "source set", "rank_tested", "chisq", "dof", "p_rankdrop", "distinguishable", "outcome"]] + screen,
        "Best_by_size": [["target", "n_sources", "models_tried", "n_feasible", "best_model", "p", "status", "weights_valid", "weights"]] + bys,
        "Selected_models": [["target", "rank", "n_sources", "p", "selection", "source", "weight", "se", "z", "competition", "right_set_used"]] + sel,
        "One_source_fits": [["target", "source", "p", "chisq", "dof"]] + one,
    }
    write_xlsx(out, sheets)
    print(f"wrote {out}: {len(allm)} qpAdm models, {len(screen)} screened source sets, {len(summ)} targets")


def write_xlsx(path, sheets):
    try:
        import openpyxl
        from openpyxl.styles import Font, PatternFill, Alignment
        from openpyxl.utils import get_column_letter
    except ImportError:
        return write_plain(path, sheets)
    wb = openpyxl.Workbook(); wb.remove(wb.active)
    red, green = PatternFill("solid", fgColor="F8D7DA"), PatternFill("solid", fgColor="D4EDDA")
    for name, rows in sheets.items():
        ws = wb.create_sheet(name)
        for r in rows:
            ws.append(r)
        if name == "README":
            ws.column_dimensions["A"].width = 150; ws["A1"].font = Font(bold=True, size=13); continue
        for c in ws[1]:
            c.font = Font(bold=True, color="FFFFFF"); c.fill = PatternFill("solid", fgColor="3C5A8A"); c.alignment = Alignment(wrap_text=True, vertical="top")
        ws.freeze_panes = "A2"; ws.auto_filter.ref = ws.dimensions
        for i, col in enumerate(ws.columns, 1):
            w = max((len(str(c.value)) for c in col[:300] if c.value is not None), default=8)
            ws.column_dimensions[get_column_letter(i)].width = min(max(w + 2, 8), 60)
        hdr = [c.value for c in ws[1]]
        if "status" in hdr:
            j = hdr.index("status") + 1
            for row in ws.iter_rows(min_row=2):
                row[j - 1].fill = green if row[j - 1].value == "FEASIBLE" else red if row[j - 1].value else PatternFill()
        for h in ("p", "p_rankdrop"):
            if h in hdr:
                for row in ws.iter_rows(min_row=2, min_col=hdr.index(h) + 1, max_col=hdr.index(h) + 1):
                    row[0].number_format = "0.0000"
    wb.save(path)


def write_plain(path, sheets):
    """Minimal .xlsx writer (inline strings), used when openpyxl is missing."""
    def col(i):
        s = ""
        while i:
            i, r = divmod(i - 1, 26); s = chr(65 + r) + s
        return s
    names = list(sheets)
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", '<?xml version="1.0" encoding="UTF-8"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
                   + "".join(f'<Override PartName="/xl/worksheets/sheet{i}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>' for i in range(1, len(names) + 1)) + "</Types>")
        z.writestr("_rels/.rels", '<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/></Relationships>')
        z.writestr("xl/workbook.xml", '<?xml version="1.0" encoding="UTF-8"?><workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>'
                   + "".join(f'<sheet name="{escape(n)}" sheetId="{i}" r:id="rId{i}"/>' for i, n in enumerate(names, 1)) + "</sheets></workbook>")
        z.writestr("xl/_rels/workbook.xml.rels", '<?xml version="1.0" encoding="UTF-8"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                   + "".join(f'<Relationship Id="rId{i}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet{i}.xml"/>' for i in range(1, len(names) + 1)) + "</Relationships>")
        for i, n in enumerate(names, 1):
            rows = []
            for ri, r in enumerate(sheets[n], 1):
                cells = ""
                for ci, v in enumerate(r, 1):
                    ref = f"{col(ci)}{ri}"
                    if v is None or v == "":
                        continue
                    if isinstance(v, bool):
                        cells += f'<c r="{ref}" t="b"><v>{int(v)}</v></c>'
                    elif isinstance(v, (int, float)):
                        cells += f'<c r="{ref}"><v>{v}</v></c>'
                    else:
                        cells += f'<c r="{ref}" t="inlineStr"><is><t xml:space="preserve">{escape(str(v))}</t></is></c>'
                rows.append(f'<row r="{ri}">{cells}</row>')
            z.writestr(f"xl/worksheets/sheet{i}.xml", '<?xml version="1.0" encoding="UTF-8"?><worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData>' + "".join(rows) + "</sheetData></worksheet>")


if __name__ == "__main__":
    main()
