#!/usr/bin/env python3
"""Helpers for DESIGN=per_target: every target group gets its OWN qpAdm design (own source pool, own fixed right set,
own qpWave source screen, own settings). Design files live in config/per_target/<target>.tsv, in the usual pools format
(group, role, population_label; roles pool | right_base | ignore), plus optional per-target settings written as
header lines   #! KEY=VALUE   (allowed: PTHRESH MAX_SOURCES MIN_SOURCES MIN_WEIGHT CI_Z ROTATE COMPETE COMPETE_MAX TOP_N).

  union      --dir D --out union_pools.tsv       one labelling for ALL designs (so one f2 extraction serves every target)
  summary    --union group_summary.tsv --design T.tsv --target T --out group_summary.tsv   this target's own role table
  directives --design T.tsv                      prints the validated KEY=VALUE settings of one design file
  combine    --outdir D --targets T1 T2 ... --union group_summary.tsv   merge the per-target tables for the shared plots
"""
import argparse, csv, glob, os, re, sys

ALLOWED = {"PTHRESH", "MAX_SOURCES", "MIN_SOURCES", "MIN_WEIGHT", "CI_Z", "ROTATE", "COMPETE", "COMPETE_MAX", "TOP_N"}


def read_design(path):
    rows = []
    for line in open(path, encoding="utf-8"):
        s = line.rstrip("\n")
        if not s.strip() or s.lstrip().startswith("#"):
            continue
        p = [x.strip() for x in s.split("\t")]
        if p[0] == "group" and len(p) > 1 and p[1] == "role":
            continue
        if len(p) < 3:
            sys.exit(f"ERROR: {path}: need 3 tab-separated columns (group, role, population_label): {s!r}")
        if p[1] not in ("target", "pool", "right_base", "ignore"):
            sys.exit(f"ERROR: {path}: bad role {p[1]!r} for {p[0]}")
        rows.append((p[0], p[1], p[2]))
    return rows


def cmd_union(a):
    files = sorted(glob.glob(os.path.join(a.dir, "*.tsv")))
    if not files:
        sys.exit(f"ERROR: no design files in {a.dir}")
    seen, lab2g, order = set(), {}, []
    for f in files:
        for g, role, lab in read_design(f):
            if role == "ignore":
                continue
            if lab2g.setdefault(lab, g) != g:
                sys.exit(f"ERROR: population label {lab} is in group {lab2g[lab]} and in group {g} ({f}); groups must be defined identically in every design")
            if (g, lab) not in seen:
                seen.add((g, lab)); order.append((g, "target" if role == "target" else "pool", lab))
    # a group is 'pool' in the union even if it is a fixed right population in some design (only the labelling matters here)
    with open(a.out, "w", encoding="utf-8") as o:
        o.write("group\trole\tpopulation_label\n")
        for g, r, l in order:
            o.write(f"{g}\t{r}\t{l}\n")
    print(f"union of {len(files)} designs: {len(order)} labels, {len({g for g, _, _ in order})} groups -> {a.out}")


def read_summary(path):
    return {r["group"]: (r["role"], int(r["n"])) for r in csv.DictReader(open(path), delimiter="\t")}


def cmd_summary(a):
    un = read_summary(a.union)
    if a.target not in un:
        sys.exit(f"ERROR: target {a.target} is not in {a.union}")
    out, seen = [(a.target, "target", un[a.target][1])], {a.target}
    for g, role, _ in read_design(a.design):
        if role in ("pool", "right_base") and g not in seen:
            if g not in un or un[g][1] == 0:
                sys.exit(f"ERROR: group {g} of design {a.design} has no samples in the data")
            out.append((g, role, un[g][1])); seen.add(g)
    out = [out[0]] + sorted(out[1:], key=lambda x: (x[1] != "pool", ))
    with open(a.out, "w") as o:
        o.write("group\trole\tn\n")
        for g, r, n in out:
            o.write(f"{g}\t{r}\t{n}\n")
    print(f"{a.target}: {sum(r == 'pool' for _, r, _ in out)} pool, {sum(r == 'right_base' for _, r, _ in out)} fixed right")


def cmd_directives(a):
    for line in open(a.design, encoding="utf-8"):
        m = re.match(r"^#!\s*([A-Z_]+)\s*=\s*([0-9.]+)\s*$", line)
        if line.startswith("#!"):
            if not m or m.group(1) not in ALLOWED:
                sys.exit(f"ERROR: {a.design}: bad directive {line.strip()!r} (allowed: {sorted(ALLOWED)}, numeric values)")
            print(f"{m.group(1)}={m.group(2)}")


def cmd_combine(a):
    un = read_summary(a.union)
    cdir = os.path.join(a.outdir, "combined"); os.makedirs(cdir, exist_ok=True)
    for name in ("qpadm_selected_models", "qpadm_best_by_size", "qpadm_all_models", "qpadm_one_source_fits",
                 "qpadm_source_frequency_in_feasible_models", "qpadm_feasible_models_by_size", "qpadm_best_loo_right", "qpwave_source_screen"):
        hdr, rows = None, []
        for t in a.targets:
            f = os.path.join(a.outdir, "by_target", t, name + ".tsv")
            if not os.path.exists(f):
                continue
            lines = open(f).read().splitlines()
            if not lines:
                continue
            h = lines[0]
            if name == "qpwave_source_screen":                       # no target column in this table; add it
                h = "target\t" + h; lines = [lines[0]] + [t + "\t" + l for l in lines[1:]]
            hdr = hdr or h; rows += lines[1:]
        if hdr:
            open(os.path.join(cdir, name + ".tsv"), "w").write("\n".join([hdr] + rows) + "\n")
    srcs = []
    for t in a.targets:
        f = os.path.join(a.outdir, "by_target", t, "source_order.tsv")
        if os.path.exists(f):
            for r in csv.DictReader(open(f), delimiter="\t"):
                if r["source"] not in srcs:
                    srcs.append(r["source"])
    with open(os.path.join(cdir, "source_order.tsv"), "w") as o:
        o.write("order\tsource\n")
        for i, s in enumerate(srcs, 1):
            o.write(f"{i}\t{s}\n")
    with open(os.path.join(cdir, "group_summary.tsv"), "w") as o:
        o.write("group\trole\tn\n")
        for t in a.targets:
            o.write(f"{t}\ttarget\t{un[t][1]}\n")
    print("combined tables ->", cdir)


def main():
    ap = argparse.ArgumentParser(); sp = ap.add_subparsers(dest="cmd", required=True)
    u = sp.add_parser("union"); u.add_argument("--dir", required=True); u.add_argument("--out", required=True); u.set_defaults(f=cmd_union)
    s = sp.add_parser("summary"); [s.add_argument(f"--{k}", required=True) for k in ("union", "design", "target", "out")]; s.set_defaults(f=cmd_summary)
    d = sp.add_parser("directives"); d.add_argument("--design", required=True); d.set_defaults(f=cmd_directives)
    c = sp.add_parser("combine"); c.add_argument("--outdir", required=True); c.add_argument("--targets", nargs="+", required=True)
    c.add_argument("--union", required=True); c.set_defaults(f=cmd_combine)
    a = ap.parse_args(); a.f(a)


if __name__ == "__main__":
    main()
