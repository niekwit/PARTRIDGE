"""
Sphinx configuration for the PARTRIDGE documentation (Read the Docs).

The command-line reference pages (reference/generated/) are written at build
time from the scripts themselves, so they cannot drift from the code:

- Python scripts: the module docstring and the options of every
  ``add_argument`` call, read with ``ast`` (the scripts are not imported, so
  the docs build needs none of their dependencies);
- R scripts: the comment block at the top of the file and, when present, the
  ``usage`` string.
"""

import ast
import os
import re
import shutil

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DOCS = os.path.dirname(os.path.abspath(__file__))

project = "PARTRIDGE"
author = "Jeremy Deuel, Niek Wit"
copyright = "2025, Jeremy Deuel; Snakemake workflow: Niek Wit"

extensions = ["myst_parser", "sphinx_copybutton"]
myst_enable_extensions = ["colon_fence", "deflist"]
myst_heading_anchors = 3
source_suffix = {".md": "markdown"}
exclude_patterns = ["_build"]

html_theme = "furo"
html_title = "PARTRIDGE"
html_logo = "../partridge_logo.png"
html_static_path = []
html_theme_options = {
    "source_repository": "https://github.com/niekwit/PARTRIDGE/",
    "source_branch": "main",
    "source_directory": "docs/",
}

# (path, page name, one-line summary). Summaries are only needed for scripts
# without a module docstring or header comment.
SCRIPTS = [
    (
        "partridge/isa_hmmer2.py",
        "isa_hmmer2",
        "Step 2: extract chimeric reads "
        "whose soft-clipped sequence matches the IAP HMM (HMMER).",
    ),
    ("scripts/collect_insertions.R", "collect_insertions", None),
    ("partridge/collect_evidence.py", "collect_evidence", None),
    ("partridge/flag_novel_insertions.py", "flag_novel_insertions", None),
    ("partridge/strain_segments.py", "strain_segments", None),
    ("scripts/cluster_source_coverage.R", "cluster_source_coverage", None),
    ("partridge/calculate_vaf.R", "calculate_vaf", None),
    ("partridge/site_support.py", "site_support", None),
    ("partridge/classify_inheritance.R", "classify_inheritance", None),
    ("partridge/ervk_enrichment_qc.py", "ervk_enrichment_qc", None),
    ("partridge/check_strain_insertion.py", "check_strain_insertion", None),
    ("scripts/plot_novel_insertions_circos.R", "plot_novel_insertions_circos", None),
    ("scripts/plot_inherited_insertions.R", "plot_inherited_insertions", None),
    ("scripts/plot_snp_blocks.R", "plot_snp_blocks", None),
]

# Repository images used in the pages, copied next to them at build time
IMAGES = [
    "partridge/collect_evidence_algorithm.svg",
    "partridge/check_strain_insertion_pipeline.svg",
]


def _src(node):
    """Literal value of an AST node, or its source text."""
    if isinstance(node, ast.JoinedStr):  # f-string: keep the {fields}
        return "".join(
            v.value if isinstance(v, ast.Constant) else "{" + ast.unparse(v.value) + "}"
            for v in node.values
        )
    try:
        return ast.literal_eval(node)
    except ValueError:
        return ast.unparse(node)


def python_options(tree):
    """Rows (flags, required, default, help) of every add_argument call."""
    rows = []
    for node in ast.walk(tree):
        if not (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "add_argument"
        ):
            continue
        flags = [_src(a) for a in node.args]
        kw = {k.arg: _src(k.value) for k in node.keywords}
        if kw.get("nargs") in ("+", "*"):
            flags[-1] = f"{flags[-1]} …"
        positional = not str(flags[0]).startswith("-")
        required = positional or kw.get("required") is True
        default = kw.get("default", "")
        if kw.get("action") == "store_true":
            default = "off"
        rows.append(
            (
                ", ".join(f"`{f}`" for f in flags),
                "yes" if required else "",
                "" if default in ("", None) else f"`{default}`",
                str(kw.get("help", ""))
                .replace("|", "\\|")
                .replace("<", "\\<")
                .replace("\n", " "),
            )
        )
    rows.sort(key=lambda r: r[1] != "yes")
    return rows


def r_header(text):
    """The comment block at the top of an R script, without the # marks."""
    lines = []
    for line in text.splitlines():
        if line.startswith("#!"):
            continue
        if line.startswith("#"):
            lines.append(line[2:] if line.startswith("# ") else line[1:])
        elif line.strip() == "" and not lines:
            continue
        else:
            break
    return "\n".join(lines).strip()


def r_usage(text):
    """The usage string of an R script (usage <- paste(..., sep = "\\n"))."""
    m = re.search(r"usage <- paste\((.*?)sep = \"\\n\"\s*\)", text, re.S)
    if not m:
        return ""
    parts = re.findall(r'"((?:[^"\\]|\\.)*)"', m.group(1))
    return "\n".join(p.replace('\\"', '"') for p in parts)


def script_page(path, name, summary):
    with open(os.path.join(ROOT, path)) as fh:
        text = fh.read()
    lang = "Python" if path.endswith(".py") else "R"
    run = f"python {path}" if lang == "Python" else f"Rscript {path}"
    gh = f"https://github.com/niekwit/PARTRIDGE/blob/main/{path}"
    out = [f"# {name}", "", f"[`{path}`]({gh}) ({lang})", ""]
    if summary:
        out += [summary, ""]
    out += ["```bash", f"{run} --help", "```", ""]
    if lang == "Python":
        tree = ast.parse(text)
        doc = ast.get_docstring(tree)
        if doc:
            out += ["## Description", "", "```text", doc, "```", ""]
        rows = python_options(tree)
        if rows:
            out += [
                "## Options",
                "",
                "| Option | Required | Default | Description |",
                "|---|---|---|---|",
            ]
            out += [f"| {a} | {b} | {c} | {d} |" for a, b, c, d in rows]
            out.append("")
    else:
        header, usage = r_header(text), r_usage(text)
        if header:
            out += ["## Description", "", "```text", header, "```", ""]
        if usage:
            out += ["## Options", "", "```text", usage, "```", ""]
    return "\n".join(out)


def generate(app):
    gen = os.path.join(DOCS, "reference", "generated")
    shutil.rmtree(gen, ignore_errors=True)
    os.makedirs(gen)
    for path, name, summary in SCRIPTS:
        with open(os.path.join(gen, f"{name}.md"), "w") as fh:
            fh.write(script_page(path, name, summary))
    img = os.path.join(DOCS, "_images")
    os.makedirs(img, exist_ok=True)
    for path in IMAGES:
        shutil.copy(os.path.join(ROOT, path), img)


def setup(app):
    app.connect("builder-inited", generate)
