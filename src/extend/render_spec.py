"""Render anatomy_spec.toml as a Markdown table for reading (the TOML stays the source).

    src/extend/.venv/bin/python src/extend/render_spec.py [OUT.md]
"""
import os
import sys
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
FIELDS = ("value", "source", "ref", "rule", "status")


def fmt(v):
    if isinstance(v, float):
        return ("%.2f" % v).rstrip("0").rstrip(".")
    if isinstance(v, list):
        return ", ".join(fmt(x) for x in v)
    if isinstance(v, dict):
        return "; ".join("%s %s" % (k, fmt(x)) for k, x in v.items())
    return str(v).replace("|", "/")


def rows(name, node, out):
    """One row per leaf entry; a table whose keys include 'value' or 'status' is one entry."""
    if not isinstance(node, dict):
        out.append((name, {"value": node}))
        return
    if any(k in node for k in ("value", "status", "points")):
        out.append((name, node))
        return
    for k, v in node.items():
        rows("%s.%s" % (name, k) if name else k, v, out)


def main():
    spec = tomllib.load(open(os.path.join(HERE, "anatomy_spec.toml"), "rb"))
    out_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "..", "studies", "normal_spine", "anatomy_spec.md")
    src = spec.get("sources", {})
    lines = ["# %s: anatomy spec" % spec["meta"]["title"], "",
             "Generated from `src/extend/anatomy_spec.toml` (version %s, %s) by `src/extend/render_spec.py`; edit the TOML, not this file." % (spec["meta"]["version"], spec["meta"]["date"]),
             "", "Merge rule: sizes and positions from measurements in living people; internal shape from histology and the textbook; "
             "the assembly and RADO-only structures from RADO, refit to the textbook column. Status *provisional* marks a choice still open.", ""]
    for section, node in spec.items():
        if section in ("meta", "sources"):
            continue
        entries = []
        rows("", node, entries)
        lines += ["## %s" % section.capitalize(), "", "| Item | Value | Source | Reference / rule | Status |", "|---|---|---|---|---|"]
        for name, e in entries:
            extra = {k: v for k, v in e.items() if k not in FIELDS}
            value = fmt(e.get("value", "")) if "value" in e else ""
            if "points" in e:
                value = "; ".join("%s%+.0f%%: %s mm" % (p[0], 100 * p[1], fmt(p[2])) for p in e["points"])
            if extra:
                value = (value + "<br>" if value else "") + "<br>".join("*%s*: %s" % (k, fmt(v)) for k, v in extra.items() if k != "points")
            ref = " ".join(x for x in (fmt(e.get("ref", "")), fmt(e.get("rule", ""))) if x)
            lines.append("| %s | %s | %s | %s | %s |" % (name or section, value, fmt(e.get("source", "")), ref, fmt(e.get("status", ""))))
        lines.append("")
    lines += ["## Sources", ""] + ["- **%s**: %s" % (k, v) for k, v in src.items()] + [""]
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    open(out_path, "w").write("\n".join(lines))
    print("wrote", os.path.abspath(out_path), "(%d lines)" % len(lines))


if __name__ == "__main__":
    main()
