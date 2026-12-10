#!/usr/bin/env python3
"""
lemma_graph.py
Radical Blueprinting Research (RBR) shared LaTeX lemma-graph parser.

Reads a LaTeX paper (a main file with \\input/\\include, or a list of section
files) and builds the internal dependency graph of its numbered statements:

  * nodes: theorem-like environments that carry a \\label (theorem, lemma,
    proposition, corollary, definition, remark, claim, conjecture), plus
    sections;
  * edges: statement X -> statement Y when the statement or proof of X
    references Y (via \\ref, \\eqref, \\cref, \\Cref, \\autoref). Equation
    labels are resolved to the statement whose statement or proof defines them;
  * imports: \\cite keys used inside each statement or proof, with the optional
    locator text (for example "Theorem~1"), to seed an imported-results table.

Proofs are attached to the statement named in "\\begin{proof}[Proof of ...\\ref{X}]"
when present, otherwise to the nearest preceding statement.

Outputs (any subset): JSON, Graphviz DOT, Mermaid, CSV edge list, and a PNG
drawing (requires matplotlib and networkx).

Usage:
    python lemma_graph.py paper.tex --root . --json graph.json --dot graph.dot \\
        --mermaid graph.mmd --png graph.png --csv edges.csv
    python lemma_graph.py sections/*.tex --json graph.json

The parser is regex based. It handles the common amsthm idioms; it does not
expand user macros, and it ignores commented-out text.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

ENV_KINDS = ["theorem", "lemma", "proposition", "corollary", "definition",
             "remark", "claim", "conjecture"]
ENV_RE = re.compile(r"\\begin\{(" + "|".join(ENV_KINDS) + r")\}(\[(?P<title>[^\]]*)\])?")
END_RE = {k: re.compile(r"\\end\{" + k + r"\}") for k in ENV_KINDS}
PROOF_BEGIN = re.compile(r"\\begin\{proof\}(\[(?P<title>(?:[^\[\]]|\[[^\]]*\])*)\])?")
PROOF_END = re.compile(r"\\end\{proof\}")
LABEL_RE = re.compile(r"\\label\{([^}]*)\}")
REF_RE = re.compile(r"\\(?:eq|c|C|auto)?ref\{([^}]*)\}")
CITE_RE = re.compile(r"\\cite(?:\[(?P<loc>[^\]]*)\])?\{(?P<keys>[^}]*)\}")
SECTION_RE = re.compile(r"\\(section|subsection)\*?\{([^}]*)\}")
INPUT_RE = re.compile(r"\\(?:input|include)\{([^}]*)\}")


def strip_comments(text: str) -> str:
    return re.sub(r"(?<!\\)%.*", "", text)


def expand_inputs(path: Path, root: Path, seen=None) -> str:
    seen = seen or set()
    if path in seen:
        return ""
    seen.add(path)
    text = strip_comments(path.read_text(encoding="utf-8", errors="replace"))

    def repl(m):
        name = m.group(1)
        cands = [root / name, root / (name + ".tex"), path.parent / name, path.parent / (name + ".tex")]
        # also try basename lookups next to the main file (flat uploads)
        base = Path(name).name
        cands += [path.parent / base, path.parent / (base + ".tex")]
        for c in cands:
            if c.is_file():
                return expand_inputs(c, root, seen)
        sys.stderr.write(f"warning: could not resolve \\input{{{name}}}\n")
        return ""

    return INPUT_RE.sub(repl, text)


def parse(text: str, attach_prose: bool = True) -> dict:
    nodes: dict[str, dict] = {}
    order: list[str] = []
    # positions of statements
    blocks = []  # (start, end, kind, title, label)
    pos = 0
    while True:
        m = ENV_RE.search(text, pos)
        if not m:
            break
        kind = m.group(1)
        e = END_RE[kind].search(text, m.end())
        end = e.end() if e else len(text)
        body = text[m.end(): e.start() if e else len(text)]
        lab = LABEL_RE.search(body)
        label = lab.group(1) if lab else f"{kind}@{m.start()}"
        blocks.append((m.start(), end, kind, (m.group("title") or "").strip(), label, body))
        pos = end
    # sections and numbering by section
    sections = [(m.start(), m.group(1), m.group(2)) for m in SECTION_RE.finditer(text)]
    appendix_at = text.find("\\appendix")

    def section_of(p):
        sec_no, sub_no, name = 0, 0, ""
        app = appendix_at >= 0 and p > appendix_at
        letters = 0
        for s_pos, kind, title in sections:
            if s_pos > p:
                break
            if kind == "section":
                if appendix_at >= 0 and s_pos > appendix_at:
                    letters += 1
                else:
                    sec_no += 1
                sub_no = 0
                name = title
        tag = chr(ord("A") + letters - 1) if app and letters else str(sec_no)
        return tag, name

    counters = defaultdict(int)
    for start, end, kind, title, label, body in blocks:
        sec, secname = section_of(start)
        counters[sec] += 1
        number = f"{sec}.{counters[sec]}"
        nodes[label] = {"label": label, "kind": kind, "title": title, "number": number,
                        "section": sec, "section_title": secname, "start": start, "end": end,
                        "statement_refs": [], "proof_refs": [], "cites": [], "eq_labels": []}
        order.append(label)
        for lm in LABEL_RE.finditer(body):
            if lm.group(1) != label:
                nodes[label]["eq_labels"].append(lm.group(1))
        nodes[label]["statement_refs"] = REF_RE.findall(body)
        for cm in CITE_RE.finditer(body):
            for key in cm.group("keys").split(","):
                nodes[label]["cites"].append({"key": key.strip(), "locator": (cm.group("loc") or "").replace("~", " "), "where": "statement"})
    # proofs
    proof_spans = []
    for m in PROOF_BEGIN.finditer(text):
        e = PROOF_END.search(text, m.end())
        body = text[m.end(): e.start() if e else len(text)]
        proof_spans.append((m.start(), e.end() if e else len(text)))
        title = m.group("title") or ""
        owner = None
        tr = REF_RE.findall(title)
        if tr and tr[0] in nodes:
            owner = tr[0]
        else:
            prev = [lab for lab in order if nodes[lab]["end"] <= m.start()]
            owner = prev[-1] if prev else None
        if owner is None:
            continue
        nodes[owner]["proof_refs"] += REF_RE.findall(body)
        for lm in LABEL_RE.finditer(body):
            nodes[owner]["eq_labels"].append(lm.group(1))
        for cm in CITE_RE.finditer(body):
            for key in cm.group("keys").split(","):
                nodes[owner]["cites"].append({"key": key.strip(), "locator": (cm.group("loc") or "").replace("~", " "), "where": "proof"})
    # prose between a statement and the next statement (outside proofs) is
    # attributed to the preceding statement with where="prose". Papers often
    # prove a proposition in running text after stating it.
    if attach_prose:
        bounds = [(nodes[l]["end"], l) for l in order]
        starts = [nodes[l]["start"] for l in order] + [len(text)]
        for idx, (endpos, lab) in enumerate(bounds):
            seg_start, seg_end = endpos, starts[idx + 1]
            # stop at the next \section to avoid crossing section boundaries
            sec_m = re.compile(r"\\section\*?\{").search(text, seg_start, seg_end)
            if sec_m:
                seg_end = sec_m.start()
            chunk = []
            cur = seg_start
            for ps, pe in proof_spans:
                if pe <= seg_start or ps >= seg_end:
                    continue
                chunk.append(text[cur:max(cur, ps)])
                cur = max(cur, pe)
            chunk.append(text[cur:seg_end])
            prose = "".join(chunk)
            nodes[lab].setdefault("prose_refs", [])
            nodes[lab]["prose_refs"] += REF_RE.findall(prose)
            for lm in LABEL_RE.finditer(prose):
                nodes[lab]["eq_labels"].append(lm.group(1))
            for cm in CITE_RE.finditer(prose):
                for key in cm.group("keys").split(","):
                    nodes[lab]["cites"].append({"key": key.strip(), "locator": (cm.group("loc") or "").replace("~", " "), "where": "prose"})
    # free-standing equation labels between statements: attach to the next statement that cites them? keep map to section
    eq_owner = {}
    for lab in order:
        for el in nodes[lab]["eq_labels"]:
            eq_owner[el] = lab
    for m in LABEL_RE.finditer(text):
        el = m.group(1)
        if el in nodes or el in eq_owner:
            continue
        sec, _ = section_of(m.start())
        eq_owner[el] = f"sec:{sec}"
    # section labels
    sec_labels = {}
    for m in SECTION_RE.finditer(text):
        after = text[m.end(): m.end() + 200]
        lm = re.match(r"\s*\\label\{([^}]*)\}", after)
        if lm and m.group(1) == "section":
            sec_labels[lm.group(1)] = section_of(m.start() + 1)[0]
    # edges
    edges = []
    for lab in order:
        for where in ("statement_refs", "proof_refs", "prose_refs"):
            for r in nodes[lab].get(where, []):
                tgt = r if r in nodes else eq_owner.get(r)
                if r in sec_labels:
                    tgt = f"sec:{sec_labels[r]}"
                if tgt and tgt != lab:
                    edges.append({"from": lab, "to": tgt, "via": r, "where": where.split("_")[0]})
    # dedupe
    seen = set()
    uniq = []
    for e_ in edges:
        k = (e_["from"], e_["to"])
        if k not in seen:
            seen.add(k)
            uniq.append(e_)
    cites = defaultdict(list)
    for lab in order:
        for c in nodes[lab]["cites"]:
            cites[c["key"]].append({"used_in": lab, "number": nodes[lab]["number"], "locator": c["locator"], "where": c["where"]})
    # cites outside statements (context paragraphs)
    all_cites = defaultdict(int)
    for cm in CITE_RE.finditer(text):
        for key in cm.group("keys").split(","):
            all_cites[key.strip()] += 1
    for n_ in nodes.values():
        n_.pop("start"), n_.pop("end")
    return {"nodes": [nodes[l] for l in order], "edges": uniq, "imports": dict(cites),
            "citation_counts": dict(all_cites), "section_labels": sec_labels}


def short(node):
    k = node["kind"][:4].capitalize() + "."
    return f"{k} {node['number']}" + (f" {node['title']}" if node["title"] else "")


def to_dot(g):
    lines = ["digraph lemmas {", "  rankdir=BT;", '  node [shape=box, fontname="Arial", fontsize=10];']
    for n_ in g["nodes"]:
        lines.append(f'  "{n_["label"]}" [label="{short(n_)}"];')
    for e in g["edges"]:
        lines.append(f'  "{e["from"]}" -> "{e["to"]}";')
    lines.append("}")
    return "\n".join(lines)


def to_mermaid(g):
    ids = {n_["label"]: f"n{i}" for i, n_ in enumerate(g["nodes"])}
    out = ["graph BT"]
    for n_ in g["nodes"]:
        out.append(f'  {ids[n_["label"]]}["{short(n_)}"]')
    for e in g["edges"]:
        a, b = ids.get(e["from"]), ids.get(e["to"])
        if a and b:
            out.append(f"  {a} --> {b}")
    return "\n".join(out)


def draw_png(g, path, title=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import networkx as nx
    G = nx.DiGraph()
    labels = {}
    for n_ in g["nodes"]:
        if n_["kind"] in ("remark", "definition"):
            continue
        G.add_node(n_["label"], section=n_["section"])
        labels[n_["label"]] = {"theorem": "Thm", "lemma": "Lem", "proposition": "Prop", "corollary": "Cor",
                               "claim": "Claim", "conjecture": "Conj"}.get(n_["kind"], n_["kind"][:4]) + "\n" + n_["number"]
    dashed = []
    # explicit statement/proof references first; prose references only when they
    # keep the drawing acyclic (prose often contains forward pointers)
    for e in sorted(g["edges"], key=lambda e_: e_["where"] == "prose"):
        if e["from"] in G and e["to"] in G:
            if e["where"] == "prose" and (nx.has_path(G, e["to"], e["from"]) if G.has_node(e["to"]) else False):
                continue
            G.add_edge(e["from"], e["to"])
            if e["where"] == "prose":
                dashed.append((e["from"], e["to"]))
    # layered layout: depth = longest path to a sink
    depth = {}
    def d(nd):
        if nd in depth:
            return depth[nd]
        succ = list(G.successors(nd))
        depth[nd] = 0 if not succ else 1 + max(d(s) for s in succ)
        return depth[nd]
    try:
        for nd in G.nodes:
            d(nd)
    except RecursionError:
        depth = {nd: 0 for nd in G.nodes}
    layers = defaultdict(list)
    for nd, k in depth.items():
        layers[k].append(nd)
    pos = {}
    for k, nds in layers.items():
        nds.sort(key=lambda s: [int(p) if p.isdigit() else ord(p) for p in G.nodes[s]["section"]])
        for i, nd in enumerate(nds):
            pos[nd] = ((i - (len(nds) - 1) / 2) * 1.5, k * 1.5)
    secs = sorted({G.nodes[n]["section"] for n in G.nodes})
    palette = ["#19376D", "#B8860B", "#3A6EA5", "#856404", "#1A5C2A", "#8B1A1A", "#5B4B8A", "#2F6F6F", "#7A5C2E"]
    colors = [palette[secs.index(G.nodes[n]["section"]) % len(palette)] for n in G.nodes]
    width = max(9, 1.0 * max(len(v_) for v_ in layers.values()) + 2)
    fig, ax = plt.subplots(figsize=(min(width, 22), 1.1 * (max(layers) + 1) + 1.5))
    solid = [e for e in G.edges if e not in set(dashed)]
    nx.draw_networkx_edges(G, pos, edgelist=solid, ax=ax, arrows=True, arrowstyle="-|>", arrowsize=10, edge_color="#7F93B5",
                           width=1.0, node_size=1500, connectionstyle="arc3,rad=0.05")
    nx.draw_networkx_edges(G, pos, edgelist=dashed, ax=ax, arrows=True, arrowstyle="-|>", arrowsize=9, edge_color="#B8860B",
                           width=0.9, style="dashed", node_size=1500, connectionstyle="arc3,rad=0.05")
    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=colors, node_size=1500, node_shape="s", alpha=0.95)
    nx.draw_networkx_labels(G, pos, labels={n: labels[n] for n in G.nodes}, ax=ax, font_size=8, font_color="white",
                            font_family="DejaVu Sans")
    for i, s in enumerate(secs):
        ax.scatter([], [], c=palette[i % len(palette)], marker="s", label=f"Section {s}")
    ax.legend(loc="upper left", fontsize=7, frameon=False, ncol=min(len(secs), 5))
    if title:
        ax.set_title(title, fontsize=10, color="#19376D")
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="+", help="main .tex file, or several section files in order")
    ap.add_argument("--root", default=None, help="directory used to resolve \\input paths")
    ap.add_argument("--json"); ap.add_argument("--dot"); ap.add_argument("--mermaid")
    ap.add_argument("--csv"); ap.add_argument("--png"); ap.add_argument("--title", default="")
    ap.add_argument("--no-prose", action="store_true", help="only use refs inside statements and proof environments")
    a = ap.parse_args()
    text = ""
    for f in a.inputs:
        p = Path(f)
        text += expand_inputs(p, Path(a.root) if a.root else p.parent) + "\n"
    g = parse(text, attach_prose=not a.no_prose)
    if a.json:
        Path(a.json).write_text(json.dumps(g, indent=2))
    if a.dot:
        Path(a.dot).write_text(to_dot(g))
    if a.mermaid:
        Path(a.mermaid).write_text(to_mermaid(g))
    if a.csv:
        with open(a.csv, "w", newline="") as fh:
            wr = csv.writer(fh)
            wr.writerow(["from", "from_number", "to", "via", "where"])
            num = {n_["label"]: n_["number"] for n_ in g["nodes"]}
            for e in g["edges"]:
                wr.writerow([e["from"], num.get(e["from"], ""), e["to"], e["via"], e["where"]])
    if a.png:
        draw_png(g, a.png, a.title)
    print(json.dumps({"statements": len(g["nodes"]), "edges": len(g["edges"]),
                      "cited_keys": len(g["citation_counts"]), "imports_inside_statements_or_proofs": len(g["imports"])}))


if __name__ == "__main__":
    main()
