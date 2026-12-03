# Harmonise free-text cell-type labels to Cell Ontology terms using names AND marker genes.
import difflib
import re
import numpy as np

# Mouse ovary terms, CL IDs, parents and marker genes from Table 1 of Ong et al., Sci. Adv. 2026.
TERMS = {
    "CL:0000023": ("oocyte", None, ["Gdf9", "Kit", "Lhx8", "Nobox", "Sohlh1", "Zp3"]),
    "CL:2000064": ("ovarian surface epithelial cell", None, ["Krt18", "Krt19", "Krt7", "Lgals7", "Upk1b", "Upk3b"]),
    "CL:4033066": ("pre-granulosa cell", None, ["Foxl2", "Kitl", "Wnt4", "Wnt6"]),
    "CL:0000501": ("granulosa cell", None, ["Amh", "Areg", "Btc", "Cyp19a1", "Ereg", "Fgfr1"]),
    "CL:0000711": ("cumulus granulosa cell", "CL:0000501", ["Col18a1", "Fndc5", "Gatm", "Kctd14"]),
    "CL:4033067": ("mural granulosa cell", "CL:0000501", ["Cited2", "Ephx2", "Grem1", "Gsta4", "Hsd17b1", "Inhba"]),
    "CL:0000503": ("theca cell", None, ["Aldh1a1", "Cyp11a1", "Dlk1", "Lhcgr", "Notch3", "Ptch1"]),
    "CL:4052012": ("interna theca cell", "CL:0000503", ["Apoa1", "Cyp17a1", "Plin2"]),
    "CL:0000175": ("luteal cell", None, ["Adamts1", "Cdkn1a", "Cemip", "Loxl2", "Mrap", "Mt2", "Onecut2"]),
    "CL:4052046": ("early luteal cell", "CL:0000175", ["Parm1", "Prlr", "Star"]),
    "CL:4052047": ("late luteal cell", "CL:0000175", ["Akr1c18", "Nupr1", "Ptgfr"]),
    "CL:0000115": ("endothelial cell", None, ["Cd34", "Cdh5", "Emcn", "Pecam1"]),
    "CL:0000236": ("B cell", None, ["Cd19", "Cd79a", "Ptprc"]),
}
SYNONYMS = {"germ cell": "CL:0000023", "ose": "CL:2000064", "surface epithelium": "CL:2000064",
            "epithelium": "CL:2000064", "pregc": "CL:4033066", "squamous granulosa": "CL:4033066",
            "cumulus": "CL:0000711", "mural": "CL:4033067", "theca interna": "CL:4052012",
            "corpus luteum": "CL:0000175", "luteal": "CL:0000175", "vascular": "CL:0000115", "b cells": "CL:0000236"}
ABBREV = {"gc": "granulosa", "tc": "theca", "lc": "luteal", "ec": "endothelial", "ooc": "oocyte"}


def normalise(label):
    words = re.sub(r"[^a-z ]", " ", label.lower().replace("-", " ").replace("_", " ")).split()
    return " ".join(ABBREV.get(w, w) for w in words if not w.isdigit())


def match_name(label, cutoff=0.6):
    """Best CL term by name: exact synonym, else fuzzy match against term names and synonyms."""
    q = normalise(label)
    choices = {name: cl for cl, (name, _, _) in TERMS.items()} | SYNONYMS
    if q in choices:
        return choices[q], 1.0
    ratio = {c: difflib.SequenceMatcher(None, q, c).ratio() for c in choices}
    scored = [(r, c) for c, r in ratio.items()]
    # containment beats fuzzy similarity; among contained matches, the closest wins
    scored += [(0.9 + 0.1 * ratio[c], c) for c in choices if len(q) > 3 and q in c]           # "early luteal"
    scored += [(0.85 + 0.1 * ratio[c], c) for c in choices if c in q.split() or (len(c) > 4 and c in q)]  # "mixed luteal"
    best_score, best = max(scored)
    return (choices[best], round(best_score, 2)) if best_score >= cutoff else (None, round(best_score, 2))


def marker_scores(cluster_mean, all_means, genes):
    """z-score of the cluster's mean expression of each term's own markers, versus all clusters."""
    gi = {g: i for i, g in enumerate(genes)}
    z = (cluster_mean - all_means.mean(0)) / (all_means.std(0) + 1e-9)
    return {cl: float(np.mean([z[gi[g]] for g in mk if g in gi])) for cl, (_, _, mk) in TERMS.items()}


def match_markers(scores, child_threshold=1.0):
    """Top-down: pick the best top-level term, then descend to a child only if its own markers are up."""
    roots = [cl for cl, (_, parent, _) in TERMS.items() if parent is None]
    best = max(roots, key=scores.get)
    children = [cl for cl, (_, parent, _) in TERMS.items() if parent == best]
    if children:
        top_child = max(children, key=scores.get)
        if scores[top_child] > child_threshold:
            return top_child
    return best


def related(a, b):
    """Same term, or one is the other's parent."""
    return a == b or TERMS[a][1] == b or TERMS[b][1] == a


def harmonise(label, scores):
    """Markers decide; the name confirms. Disagreement is flagged instead of silently resolved."""
    by_markers = match_markers(scores)
    by_name, name_score = match_name(label)
    if by_name is None:
        status = "name unmatched"
    elif related(by_name, by_markers):
        status = "agree"
    else:
        status = "CONFLICT: name says " + TERMS[by_name][0]
    return by_markers, by_name, status


def coarse(cl):
    """Roll a term up to its top-level parent, for cross-study comparisons."""
    return TERMS[cl][1] or cl
