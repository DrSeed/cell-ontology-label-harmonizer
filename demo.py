# Self-contained demo: three simulated mouse-ovary studies with clashing labels, harmonised to Cell Ontology.
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from harmonize import TERMS, harmonise, marker_scores, match_name, coarse

STUDIES = {  # label used by each study -> true CL term of that cluster
    "study A": {"Oocyte": "CL:0000023", "OSE": "CL:2000064", "Pre-GC": "CL:4033066", "Cumulus GC": "CL:0000711",
                "Mural GC": "CL:4033067", "Theca interna": "CL:4052012", "Early luteal": "CL:4052046",
                "Endothelial": "CL:0000115", "B cells": "CL:0000236"},
    "study B": {"Germ cells": "CL:0000023", "Epithelium": "CL:2000064", "Granulosa": "CL:0000501",
                "Theca": "CL:0000503", "Luteal-Parm1": "CL:4052046", "Mixed Luteal": "CL:0000175",
                "Vascular": "CL:0000115", "Immune": "CL:0000236"},
    "study C": {"Ooc": "CL:0000023", "GC_1": "CL:0000711", "GC_2": "CL:4033067", "GC_Lytic": "CL:4052047",
                "Luteal 1": "CL:4052046", "TC": "CL:0000503", "Stroma 3": "CL:4052012", "EC": "CL:0000115"},
}


def simulate_cluster_means(study, rng, n_background=200):
    """Mean log-expression per cluster: background genes + each true term's markers (and its parent's)."""
    marker_genes = sorted({g for _, _, mk in TERMS.values() for g in mk})
    genes = marker_genes + [f"bg{i}" for i in range(n_background)]
    gi = {g: i for i, g in enumerate(genes)}
    base = rng.normal(1.0, 0.5, len(genes))
    means = []
    for label, cl in STUDIES[study].items():
        m = base + rng.normal(0, 0.35, len(genes))
        for term in sorted({cl, TERMS[cl][1]} - {None}):  # sorted: set order would vary run to run
            for g in TERMS[term][2]:
                if rng.uniform() < 0.85:  # not every marker is detected in every study
                    m[gi[g]] += rng.uniform(1.5, 3.0)
        means.append(m)
    return np.array(means), genes


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    rng = np.random.default_rng(3)
    rows, heat = [], []
    for study in STUDIES:
        means, genes = simulate_cluster_means(study, rng)
        for (label, truth), m in zip(STUDIES[study].items(), means):
            scores = marker_scores(m, means, genes)
            by_markers, by_name, status = harmonise(label, scores)
            rows.append({"study": study, "label": label, "true_term": TERMS[truth][0],
                         "name_only": TERMS[by_name][0] if by_name else "(no match)",
                         "markers": TERMS[by_markers][0], "status": status,
                         "name_correct": by_name == truth, "markers_correct": by_markers == truth,
                         "markers_correct_or_parent": by_markers in (truth, TERMS[truth][1]),
                         "coarse_label": TERMS[coarse(by_markers)][0]})
            heat.append([scores[cl] for cl in TERMS])
    res = pd.DataFrame(rows)
    res.to_csv("results/harmonised_labels.csv", index=False)
    summary = pd.DataFrame([
        {"approach": "name matching only", "pct_clusters_correct": round(100 * res.name_correct.mean(), 1)},
        {"approach": "marker matching", "pct_clusters_correct": round(100 * res.markers_correct.mean(), 1)},
        {"approach": "markers, allowing the parent term", "pct_clusters_correct": round(100 * res.markers_correct_or_parent.mean(), 1)},
        {"approach": "distinct labels before / after (fine) / after (coarse)",
         "pct_clusters_correct": f"{res.label.nunique()} / {res.markers.nunique()} / {res.coarse_label.nunique()}"},
        {"approach": "name-marker conflicts flagged", "pct_clusters_correct": int(res.status.str.startswith("CONFLICT").sum())},
    ])
    summary.to_csv("results/summary.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(19, 6.2), gridspec_kw={"width_ratios": [1.5, 0.8, 1]})
    H = np.array(heat)
    axes[0].imshow(H, cmap="RdBu_r", vmin=-3, vmax=3, aspect="auto")
    axes[0].set_xticks(range(len(TERMS)), [v[0] for v in TERMS.values()], rotation=60, ha="right", fontsize=8)
    axes[0].set_yticks(range(len(res)), [f"{s[-1]}: {l}" for s, l in zip(res.study, res.label)], fontsize=8)
    for i, (st, ok) in enumerate(zip(res.status, res.markers_correct_or_parent)):
        if st.startswith("CONFLICT"):
            axes[0].text(len(TERMS) - 0.4, i, "name conflict", fontsize=7, color="#c44e52", va="center")
    axes[0].set_title("Marker-set z-scores: each study's clusters vs Cell Ontology terms")

    axes[1].barh(summary.approach[:3], summary.pct_clusters_correct[:3].astype(float), color=["#bbbbbb", "#4c72b0", "#55a868"])
    axes[1].invert_yaxis()
    axes[1].set_xlim(0, 100)
    axes[1].set_xlabel("% of 25 clusters mapped to the right term")
    axes[1].set_title("Names mislead; markers don't")
    axes[1].tick_params(axis="y", labelsize=8)

    comp = pd.crosstab(res.study, res.coarse_label)
    left = np.zeros(len(comp))
    cmap = plt.get_cmap("tab10")
    for k, col in enumerate(comp.columns):
        axes[2].barh(comp.index, comp[col], left=left, color=cmap(k % 10), label=col)
        left += comp[col].values
    axes[2].set_xlabel("clusters per harmonised (top-level) term")
    axes[2].set_title(f"{res.label.nunique()} raw labels -> {res.coarse_label.nunique()} shared terms:\nstudies become comparable")
    axes[2].legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2)
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=110)
    print(res[["study", "label", "true_term", "name_only", "markers", "status"]].to_string(index=False))
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
