# Cell Ontology Label Harmoniser

> "GC_Lytic", "Luteal 1", "Luteal-Parm1" and "Mixed Luteal" may all be the same cells. Only the markers know.

## Demo Output

![Demo](figures/demo.png)

Produced by `demo.py`. Three simulated mouse-ovary studies use 25 different cluster names. Left: each cluster's marker-set score against Cell Ontology (CL) terms. Middle: accuracy of name matching against marker matching. Right: the studies' compositions after mapping to shared terms.

## Why This Exists

Cross-study single-cell integration breaks down at the labels. In the female reproductive tract, Ong et al. (*Science Advances* 2026) found that clusters called "Mixed Luteal", "Luteal-Parm1", "GC_Lytic" and "Luteal 1" in different papers share marker genes. Nineteen groups held a four-day consensus meeting to agree on Cell Ontology terms, parent-child relations and marker sets for ovary, fallopian tube and uterus.

This repo turns that table into a tool. Give it a cluster's label and its expression, and it returns a CL term. It also tells you when the label and the markers disagree.

## How It Works

1. **Ontology.** 13 mouse ovary terms with real CL IDs, parents (for example, cumulus and mural granulosa → granulosa cell) and marker genes. All are taken from Table 1 of the paper.
2. **Name matching.** Normalise the label, expand abbreviations (GC → granulosa, TC → theca), then try a synonym lookup, containment and fuzzy matching.
3. **Marker matching.** For each term, take the mean z-score of its markers in this cluster against the study's other clusters. Then go top-down: pick the best top-level term, and descend to a child only if the child's own markers are clearly up (z > 1).
4. **Decide.**
   - Markers set the term.
   - A name that agrees, or names the parent or child, confirms it.
   - A name that points elsewhere is flagged as a **conflict**, not silently overwritten.
5. **Roll up** to top-level terms when studies annotate at different depths.

## What the Demo Shows

| Result | Value |
|--------|-------|
| Clusters correct, name matching only | 72% |
| Clusters correct, marker matching | 100% |
| Raw labels → fine terms → top-level terms | 25 → 13 → 8 |
| Conflicts flagged | 1: "GC_Lytic" reads as granulosa but expresses late-luteal markers |

Names fail in three ways. Some are too coarse ("GC_1"). Some are uninformative ("Stroma 3", "Immune"). Some are actively misleading ("GC_Lytic").

## When NOT to Use This

- **Other tissues as they stand.** The term table covers the mouse ovary only. Extend `TERMS` from the paper's fallopian tube and uterus tables, or from the full CL OBO file.
- **Novel states.** A cluster whose markers fit no term will be forced onto the nearest one. Inspect low-scoring clusters before trusting the mapping.
- **Stromal cells.** The paper itself notes that ovarian stroma has no established markers and is defined by *absence*. Marker scoring can't do that well.

## The Uncomfortable Truth

Marker sets are consensus, not ground truth. The paper calls them "combinatorial signatures" of enriched (not exclusive) expression, and they differ between platforms and species. Harmonisation makes studies comparable. It doesn't make every original annotation right, and a conflict flag is a prompt to look again, not a verdict.

## Further Reading

- Ong H. T. et al. "Standardizing Cell Ontology terms for cross-study integration in the female reproductive tract." Science Advances (2026). doi:10.1126/sciadv.aef2358
- Diehl A. D. et al. "The Cell Ontology 2016: enhanced content, modularization, and ontology interoperability." Journal of Biomedical Semantics (2016).
- Osumi-Sutherland D. et al. "Cell type ontologies of the Human Cell Atlas." Nature Cell Biology (2021).
