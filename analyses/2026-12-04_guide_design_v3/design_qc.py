# /// script
# requires-python = ">=3.13"
# dependencies = [
#     "econstyle",
#     "marimo>=0.25.2",
#     "matplotlib==3.11.2",
#     "pandas==3.1.1",
# ]
#
# [tool.uv.sources]
# econstyle = { path = "/Users/emattei/.claude/skills/economist-design", editable = true }
# ///

import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium", auto_download=["html"])


@app.cell(hide_code=True)
def title(mo):
    mo.md(r"""
    # Guide design v3: what the library targets

    The hiPSC-to-endothelial-cell screen's guide library, as
    `results/2026-12-04_guide_design_v3` reports it: where each guide maps, which
    element it tests, what the IGVF export calls that element, and which pairs an
    inference would test.

    This notebook reads the design and reports it. It computes nothing the
    pipeline has not already decided, so every number here is traceable to a
    table in that folder; `run.sh` beside this file rebuilds them.
    """)
    return


@app.cell
def import_marimo():
    import marimo as mo

    return (mo,)


@app.cell
def imports(mo):
    from pathlib import Path

    import econstyle as es
    import matplotlib.pyplot as plt
    import pandas as pd

    # The look-alike fonts; without them figures fall back to DejaVu.
    es.fonts.ensure()
    # marimo shows figures as SVG, with labels as real text: sharp at any zoom
    plt.rcParams["savefig.format"] = "svg"
    plt.rcParams["svg.fonttype"] = "none"

    mo.md("`econstyle` loaded, fonts ready.")
    return Path, es, pd


@app.cell(hide_code=True)
def md_get_data(mo):
    mo.md(r"""
    ## The tables

    Four of the five steps write a table this notebook reads. `alignments/` says
    where a guide's protospacer is, `elements/` which element it tests,
    `igvf/` how the design is described for submission, and `pairs/` what an
    inference would test.
    """)
    return


@app.cell
def get_data(Path, mo, pd):
    DESIGN = Path(mo.notebook_dir()).parents[1] / "results" / "2026-12-04_guide_design_v3"

    alignment = pd.read_csv(DESIGN / "alignments" / "guide_genome_annotation.tsv", sep="\t")
    mapping = pd.read_csv(DESIGN / "elements" / "guide_element_mapping.tsv", sep="\t")
    igvf = pd.read_csv(DESIGN / "igvf" / "guide_metadata.tsv", sep="\t")
    pairs_qc = pd.read_csv(DESIGN / "pairs" / "qc.tsv", sep="\t")
    flagged = pd.read_csv(DESIGN / "guides_matching_without_pam.tsv", sep="\t")

    mo.md(
        f"- `{DESIGN.name}`\n"
        f"- alignment: **{len(alignment):,}** rows, **{alignment['alias'].nunique():,}** entries\n"
        f"- element mapping: **{len(mapping):,}** rows\n"
        f"- IGVF metadata: **{len(igvf):,}** rows\n"
        f"- flagged without a PAM: **{len(flagged)}**"
    )
    return alignment, flagged, igvf, mapping, pairs_qc


@app.cell(hide_code=True)
def md_classes(mo):
    mo.md(r"""
    ## What each guide does

    `target_class` is decided per site, from the alignment and the element BED:
    `targeting` overlaps an element, `safe_targeting` maps but overlaps none, and
    `non_targeting` has no PAM-bearing site at all. A guide with two sites that
    differ really is doing two things, so these are counted per guide below,
    taking its single class where it has one.
    """)
    return


@app.cell
def classes(mapping, mo, pd):
    per_guide = mapping.groupby("guide_id")["target_class"].agg(
        lambda s: s.iloc[0] if s.nunique() == 1 else "mixed"
    )
    class_counts = per_guide.value_counts()
    class_counts = class_counts.reindex(
        [c for c in ("targeting", "safe_targeting", "non_targeting", "mixed") if c in class_counts]
    )

    mo.ui.table(
        pd.DataFrame({"guides": class_counts}).reset_index(names="target_class"),
        selection=None,
    )
    return (class_counts,)


@app.cell
def plot_classes(class_counts, es):
    with es.style("editorial", medium="notebook"):
        fig_classes, _ax = es.figure("2col", plot_height=150)
        _colours = es.palette(n=2)
        # One colour for the guides that test something, a second for the rest.
        _bar_colours = [
            _colours[0] if name == "targeting" else _colours[1] for name in class_counts.index
        ]
        _bars = _ax.bar(
            [n.replace("_", " ") for n in class_counts.index],
            class_counts.to_numpy(),
            color=_bar_colours,
        )
        _ax.bar_label(_bars, fmt="{:,.0f}", padding=3)
        _ax.set_ylim(0, class_counts.max() * 1.15)
        es.chrome(
            fig_classes,
            "Almost every guide tests an element",
            "Guides by what they target, hiPSC-to-EC library",
            source="Source: results/2026-12-04_guide_design_v3/elements",
        )
    fig_classes
    return


@app.cell(hide_code=True)
def md_no_site(mo):
    mo.md(r"""
    ## `no_site` holds two different things

    `site_class` counts the sites whose genomic PAM matches, so `no_site` means
    "no PAM-bearing site" and not "absent from the genome". Two entries do match
    the genome exactly, at a position with no `NGG` 3' of it: the nuclease
    cannot act there, but they are not guides that target nothing. Both sit one
    base from a real targeting guide inside a tiled element.

    `element_mapping` calls them `non_targeting`. Whether they belong in a
    calibration's control set is a judgement, not a fact, so they are flagged
    here and left in place.
    """)
    return


@app.cell
def no_site(alignment, mo):
    per_entry = alignment.drop_duplicates("alias")
    no_site = per_entry[per_entry["site_class"] == "no_site"]
    matched = no_site[no_site["n_matches"] > 0]

    mo.md(
        f"- `no_site` entries: **{len(no_site):,}**\n"
        f"- of those, absent from the genome: **{len(no_site) - len(matched):,}**\n"
        f"- of those, matching with no PAM: **{len(matched)}** "
        f"(`{'`, `'.join(matched['alias'])}`)"
    )
    return


@app.cell
def flagged_table(flagged, mo):
    mo.ui.table(
        flagged[
            [
                "alias",
                "chr",
                "start",
                "strand",
                "genomic_pam",
                "nearest_targeting_guide",
                "nearest_guide_distance_bp",
                "nearest_guide_element",
            ]
        ],
        selection=None,
    )
    return


@app.cell(hide_code=True)
def md_elements(mo):
    mo.md(r"""
    ## How well each element is covered

    An element's power depends on how many guides hit it. The count below is per
    element, over the targeting guides only.
    """)
    return


@app.cell
def elements(mapping, mo):
    targeting = mapping[mapping["target_class"] == "targeting"]
    per_element = targeting.groupby("element_id")["guide_id"].nunique()

    mo.md(
        f"- elements with at least one guide: **{len(per_element):,}**\n"
        f"- guides per element: median **{per_element.median():.0f}**, "
        f"range **{per_element.min()}**-**{per_element.max()}**\n"
        f"- elements with fewer than 5 guides: **{(per_element < 5).sum():,}**"
    )
    return (per_element,)


@app.cell
def plot_elements(es, per_element):
    _counts = per_element.value_counts().sort_index()
    # Past 20 guides the tail is long and thin; fold it into one bar.
    _head = _counts[_counts.index <= 20]
    _tail = _counts[_counts.index > 20].sum()

    with es.style("editorial", medium="notebook"):
        fig_elements, _ax = es.figure("2col", plot_height=150)
        _colours = es.palette(n=2)
        _labels = [str(i) for i in _head.index] + (["21+"] if _tail else [])
        _values = list(_head.to_numpy()) + ([_tail] if _tail else [])
        # The thin end is the design's weak spot, so it carries the second colour.
        _bar_colours = [
            _colours[1] if lab.isdigit() and int(lab) < 5 else _colours[0] for lab in _labels
        ]
        _ax.bar(_labels, _values, color=_bar_colours)
        _ax.set_xlabel("guides on the element")
        es.chrome(
            fig_elements,
            "Most elements carry a full complement of guides",
            "Elements by how many targeting guides hit them",
            source="Source: results/2026-12-04_guide_design_v3/elements",
        )
    fig_elements
    return


@app.cell(hide_code=True)
def md_igvf(mo):
    mo.md(r"""
    ## What the IGVF export calls each element

    `igvf_export` decides what a guide targets from the genome rather than from
    the design's label, except for a validated enhancer, which keeps its label
    because that an element regulates a particular gene is experimental
    knowledge no annotation supplies.
    """)
    return


@app.cell
def igvf_classes(igvf, mo, pd):
    cols = [c for c in ("genomic_element", "type") if c in igvf.columns]
    tables = {c: igvf[c].value_counts() for c in cols}

    mo.ui.table(
        pd.concat(
            [pd.DataFrame({"column": c, "value": t.index, "guides": t.to_numpy()}) for c, t in tables.items()],
            ignore_index=True,
        ),
        selection=None,
    )
    return


@app.cell(hide_code=True)
def md_pairs(mo):
    mo.md(r"""
    ## The pairs an inference would test

    `pairs` gives every positive-control guide the genes the design names for it,
    and every targeting guide each readout gene whose TSS lies within 1 Mb of
    its element. A peak near a TSS pairs as `discovery`, not `positive_control`:
    proximity is not a known effect.
    """)
    return


@app.cell
def pairs(mo, pairs_qc):
    mo.ui.table(pairs_qc, selection=None)
    return


@app.cell(hide_code=True)
def md_open(mo):
    mo.md(r"""
    ## What still needs a decision

    - The two guides in `guides_matching_without_pam.tsv`: drop them from the
      analysis, or keep them as controls. Neither genomic PAM is `NGG` or `NAG`,
      so neither should bind, but both sit inside a perturbed element.
    - `NON_TARGETING_GUIDES_TO_CHECK.md` beside this notebook: ten calibration
      hits on non-targeting guides that a 12-nt seed search does not explain,
      and `TSS_1927`, which binds POLDIP2's promoter and should come out of the
      control set.
    """)
    return


if __name__ == "__main__":
    app.run()
