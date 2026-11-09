import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium")


@app.cell
def _():
    import json
    from io import StringIO
    from pathlib import Path
    from urllib.request import urlopen

    import marimo as mo
    import pandas as pd
    from pango_aliasor.aliasor import Aliasor

    LINEAGE_NOTES_URL = (
        "https://raw.githubusercontent.com/"
        "cov-lineages/pango-designation/master/lineage_notes.txt"
    )
    OMICRON_ROOT = "B.1.1.529"
    OUTPUT_HTML = "omicron_lineage_tree_v06.html"
    CDC_CLASSIFICATION_URL = "https://raw.githubusercontent.com/NW-PaGe/lineage-classification-cdc/refs/heads/main/results/ww_lineage_classifications.csv"
    ALIAS_KEY_URL = (
        "https://raw.githubusercontent.com/"
        "cov-lineages/pango-designation/master/pango_designation/alias_key.json"
    )

    aliasor = Aliasor()
    return (
        ALIAS_KEY_URL,
        CDC_CLASSIFICATION_URL,
        LINEAGE_NOTES_URL,
        OMICRON_ROOT,
        OUTPUT_HTML,
        Path,
        StringIO,
        aliasor,
        json,
        mo,
        pd,
        urlopen,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Interactive Pango Lineage Tree

    This notebook builds an interactive Omicron lineage hierarchy using the
    current Pango designation lineage list and `pango_aliasor`.

    The workflow is intentionally modular:

    1. Load the current Pango lineage list.
    2. Clean and parse lineage names.
    3. Resolve expanded lineage names and parents with `pango_aliasor`.
    4. Add missing ancestral nodes needed to preserve the hierarchy.
    5. Build and validate node/edge tables.
    6. Read recombinant parent segments from Pango’s original alias key.
    7. Place Omicron recombinants at their parents’ nearest shared ancestor.
    8. Convert the Omicron subtree to a collapsible D3 tree.

    Visible labels use standard Pango names. Recombinant placements are a
    navigation aid, not a claim of direct descent from the displayed branch.
    Hover text lists the full parent segments from Pango.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Step 1: Load the current Pango lineage data

    Download the current `lineage_notes.txt` file from the Pango designation
    repository and return it as a pandas DataFrame.
    """)
    return


@app.cell
def _(LINEAGE_NOTES_URL, StringIO, pd, urlopen):
    def load_lineage_data(url=LINEAGE_NOTES_URL):
        """Download the current Pango lineage notes file."""
        with urlopen(url) as response:
            text = response.read().decode("utf-8")

        return pd.read_csv(StringIO(text), sep="\t")

    return (load_lineage_data,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Step 2: Parse the lineage list

    Standardize column names, remove missing or blank lineage names, and remove
    duplicate lineage records.
    """)
    return


@app.function
def parse_lineages(lineage_data):
    """Clean the raw Pango lineage table."""
    lineages = lineage_data.copy()
    lineages.columns = [column.strip().lower() for column in lineages.columns]
    lineages = lineages.dropna(subset=["lineage"])
    lineages["lineage"] = lineages["lineage"].astype(str).str.strip()
    lineages = lineages[lineages["lineage"] != ""]
    return lineages.drop_duplicates(subset="lineage").reset_index(drop=True)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Step 3: Resolve lineage information

    Use `pango_aliasor` to resolve each lineage to its fully expanded name and
    its immediate parent. Empty parent values are normalized to `None` so true
    roots are handled correctly.
    """)
    return


@app.function
def get_lineage_info(lineage, aliasor):
    """Resolve expanded lineage name and parent with pango_aliasor."""
    try:
        expanded_lineage = aliasor.uncompress(lineage)
    except Exception:
        expanded_lineage = None

    try:
        parent = aliasor.parent(lineage)
        if parent is None or str(parent).strip() == "":
            parent = None
    except Exception:
        parent = None

    return {
        "lineage": lineage,
        "expanded_lineage": expanded_lineage,
        "parent": parent,
    }


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Step 4: Build the lineage metadata table

    Resolve lineage metadata for every designated lineage and retain the
    description provided in `lineage_notes.txt`.
    """)
    return


@app.cell
def _(pd):
    def build_lineage_table(lineages, aliasor):
        """Build a resolved lineage metadata table."""
        records = [get_lineage_info(lineage, aliasor) for lineage in lineages["lineage"]]
        lineage_table = pd.DataFrame(records)

        if "description" in lineages.columns:
            lineage_table = lineage_table.merge(
                lineages[["lineage", "description"]],
                on="lineage",
                how="left",
            )

        lineage_table["designated"] = True
        return lineage_table

    return (build_lineage_table,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Step 5: Add missing ancestral nodes

    Add any non-designated ancestors required to connect the hierarchy.
    Recombinant `X*` lineages remain separate roots because `pango_aliasor`
    does not represent their multiple parents as a single lineage parent.
    """)
    return


@app.cell
def _(pd):
    def add_missing_ancestors(lineage_table, aliasor):
        """Add ancestral nodes required to connect the lineage hierarchy."""
        records = lineage_table.to_dict(orient="records")
        known_lineages = {record["lineage"] for record in records}
        queue = [record["parent"] for record in records if record["parent"] is not None]

        while queue:
            lineage = queue.pop()
            if lineage in known_lineages:
                continue

            info = get_lineage_info(lineage, aliasor)
            info["description"] = None
            info["designated"] = False
            records.append(info)
            known_lineages.add(lineage)

            if info["parent"] is not None:
                queue.append(info["parent"])

        return pd.DataFrame(records).reset_index(drop=True)

    return (add_missing_ancestors,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Step 6: Build graph tables

    Build separate node and edge tables so lineage processing stays independent
    of the visualization layer.
    """)
    return


@app.function
def build_nodes(lineage_table):
    """Create the graph node table."""
    nodes = lineage_table.copy()
    nodes["label"] = nodes["lineage"]
    nodes["hover"] = (
        "Lineage: "
        + nodes["lineage"].fillna("")
        + "<br>Expanded lineage: "
        + nodes["expanded_lineage"].fillna("Unavailable")
    )
    return nodes[
        [
            "lineage",
            "label",
            "expanded_lineage",
            "parent",
            "description",
            "designated",
            "hover",
        ]
    ].copy()


@app.function
def build_edges(nodes):
    """Create parent-to-child graph edges."""
    return (
        nodes.loc[nodes["parent"].notna(), ["parent", "lineage"]]
        .rename(columns={"parent": "source", "lineage": "target"})
        .drop_duplicates()
        .reset_index(drop=True)
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Step 7: Validate the hierarchy

    Check for unresolved lineages, missing parents, duplicate nodes, duplicate
    edges, self-edges, and root counts before visualization.
    """)
    return


@app.function
def validate_tree(nodes, edges):
    """Return a compact validation summary for the lineage graph."""
    node_names = set(nodes["lineage"])
    missing_parents = sorted(set(edges["source"]) - node_names)
    unresolved_lineages = nodes.loc[nodes["expanded_lineage"].isna(), "lineage"].tolist()
    duplicate_nodes = nodes.loc[nodes["lineage"].duplicated(), "lineage"].tolist()
    duplicate_edges = edges.loc[
        edges.duplicated(subset=["source", "target"])
    ].to_dict(orient="records")
    self_edges = edges.loc[
        edges["source"] == edges["target"], ["source", "target"]
    ].to_dict(orient="records")
    root_lineages = nodes.loc[nodes["parent"].isna(), "lineage"].tolist()

    return {
        "n_nodes": len(nodes),
        "n_edges": len(edges),
        "n_roots": len(root_lineages),
        "missing_parents": missing_parents,
        "unresolved_lineages": unresolved_lineages,
        "duplicate_nodes": duplicate_nodes,
        "duplicate_edges": duplicate_edges,
        "self_edges": self_edges,
    }


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Run the lineage-processing workflow

    Build the complete lineage graph and inspect the validation summary before
    extracting the Omicron branch.
    """)
    return


@app.cell
def _():
    return


@app.cell
def _(add_missing_ancestors, aliasor, build_lineage_table, load_lineage_data):
    raw_lineages = load_lineage_data()
    lineages = parse_lineages(raw_lineages)
    lineage_table = build_lineage_table(lineages=lineages, aliasor=aliasor)
    lineage_table = add_missing_ancestors(lineage_table=lineage_table, aliasor=aliasor)
    nodes = build_nodes(lineage_table)
    edges = build_edges(nodes)
    validation = validate_tree(nodes, edges)
    validation
    return edges, nodes, validation


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Step 8: Annotate CDC-tracked variants

    Load the SNOWa wastewater lineage classification file and identify the
    unique `wastewater_variant_name` values tracked by CDC. Matching Pango
    lineage nodes are flagged for display with a star in the interactive tree.
    """)
    return


@app.cell
def _(CDC_CLASSIFICATION_URL, pd):
    def load_cdc_tracked_variants(path=CDC_CLASSIFICATION_URL):
        """Return unique non-null CDC-tracked wastewater variant names."""
        classifications = pd.read_csv(path)
        return set(
            classifications["wastewater_variant_name"]
            .dropna()
            .astype(str)
            .str.strip()
            .loc[lambda s: s != ""]
            .unique()
        )

    return (load_cdc_tracked_variants,)


@app.function
def annotate_cdc_tracked(nodes, cdc_tracked_variants):
    """Add a boolean flag for lineages tracked by CDC."""
    annotated = nodes.copy()
    annotated["cdc_tracked"] = annotated["lineage"].isin(cdc_tracked_variants)
    return annotated


@app.cell
def _(load_cdc_tracked_variants, nodes):
    cdc_tracked_variants = load_cdc_tracked_variants()
    annotated_nodes = annotate_cdc_tracked(nodes, cdc_tracked_variants)
    cdc_annotation_summary = {
        "tracked_variant_names": len(cdc_tracked_variants),
        "matched_tree_nodes": int(annotated_nodes["cdc_tracked"].sum()),
    }
    cdc_annotation_summary
    return annotated_nodes, cdc_annotation_summary


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Step 9: Place Omicron recombinants

    Read the original Pango alias key, which records each recombinant as a
    sequence of parental segments. When every distinct parent connects to
    Omicron, place the recombinant under their nearest shared ancestor. This
    display edge is not a biological single-parent edge. Keep all listed
    segments, including repeated parents, in the hover information.

    Recombinants with missing or non-Omicron parents remain outside this
    Omicron view. The summary reports how many were included and skipped.
    """)
    return


@app.cell
def _(ALIAS_KEY_URL, json, urlopen):
    def load_recombinant_parents(url=ALIAS_KEY_URL):
        """Load ordered parental segments from Pango's source alias key."""
        with urlopen(url) as response:
            alias_key = json.load(response)
        return {
            name: segments
            for name, segments in alias_key.items()
            if name.startswith("X") and isinstance(segments, list)
        }

    recombinant_parents = load_recombinant_parents()
    return (recombinant_parents,)


@app.cell
def _(pd):
    def place_recombinants(nodes, edges, parent_segments, root_lineage):
        """Add one display edge at the nearest common ancestor of parents."""
        node_names = set(nodes["lineage"])
        parent_of = dict(zip(nodes["lineage"], nodes["parent"]))
        attached = set()
        placements = []
        pending = dict(parent_segments)
        skipped = {}

        def ancestry(lineage):
            path = []
            seen = set()
            while lineage in node_names and lineage not in seen:
                path.append(lineage)
                seen.add(lineage)
                lineage = parent_of.get(lineage)
            return path

        # Later recombinants can descend from earlier recombinant roots.
        while pending:
            progressed = False
            for name, segments in list(pending.items()):
                if name not in node_names:
                    skipped[name] = "lineage absent from designation table"
                    del pending[name]
                    continue
                parents = list(dict.fromkeys(
                    str(segment).rstrip("*") for segment in segments
                ))
                if not parents or any(parent not in node_names for parent in parents):
                    skipped[name] = "parent lineage absent from node table"
                    del pending[name]
                    continue
                if any(parent in pending for parent in parents):
                    continue
                paths = [ancestry(parent) for parent in parents]
                common = set(paths[0]).intersection(*(set(path) for path in paths[1:]))
                shared = next(
                    (ancestor for ancestor in paths[0] if ancestor in common),
                    None,
                )
                if shared is None or root_lineage not in ancestry(shared):
                    skipped[name] = "parents do not share an Omicron ancestor"
                elif name == shared or name in ancestry(shared):
                    skipped[name] = "display edge would create a cycle"
                else:
                    parent_of[name] = shared
                    attached.add(name)
                    placements.append({"source": shared, "target": name})
                del pending[name]
                progressed = True
            if not progressed:
                for name in pending:
                    skipped[name] = "unresolved recombinant parent dependency"
                break

        display_edges = pd.concat(
            [edges, pd.DataFrame(placements, columns=["source", "target"])],
            ignore_index=True,
        ).drop_duplicates().reset_index(drop=True)
        display_nodes = nodes.copy()
        display_nodes["recombinant_segments"] = display_nodes["lineage"].map(
            parent_segments
        )
        display_nodes["display_parent"] = display_nodes["lineage"].map(
            {row["target"]: row["source"] for row in placements}
        )
        summary = {
            "included_recombinants": len(attached),
            "skipped_recombinants": len(skipped),
            "skip_reasons": pd.Series(list(skipped.values())).value_counts().to_dict(),
        }
        return display_nodes, display_edges, summary, skipped

    return (place_recombinants,)


@app.function
def get_subtree(root_lineage, nodes, edges):
    """Extract a root lineage and all descendants from the graph."""
    descendants = {root_lineage}
    frontier = {root_lineage}

    while frontier:
        children = set(edges.loc[edges["source"].isin(frontier), "target"])
        new_children = children - descendants
        descendants.update(new_children)
        frontier = new_children

    subtree_nodes = nodes[nodes["lineage"].isin(descendants)].copy()
    subtree_edges = edges[
        edges["source"].isin(descendants) & edges["target"].isin(descendants)
    ].copy()
    return subtree_nodes, subtree_edges


@app.cell
def _(
    OMICRON_ROOT,
    annotated_nodes,
    edges,
    place_recombinants,
    recombinant_parents,
):
    display_nodes, display_edges, recombinant_summary, skipped_recombinants = (
        place_recombinants(annotated_nodes, edges, recombinant_parents, OMICRON_ROOT)
    )
    omicron_nodes, omicron_edges = get_subtree(
        root_lineage=OMICRON_ROOT,
        nodes=display_nodes,
        edges=display_edges,
    )
    omicron_summary = {
        "root": OMICRON_ROOT,
        "nodes": len(omicron_nodes),
        "edges": len(omicron_edges),
    }
    omicron_summary
    return omicron_edges, omicron_nodes, omicron_summary, recombinant_summary


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Step 10: Convert the displayed Omicron graph to a hierarchy

    D3 uses nested parent-child data rather than separate node and edge tables.
    Convert the Omicron graph to nested data while preserving both the aliased
    lineage name and the fully expanded lineage name.
    """)
    return


@app.function
def build_hierarchy(root_lineage, nodes, edges):
    """Convert node and edge tables into a nested hierarchy."""
    node_lookup = nodes.set_index("lineage").to_dict(orient="index")
    children_lookup = edges.groupby("source")["target"].apply(list).to_dict()

    def natural_lineage_key(lineage):
        """Sort lineage components numerically when possible."""
        return tuple(
            (0, int(part)) if part.isdigit() else (1, part)
            for part in lineage.split(".")
        )

    def build_node(lineage):
        metadata = node_lookup[lineage]
        node = {
            "name": lineage,
            "expanded": metadata.get("expanded_lineage"),
            "designated": bool(metadata.get("designated", True)),
            "cdc_tracked": bool(metadata.get("cdc_tracked", False)),
            "recombinant_segments": metadata.get("recombinant_segments")
            if isinstance(metadata.get("recombinant_segments"), list) else None,
            "display_parent": metadata.get("display_parent")
            if isinstance(metadata.get("display_parent"), str) else None,
        }
        children = sorted(
            children_lookup.get(lineage, []),
            key=natural_lineage_key,
        )
        if children:
            node["children"] = [build_node(child) for child in children]
        return node

    return build_node(root_lineage)


@app.cell
def _(OMICRON_ROOT, omicron_edges, omicron_nodes):
    omicron_hierarchy = build_hierarchy(
        root_lineage=OMICRON_ROOT,
        nodes=omicron_nodes,
        edges=omicron_edges,
    )
    return (omicron_hierarchy,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Step 11: Build the collapsible D3 tree

    Render the Omicron hierarchy as a collapsible left-to-right tree.

    - Search comma-separated lineages to reveal and highlight matches.
    - Searches preserve open branches and earlier highlights.
    - Click a search result to jump to it; Clear highlights leaves branches open.
    - Click a lineage to expand or collapse its descendants.
    - Hover over a lineage to see its fully expanded name and recombinant parents.
    - The root begins open while deeper branches begin collapsed.
    """)
    return


@app.cell
def _(json):
    def build_d3_tree_html(hierarchy, width=1400, height=900):
        """Return a standalone HTML document containing a collapsible D3 tree."""
        tree_json = json.dumps(hierarchy)

        html = """<!DOCTYPE html>
    <html lang="en">
    <head>
    <meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1">
    <title>Omicron Pango Lineage Tree</title>
    <script src="https://cdn.jsdelivr.net/npm/d3@7"></script>
    <style>
    body { margin: 0; font-family: system-ui, sans-serif; background: white; color: #111827; }
    #toolbar { position: sticky; top: 0; z-index: 10; display: flex; flex-wrap: wrap; gap: 8px; align-items: center; padding: 10px 14px; border-bottom: 1px solid #e5e7eb; background: rgba(255,255,255,0.96); }
    button { padding: 6px 10px; border: 1px solid #d1d5db; border-radius: 6px; background: white; cursor: pointer; }
    button:hover { background: #f3f4f6; }
    #notice { padding: 8px 14px; font-size: 12px; background: #f8fafc; color: #334155; }
    .node.recombinant circle { stroke: #9a3412; stroke-width: 2px; }
    .link.recombinant { stroke: #c2410c; stroke-dasharray: 4 3; }
    #tree { width: 100%; height: calc(100vh - 50px); overflow: auto; }
    .node circle { stroke: #374151; stroke-width: 1.2px; cursor: pointer; }
    .node text { font-size: 12px; dominant-baseline: middle; cursor: pointer; }
    .link { fill: none; stroke: #cbd5e1; stroke-width: 1.2px; }
    .tooltip { position: fixed; pointer-events: none; opacity: 0; padding: 8px 10px; border: 1px solid #d1d5db; border-radius: 6px; background: rgba(255,255,255,0.98); box-shadow: 0 4px 12px rgba(0,0,0,0.12); font-size: 12px; max-width: 520px; word-break: break-word; white-space: pre-line; }
    #lineage-search { padding: 6px 10px; width: 240px; border: 1px solid #d1d5db; border-radius: 6px; }
    #search-results { flex-basis: 100%; font-size: 12px; display: flex; flex-wrap: wrap; gap: 6px; align-items: center; }
    .node.search-match circle { fill: #facc15; stroke-width: 3px; }
    .node.search-match text { font-weight: 700; paint-order: stroke; stroke: #fef3c7; stroke-width: 4px; stroke-linejoin: round; }
    </style>
    </head>
    <body>
    <div id="toolbar">
    <strong>Omicron Pango lineage tree</strong>
    <form id="search-form" style="display:flex;gap:8px;align-items:center">
    <label for="lineage-search">Lineages</label>
    <input id="lineage-search" placeholder="XFG.6, SW.2" autocomplete="off">
    <button type="submit">Search</button>
    </form>
    <button id="clear-highlights">Clear highlights</button>
    <button id="collapse-all">Collapse all</button>
    <button id="reset-view">Reset view</button>
    <div id="search-results" aria-live="polite"></div>
    </div>
    <div id="notice">★ CDC-tracked variant &nbsp;&nbsp;|&nbsp;&nbsp; Recombinants (orange outline) are placed at the nearest shared ancestor of their listed parent segments. Dashed lines indicate display placement, not direct descent. Hover for the parent list.</div>
    <div id="tree"></div>
    <div id="tooltip" class="tooltip"></div>
    <script>
    const treeData = __TREE_JSON__;
    const width = __WIDTH__;
    const height = __HEIGHT__;
    const duration = 250;
    const margin = {top: 30, right: 220, bottom: 30, left: 90};
    const dx = 26;
    const dy = 190;

    const root = d3.hierarchy(treeData);
    // Index the complete hierarchy before any branches are collapsed.
    const allNodes = root.descendants();
    const lineageIndex = new Map(allNodes.map(d => [d.data.name.toUpperCase(), d]));
    const highlighted = new Set();
    root.x0 = 0;
    root.y0 = 0;

    function collapse(node) {
      if (node.children) {
        node._children = node.children;
        node._children.forEach(collapse);
        node.children = null;
      }
    }

    function resetTree() {
      if (root._children && !root.children) {
        root.children = root._children;
        root._children = null;
      }
      if (root.children) root.children.forEach(collapse);
    }

    resetTree();

    const treeLayout = d3.tree().nodeSize([dx, dy]);
    const svg = d3.select("#tree").append("svg")
      .attr("width", width)
      .attr("height", height)
      .attr("viewBox", [-margin.left, -margin.top, width, height])
      .style("font", "12px sans-serif")
      .style("user-select", "none");

    const zoomLayer = svg.append("g");
    const linkLayer = zoomLayer.append("g");
    const nodeLayer = zoomLayer.append("g");
    const zoomBehavior = d3.zoom().scaleExtent([0.2, 4]).on("zoom", event => zoomLayer.attr("transform", event.transform));
    svg.call(zoomBehavior);

    const tooltip = d3.select("#tooltip");
    let nodeId = 0;

    function update(source) {
      treeLayout(root);
      const nodes = root.descendants();
      const links = root.links();

      let left = root;
      let right = root;
      root.eachBefore(node => {
        if (node.x < left.x) left = node;
        if (node.x > right.x) right = node;
      });

      const neededHeight = Math.max(height, right.x - left.x + margin.top + margin.bottom + 80);
      const neededWidth = Math.max(width, ...nodes.map(d => d.y + margin.left + margin.right));
      svg.attr("width", neededWidth).attr("height", neededHeight)
        .attr("viewBox", [-margin.left, left.x - margin.top - 40, neededWidth, neededHeight]);

      const node = nodeLayer.selectAll("g.node").data(nodes, d => d.id || (d.id = ++nodeId));

      const nodeEnter = node.enter().append("g")
        .attr("class", d => d.data.recombinant_segments ? "node recombinant" : "node")
        .attr("transform", `translate(${source.y0},${source.x0})`)
        .on("click", (event, d) => {
          if (d.children) {
            d._children = d.children;
            d.children = null;
          } else {
            d.children = d._children;
            d._children = null;
          }
          update(d);
        })
        .on("mousemove", (event, d) => {
          tooltip.style("opacity", 1)
            .style("left", `${event.clientX + 14}px`)
            .style("top", `${event.clientY + 14}px`)
            .text([`${d.data.name}${d.data.cdc_tracked ? " ★" : ""}`, `Expanded: ${d.data.expanded || "Unavailable"}`,
              ...(d.data.recombinant_segments ? [
                `Parent segments: ${d.data.recombinant_segments.join(" → ")}`,
                `Displayed under: ${d.data.display_parent}`] : [])].join("\\n"));
        })
        .on("mouseleave", () => tooltip.style("opacity", 0));

      nodeEnter.append("circle").attr("r", 5).attr("fill", d => d._children ? "white" : "#4b5563");
      nodeEnter.append("text")
        .attr("dy", "0.32em")
        .attr("x", d => d._children ? -10 : 10)
        .attr("text-anchor", d => d._children ? "end" : "start")
        .text(d => d.data.cdc_tracked ? `${d.data.name} ★` : d.data.name);

      const nodeMerge = nodeEnter.merge(node);
      nodeMerge.classed("search-match", d => highlighted.has(d.data.name));
      nodeMerge.transition().duration(duration).attr("transform", d => `translate(${d.y},${d.x})`);
      nodeMerge.select("circle").attr("fill", d => d._children ? "white" : "#4b5563");
      nodeMerge.select("text").attr("x", d => d._children ? -10 : 10).attr("text-anchor", d => d._children ? "end" : "start");

      node.exit().transition().duration(duration).attr("transform", `translate(${source.y},${source.x})`).remove();

      const diagonal = d3.linkHorizontal().x(d => d.y).y(d => d.x);
      const link = linkLayer.selectAll("path.link").data(links, d => d.target.id);

      link.enter().append("path")
        .attr("class", d => d.target.data.recombinant_segments ? "link recombinant" : "link")
        .attr("d", () => {
          const o = {x: source.x0, y: source.y0};
          return diagonal({source: o, target: o});
        })
        .merge(link)
        .transition().duration(duration)
        .attr("d", diagonal);

      link.exit().transition().duration(duration)
        .attr("d", () => {
          const o = {x: source.x, y: source.y};
          return diagonal({source: o, target: o});
        })
        .remove();

      root.eachBefore(d => {
        d.x0 = d.x;
        d.y0 = d.y;
      });
    }

    function collapseEverything() {
      if (root.children) {
        root._children = root.children;
        root._children.forEach(collapse);
        root.children = null;
      }
      update(root);
    }

    function revealLineage(node) {
      for (let ancestor = node.parent; ancestor; ancestor = ancestor.parent) {
        if (!ancestor.children && ancestor._children) {
          ancestor.children = ancestor._children;
          ancestor._children = null;
        }
      }
    }

    function jumpToLineage(node) {
      revealLineage(node);
      svg.call(zoomBehavior.transform, d3.zoomIdentity);
      update(root);
      // Wait for layout animation, then use screen coordinates to respect zoom.
      window.setTimeout(() => {
        const element = nodeLayer.selectAll("g.node").filter(d => d === node).node();
        if (!element) return;
        const circle = element.querySelector("circle");
        const bounds = circle.getBoundingClientRect();
        const container = document.getElementById("tree");
        const area = container.getBoundingClientRect();
        container.scrollBy({
          left: bounds.left + bounds.width / 2 - (area.left + area.width / 2),
          top: bounds.top + bounds.height / 2 - (area.top + area.height / 2),
          behavior: "smooth"
        });
      }, duration + 30);
    }

    function searchLineages(event) {
      event.preventDefault();
      const queries = [...new Set(document.getElementById("lineage-search").value
        .split(",").map(value => value.trim().toUpperCase()).filter(Boolean))];
      const results = document.getElementById("search-results");
      results.replaceChildren();
      if (!queries.length) {
        results.textContent = "Enter one or more lineages, separated by commas.";
        return;
      }
      const matches = [];
      for (const query of queries) {
        const node = lineageIndex.get(query);
        if (node) {
          revealLineage(node);
          highlighted.add(node.data.name);
          matches.push(node);
          const button = document.createElement("button");
          button.type = "button";
          button.textContent = node.data.name;
          button.addEventListener("click", () => jumpToLineage(node));
          results.appendChild(button);
        } else {
          const message = document.createElement("span");
          message.textContent = `${query}: not found`;
          results.appendChild(message);
        }
      }
      update(root);
      if (matches.length) jumpToLineage(matches[0]);
    }

    document.getElementById("search-form").addEventListener("submit", searchLineages);
    document.getElementById("clear-highlights").addEventListener("click", () => {
      highlighted.clear();
      update(root);
    });

    d3.select("#collapse-all").on("click", collapseEverything);
    d3.select("#reset-view").on("click", () => { resetTree(); update(root); });
    update(root);
    </script>
    </body>
    </html>
    """

        return (
            html.replace("__TREE_JSON__", tree_json)
            .replace("__WIDTH__", str(width))
            .replace("__HEIGHT__", str(height))
        )

    return (build_d3_tree_html,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Step 12: Save the interactive tree

    Write the D3 visualization to a standalone HTML file. Re-running the
    notebook with updated Pango data regenerates the tree.
    """)
    return


@app.cell
def _(OUTPUT_HTML, Path, build_d3_tree_html, omicron_hierarchy):
    d3_html = build_d3_tree_html(omicron_hierarchy)
    output_path = Path(OUTPUT_HTML)
    output_path.write_text(d3_html, encoding="utf-8")
    str(output_path.resolve())
    return (output_path,)


@app.cell(hide_code=True)
def _(
    cdc_annotation_summary,
    mo,
    omicron_summary,
    output_path,
    recombinant_summary,
    validation,
):
    mo.md(f"""
    ## Build summary

    **Full hierarchy**

    - Nodes: {validation['n_nodes']:,}
    - Edges: {validation['n_edges']:,}
    - Roots: {validation['n_roots']:,}
    - Unresolved lineages: {len(validation['unresolved_lineages']):,}
    - Self-edges: {len(validation['self_edges']):,}

    **CDC annotation**

    - Tracked names in classification file: {cdc_annotation_summary['tracked_variant_names']:,}
    - Matching tree nodes: {cdc_annotation_summary['matched_tree_nodes']:,}

    **Omicron subtree**

    - Root: `{omicron_summary['root']}`
    - Nodes: {omicron_summary['nodes']:,}
    - Edges: {omicron_summary['edges']:,}

    **Recombinant placement**

    - Included: {recombinant_summary['included_recombinants']:,}
    - Skipped: {recombinant_summary['skipped_recombinants']:,}
    - Skip reasons: {recombinant_summary['skip_reasons']}

    **Interactive output**

    `{output_path}`
    """)
    return


if __name__ == "__main__":
    app.run()
