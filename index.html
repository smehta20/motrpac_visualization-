"""Build a self-contained interactive BAG3 pathway network HTML file."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results" / "bag3_pathway_interaction_network"
PARTNERS = ROOT / "results" / "bag3_cross_species_string_motrpac" / "bag3_direct_partner_human_rat_comparison.csv"
TRAINING_PROT = Path("/Users/serena/Desktop/project/Endurance_Rat/proteomics_untargeted_timewise_1783366369.txt")

COLORS = {
    "bag3": "#d94841",
    "small_hsp": "#00a6b4",
    "hsp70": "#2f80ed",
    "bag_family": "#2ca25f",
    "proteostasis": "#7c3aed",
    "survival": "#f28e2b",
    "species": "#8b95a1",
}

POSITIONS = {
    "BAG3": (565, 440),
    "HSPB8": (390, 250),
    "HSPB1": (565, 205),
    "HSPA8": (770, 255),
    "HSPA4": (890, 430),
    "HSPA1B": (780, 625),
    "HSP90AB1": (960, 740),
    "LOC680121": (790, 830),
    "STUB1": (565, 775),
    "BCL2": (335, 750),
    "BAG1": (190, 615),
    "BAG2": (250, 405),
}

NODE_GROUPS = {
    "BAG3": ("BAG3 seed", COLORS["bag3"]),
    "HSPB8": ("small HSP / Z-disc", COLORS["small_hsp"]),
    "HSPB1": ("small HSP / Z-disc", COLORS["small_hsp"]),
    "HSPA8": ("HSP70/HSP90 chaperone", COLORS["hsp70"]),
    "HSPA4": ("HSP70/HSP90 chaperone", COLORS["hsp70"]),
    "HSPA1B": ("HSP70/HSP90 chaperone", COLORS["hsp70"]),
    "HSP90AB1": ("HSP70/HSP90 chaperone", COLORS["hsp70"]),
    "LOC680121": ("species-specific HSP70-like", COLORS["species"]),
    "STUB1": ("ubiquitin/autophagy", COLORS["proteostasis"]),
    "BCL2": ("apoptosis/survival", COLORS["survival"]),
    "BAG1": ("BAG co-chaperone", COLORS["bag_family"]),
    "BAG2": ("BAG co-chaperone", COLORS["bag_family"]),
}

PATHWAYS = [
    {
        "id": "zdisc",
        "label": "Sarcomere / Z-disc structure",
        "short": "Z-disc",
        "color": "#d9486a",
        "fill": "#fbe1e5",
        "genes": ["BAG3", "HSPB1", "STUB1"],
        "note": "Z-disc enrichment: human FDR 0.021; rat FDR 0.007.",
    },
    {
        "id": "chaperone",
        "label": "Chaperone complex and heat-stress response",
        "short": "Chaperone",
        "color": "#2f80ed",
        "fill": "#e0f2fe",
        "genes": ["BAG3", "HSPB8", "HSPA8", "HSPA4", "HSPA1B", "HSP90AB1", "BAG1", "BAG2"],
        "note": "STRING chaperone complex enrichment: FDR 7.9e-11.",
    },
    {
        "id": "autophagy",
        "label": "Protein stability / selective autophagy",
        "short": "Autophagy",
        "color": "#7c3aed",
        "fill": "#ede9fe",
        "genes": ["BAG3", "STUB1", "HSPA8", "HSPB8", "BAG2"],
        "note": "Chaperone-mediated autophagy: human FDR 3.3e-5; rat FDR 4.4e-5.",
    },
    {
        "id": "survival",
        "label": "Apoptosis / cell survival",
        "short": "Survival",
        "color": "#f28e2b",
        "fill": "#fff3d6",
        "genes": ["BAG3", "BCL2", "BAG1"],
        "note": "BCL2-linked survival module among top BAG3 STRING partners.",
    },
    {
        "id": "muscle",
        "label": "Cardiac remodeling and muscle adaptation",
        "short": "Muscle adaptation",
        "color": "#2ca25f",
        "fill": "#e8f5e9",
        "genes": ["BAG3", "HSPB1", "HSPB8", "STUB1", "HSPA8", "HSPA4"],
        "note": "STRING enrichment includes cardiac disease, sarcomere protein quality control, and muscle chaperone terms.",
    },
]

MODULE_LINKS = [
    ("HSPB8", "STUB1"),
    ("HSPB8", "HSPA8"),
    ("HSPA8", "STUB1"),
    ("HSPA4", "HSPA1B"),
    ("BAG1", "BAG2"),
    ("BAG1", "BCL2"),
    ("HSPB1", "STUB1"),
]


def safe_float(value):
    return None if pd.isna(value) else float(value)


def build_data() -> dict:
    partners = pd.read_csv(PARTNERS)
    partners["mean_score"] = partners[["human_score", "rat_score"]].mean(axis=1, skipna=True)

    nodes = []
    for gene, (group, color) in NODE_GROUPS.items():
        x, y = POSITIONS[gene]
        row = partners[partners["interactor_norm"].eq(gene)]
        node = {
            "id": gene,
            "label": gene,
            "group": group,
            "color": color,
            "x": x,
            "y": y,
            "status": "seed" if gene == "BAG3" else (row["status"].iloc[0] if not row.empty else "module"),
            "human_score": None if row.empty else safe_float(row["human_score"].iloc[0]),
            "rat_score": None if row.empty else safe_float(row["rat_score"].iloc[0]),
        }
        nodes.append(node)

    edges = []
    for row in partners.itertuples(index=False):
        gene = row.interactor_norm
        if gene not in POSITIONS:
            continue
        edges.append(
            {
                "source": "BAG3",
                "target": gene,
                "score": safe_float(row.mean_score) or 0.9,
                "status": row.status,
                "kind": "STRING direct BAG3 partner",
            }
        )
    for source, target in MODULE_LINKS:
        edges.append({"source": source, "target": target, "score": 0.55, "status": "module", "kind": "within-module link"})

    protein = pd.read_csv(TRAINING_PROT, sep="\t")
    protein = protein[(protein["gene_symbol"].str.upper() == "BAG3") & protein["tissue"].isin(["gastrocnemius", "heart"])].copy()
    evidence_rows = []
    for tissue, sex, group in [
        ("gastrocnemius", "male", "8w"),
        ("gastrocnemius", "female", "8w"),
        ("heart", "male", "8w"),
        ("heart", "female", "8w"),
    ]:
        row = protein[(protein["tissue"].eq(tissue)) & (protein["sex"].eq(sex)) & (protein["comparison_group"].eq(group))].iloc[0]
        evidence_rows.append(
            {
                "tissue": tissue.title(),
                "sex": sex.title(),
                "time": group,
                "logFC": float(row["logFC"]),
                "p_value": safe_float(row["p_value"]),
                "adj_p_value": safe_float(row["adj_p_value"]),
                "selection_fdr": safe_float(row["selection_fdr"]),
            }
        )

    return {"nodes": nodes, "edges": edges, "pathways": PATHWAYS, "evidence": evidence_rows}


def html_template(data: dict) -> str:
    data_json = json.dumps(data, indent=2)
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>BAG3 Pathway Interaction Network</title>
<style>
  :root {{
    --ink: #111827;
    --muted: #4b5563;
    --line: #cbd5e1;
    --panel: #f8fafc;
    --bg: #ffffff;
    --focus: #f59e0b;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0;
    font-family: Arial, Helvetica, sans-serif;
    color: var(--ink);
    background: var(--bg);
  }}
  main {{
    max-width: 1500px;
    margin: 0 auto;
    padding: 28px 32px 34px;
  }}
  .skip-link {{
    position: absolute;
    left: 18px;
    top: -44px;
    z-index: 30;
    padding: 10px 14px;
    border-radius: 8px;
    background: var(--ink);
    color: #fff;
    font-weight: 700;
  }}
  .skip-link:focus {{
    top: 14px;
  }}
  .sr-only {{
    position: absolute;
    width: 1px;
    height: 1px;
    padding: 0;
    margin: -1px;
    overflow: hidden;
    clip: rect(0, 0, 0, 0);
    white-space: nowrap;
    border: 0;
  }}
  h1 {{
    margin: 0;
    text-align: center;
    font-size: clamp(28px, 4vw, 50px);
    line-height: 1.04;
    letter-spacing: 0;
  }}
  .subtitle {{
    text-align: center;
    margin: 10px auto 24px;
    max-width: 1120px;
    font-size: 18px;
    color: var(--muted);
  }}
  .layout {{
    display: grid;
    grid-template-columns: minmax(820px, 1fr) 390px;
    gap: 30px;
    align-items: start;
  }}
  .stage {{
    border: 1px solid #d8dee8;
    border-radius: 8px;
    background: #fff;
    overflow: hidden;
  }}
  svg {{
    display: block;
    width: 100%;
    height: auto;
  }}
  .side {{
    display: grid;
    gap: 18px;
  }}
  .card {{
    border: 1px solid #d8dee8;
    border-radius: 8px;
    background: var(--panel);
    padding: 18px;
  }}
  .card h2 {{
    margin: 0 0 8px;
    font-size: 18px;
  }}
  .card p {{
    margin: 8px 0;
    color: var(--muted);
    font-size: 14px;
    line-height: 1.45;
  }}
  .detail-text {{
    color: var(--muted);
    font-size: 14px;
    line-height: 1.45;
  }}
  .detail-text p {{
    margin: 9px 0;
  }}
  .controls {{
    display: flex;
    flex-wrap: wrap;
    gap: 10px;
    margin-bottom: 12px;
  }}
  button {{
    border: 1px solid #cbd5e1;
    border-radius: 999px;
    background: #fff;
    color: var(--ink);
    padding: 7px 11px;
    font-weight: 700;
    cursor: pointer;
    font-size: 13px;
  }}
  button:focus-visible,
  .node:focus-visible .node-ring,
  .pathway:focus-visible rect {{
    outline: 3px solid var(--focus);
    outline-offset: 4px;
  }}
  button.active {{
    background: #111827;
    color: #fff;
    border-color: #111827;
  }}
  .legend {{
    display: grid;
    gap: 7px;
    font-size: 13px;
  }}
  .legend-row {{
    display: flex;
    align-items: center;
    gap: 8px;
  }}
  .dot {{
    width: 13px;
    height: 13px;
    border-radius: 50%;
    display: inline-block;
  }}
  .evidence-table {{
    width: 100%;
    border-collapse: collapse;
    font-size: 13px;
    margin-top: 8px;
  }}
  .evidence-table caption {{
    text-align: left;
    color: var(--muted);
    font-weight: 700;
    padding-bottom: 6px;
  }}
  .evidence-table th, .evidence-table td {{
    padding: 6px 5px;
    text-align: left;
    border-bottom: 1px solid #e5e7eb;
  }}
  .evidence-table th {{
    color: #374151;
  }}
  .node, .pathway {{
    cursor: pointer;
  }}
  .node-ring {{
    fill: white;
    stroke: #111827;
    stroke-width: 2;
  }}
  .node-core {{
    stroke: white;
    stroke-width: 3;
  }}
  .node-label {{
    fill: white;
    font-weight: 800;
    text-anchor: middle;
    dominant-baseline: middle;
    pointer-events: none;
  }}
  .edge {{
    fill: none;
    stroke: #9aa5b1;
    stroke-linecap: round;
    opacity: 0.52;
  }}
  .pathway-link {{
    fill: none;
    stroke-width: 2;
    opacity: 0.16;
  }}
  .pathway rect {{
    stroke-width: 3;
  }}
  .pathway text {{
    text-anchor: middle;
    dominant-baseline: middle;
    pointer-events: none;
  }}
  .dim {{
    opacity: 0.13 !important;
  }}
  .highlight {{
    opacity: 1 !important;
    filter: drop-shadow(0 0 7px rgba(17, 24, 39, 0.22));
  }}
  .selected .node-ring {{
    stroke: #f59e0b;
    stroke-width: 5;
  }}
  .selected rect {{
    stroke-width: 5;
  }}
  .tooltip {{
    position: fixed;
    z-index: 20;
    display: none;
    max-width: 320px;
    background: #111827;
    color: white;
    padding: 9px 10px;
    border-radius: 8px;
    font-size: 13px;
    line-height: 1.35;
    pointer-events: none;
  }}
  .footer {{
    margin-top: 12px;
    color: var(--muted);
    font-size: 13px;
    text-align: center;
  }}
  @media (max-width: 1060px) {{
    .layout {{ grid-template-columns: 1fr; }}
    main {{ padding: 22px 18px 28px; }}
  }}
</style>
</head>
<body>
<a class="skip-link" href="#network-section">Skip to network</a>
<main>
  <header>
    <h1>BAG3 Pathway Interaction Network</h1>
    <div class="subtitle">Explore BAG3-linked STRING partners, MoTrPAC exercise evidence, and pathway modules for muscle adaptation.</div>
  </header>
  <div class="layout">
    <section class="stage" id="network-section" aria-labelledby="network-heading">
      <h2 class="sr-only" id="network-heading">Interactive BAG3 pathway network</h2>
      <p class="sr-only" id="network-desc">Interactive network centered on BAG3. Protein nodes and pathway boxes can be selected by mouse or keyboard to update the information panels.</p>
      <svg id="network" viewBox="0 0 1150 930" role="img" aria-labelledby="network-heading" aria-describedby="network-desc"></svg>
    </section>
    <aside class="side" aria-label="Network information panels">
      <section class="card" aria-labelledby="focus-heading">
        <h2 id="focus-heading">Focus</h2>
        <div class="controls" id="focusButtons" role="group" aria-label="Network focus controls"></div>
        <p id="focusText" aria-live="polite">Showing the full BAG3-centered network.</p>
      </section>
      <section class="card" aria-labelledby="details-heading">
        <h2 id="details-heading">Selected Element</h2>
        <div id="details" class="detail-text" aria-live="polite">Click BAG3, a partner protein, or a pathway box.</div>
      </section>
      <section class="card" aria-labelledby="evidence-heading">
        <h2 id="evidence-heading">MoTrPAC Evidence</h2>
        <table class="evidence-table" id="evidenceTable"></table>
      </section>
      <section class="card" aria-labelledby="legend-heading">
        <h2 id="legend-heading">Legend</h2>
        <div class="legend" id="legend"></div>
      </section>
    </aside>
  </div>
  <div class="footer">Data source: local STRING-derived BAG3 partner/enrichment tables and public MoTrPAC BAG3 endurance-training exports.</div>
</main>
<div class="tooltip" id="tooltip"></div>
<script>
const DATA = {data_json};

const svg = document.getElementById("network");
const tooltip = document.getElementById("tooltip");
const details = document.getElementById("details");
const focusText = document.getElementById("focusText");
const focusButtons = document.getElementById("focusButtons");
const nodeById = new Map(DATA.nodes.map(d => [d.id, d]));
let currentFocus = "all";

const pathwayPositions = {{
  zdisc: [180, 150],
  chaperone: [930, 150],
  autophagy: [985, 445],
  survival: [165, 785],
  muscle: [570, 875]
}};

function el(name, attrs = {{}}, parent = svg) {{
  const n = document.createElementNS("http://www.w3.org/2000/svg", name);
  for (const [k, v] of Object.entries(attrs)) {{
    if (k === "text") n.textContent = v;
    else n.setAttribute(k, v);
  }}
  parent.appendChild(n);
  return n;
}}

function fmt(v, digits = 3) {{
  if (v === null || v === undefined || Number.isNaN(v)) return "NA";
  return Number(v).toFixed(digits);
}}

function wrapText(text, max = 18) {{
  const words = text.split(" ");
  const lines = [];
  let line = "";
  for (const word of words) {{
    if ((line + " " + word).trim().length > max && line) {{
      lines.push(line);
      line = word;
    }} else {{
      line = (line + " " + word).trim();
    }}
  }}
  if (line) lines.push(line);
  return lines;
}}

function activateOnKeyboard(event, fn) {{
  if (event.key === "Enter" || event.key === " ") {{
    event.preventDefault();
    fn();
  }}
}}

function linePath(a, b) {{
  return `M${{a.x}},${{a.y}} L${{b.x}},${{b.y}}`;
}}

function draw() {{
  svg.innerHTML = "";
  el("rect", {{x: 0, y: 0, width: 1000, height: 820, fill: "#ffffff"}});

  const linkLayer = el("g", {{id: "pathwayLinks"}});
  for (const p of DATA.pathways) {{
    const [px, py] = pathwayPositions[p.id];
    for (const gene of p.genes) {{
      const target = nodeById.get(gene);
      if (!target) continue;
      el("path", {{
        class: `pathway-link pathway-${{p.id}} connects-${{gene}}`,
        d: `M${{px}},${{py}} Q${{(px + target.x) / 2}},${{(py + target.y) / 2 - 35}} ${{target.x}},${{target.y}}`,
        stroke: p.color
      }}, linkLayer);
    }}
  }}

  const edgeLayer = el("g", {{id: "edges"}});
  for (const e of DATA.edges) {{
    const a = nodeById.get(e.source);
    const b = nodeById.get(e.target);
    const width = e.kind.startsWith("STRING") ? 2 + 5 * e.score : 2;
    el("path", {{
      class: `edge edge-${{e.source}} edge-${{e.target}} status-${{e.status}}`,
      d: linePath(a, b),
      "stroke-width": width,
      "stroke-dasharray": e.status === "shared" || e.status === "module" ? "" : "12 9"
    }}, edgeLayer);
  }}

  const pathwayLayer = el("g", {{id: "pathways"}});
  for (const p of DATA.pathways) {{
    const [x, y] = pathwayPositions[p.id];
    const w = p.id === "chaperone" ? 330 : p.id === "muscle" ? 360 : p.id === "autophagy" ? 310 : 285;
    const h = p.id === "chaperone" ? 116 : p.id === "muscle" ? 96 : 104;
    const g = el("g", {{
      class: `pathway pathway-${{p.id}}`,
      "data-id": p.id,
      tabindex: "0",
      role: "button",
      "aria-label": `${{p.label}}. ${{p.note}}`
    }}, pathwayLayer);
    el("rect", {{x: x - w / 2, y: y - h / 2, width: w, height: h, rx: 18, fill: p.fill, stroke: p.color}}, g);
    const lines = wrapText(p.label, p.id === "chaperone" ? 32 : p.id === "muscle" ? 34 : 27);
    lines.forEach((line, i) => {{
      el("text", {{x, y: y - 18 + i * 20, fill: "#111827", "font-size": 17, "font-weight": 800, text: line}}, g);
    }});
    el("text", {{x, y: y + h / 2 - 18, fill: "#4b5563", "font-size": 12, text: p.short}}, g);
    g.addEventListener("click", () => focusPathway(p.id));
    g.addEventListener("keydown", ev => activateOnKeyboard(ev, () => focusPathway(p.id)));
    g.addEventListener("mousemove", ev => showTip(ev, `<b>${{p.label}}</b><br>${{p.note}}<br><br>Genes: ${{p.genes.join(", ")}}`));
    g.addEventListener("mouseleave", hideTip);
  }}

  const nodeLayer = el("g", {{id: "nodes"}});
  for (const n of DATA.nodes) {{
    const g = el("g", {{
      class: `node node-${{n.id}} group-${{slug(n.group)}}`,
      "data-id": n.id,
      tabindex: "0",
      role: "button",
      "aria-label": `${{n.label}}, ${{n.group}}`
    }}, nodeLayer);
    const r = n.id === "BAG3" ? 58 : n.id === "HSP90AB1" || n.id === "LOC680121" ? 43 : 48;
    el("circle", {{class: "node-ring", cx: n.x, cy: n.y, r: r + 9}}, g);
    el("circle", {{class: "node-core", cx: n.x, cy: n.y, r, fill: n.color}}, g);
    const label = n.id === "HSP90AB1" ? ["HSP90", "AB1"] : n.id === "LOC680121" ? ["LOC", "680121"] : [n.id];
    label.forEach((line, i) => {{
      el("text", {{class: "node-label", x: n.x, y: n.y + (label.length === 1 ? 0 : -8 + i * 18), "font-size": n.id === "BAG3" ? 28 : 18, text: line}}, g);
    }});
    g.addEventListener("click", () => focusNode(n.id));
    g.addEventListener("keydown", ev => activateOnKeyboard(ev, () => focusNode(n.id)));
    g.addEventListener("mousemove", ev => showTip(ev, nodeTip(n)));
    g.addEventListener("mouseleave", hideTip);
  }}
}}

function slug(text) {{
  return text.toLowerCase().replace(/[^a-z0-9]+/g, "-");
}}

function nodeTip(n) {{
  const scores = n.id === "BAG3" ? "Central BAG3 seed protein." : `Human score: ${{fmt(n.human_score)}}<br>Rat score: ${{fmt(n.rat_score)}}<br>Status: ${{n.status}}`;
  return `<b>${{n.label}}</b><br>${{n.group}}<br>${{scores}}`;
}}

function showTip(ev, htmlText) {{
  tooltip.innerHTML = htmlText;
  tooltip.style.display = "block";
  tooltip.style.left = `${{ev.clientX + 14}}px`;
  tooltip.style.top = `${{ev.clientY + 14}}px`;
}}

function hideTip() {{
  tooltip.style.display = "none";
}}

function setDim(filterFn) {{
  document.querySelectorAll(".node,.edge,.pathway,.pathway-link").forEach(el => {{
    el.classList.add("dim");
    el.classList.remove("highlight", "selected");
  }});
  filterFn();
}}

function clearFocus() {{
  currentFocus = "all";
  document.querySelectorAll(".dim,.highlight,.selected").forEach(el => el.classList.remove("dim", "highlight", "selected"));
  details.innerHTML = "Showing the full BAG3-centered network.";
  focusText.textContent = "Showing the full BAG3-centered network.";
  markActive("all");
}}

function connectedPathways(gene) {{
  return DATA.pathways.filter(p => p.genes.includes(gene));
}}

function focusNode(gene) {{
  currentFocus = gene;
  const connectedGenes = new Set([gene, "BAG3"]);
  for (const e of DATA.edges) {{
    if (e.source === gene) connectedGenes.add(e.target);
    if (e.target === gene) connectedGenes.add(e.source);
  }}
  const paths = connectedPathways(gene);
  setDim(() => {{
    for (const g of connectedGenes) document.querySelector(`.node-${{CSS.escape(g)}}`)?.classList.add("highlight");
    document.querySelector(`.node-${{CSS.escape(gene)}}`)?.classList.add("selected");
    for (const e of DATA.edges) {{
      if (connectedGenes.has(e.source) && connectedGenes.has(e.target)) {{
        document.querySelector(`.edge-${{CSS.escape(e.source)}}.edge-${{CSS.escape(e.target)}}`)?.classList.add("highlight");
      }}
    }}
    for (const p of paths) {{
      document.querySelector(`.pathway-${{p.id}}`)?.classList.add("highlight");
    }}
    document.querySelectorAll(`.connects-${{CSS.escape(gene)}}`).forEach(el => el.classList.add("highlight"));
  }});
  const n = nodeById.get(gene);
  details.innerHTML = `<b>${{gene}}</b><p>${{n.group}}</p><p>${{gene === "BAG3" ? "Central exercise-responsive co-chaperone seed." : `STRING status: ${{n.status}}; human score ${{fmt(n.human_score)}}; rat score ${{fmt(n.rat_score)}}.`}}</p><p><b>Pathways:</b> ${{paths.map(p => p.short).join(", ") || "none"}}</p>`;
  focusText.textContent = `Focused on ${{gene}} and its connected pathways.`;
  markActive(gene);
}}

function focusPathway(id) {{
  currentFocus = id;
  const p = DATA.pathways.find(d => d.id === id);
  const genes = new Set(p.genes);
  setDim(() => {{
    document.querySelector(`.pathway-${{id}}`)?.classList.add("selected", "highlight");
    for (const gene of genes) document.querySelector(`.node-${{CSS.escape(gene)}}`)?.classList.add("highlight");
    document.querySelectorAll(`.pathway-${{id}}`).forEach(el => el.classList.add("highlight"));
    for (const e of DATA.edges) {{
      if (genes.has(e.source) && genes.has(e.target)) {{
        document.querySelector(`.edge-${{CSS.escape(e.source)}}.edge-${{CSS.escape(e.target)}}`)?.classList.add("highlight");
      }}
    }}
  }});
  details.innerHTML = `<b>${{p.label}}</b><p>${{p.note}}</p><p><b>Connected proteins:</b> ${{p.genes.join(", ")}}</p>`;
  focusText.textContent = `Focused on ${{p.label}}.`;
  markActive(id);
}}

function markActive(id) {{
  document.querySelectorAll("#focusButtons button").forEach(btn => {{
    const active = btn.dataset.focus === id;
    btn.classList.toggle("active", active);
    btn.setAttribute("aria-pressed", active ? "true" : "false");
  }});
}}

function initButtons() {{
  const presets = [
    ["all", "Show all"],
    ["BAG3", "BAG3 core"],
    ...DATA.pathways.map(p => [p.id, p.short])
  ];
  for (const [id, label] of presets) {{
    const b = document.createElement("button");
    b.type = "button";
    b.textContent = label;
    b.dataset.focus = id;
    b.setAttribute("aria-pressed", "false");
    b.addEventListener("click", () => id === "all" ? clearFocus() : id === "BAG3" ? focusNode("BAG3") : focusPathway(id));
    focusButtons.appendChild(b);
  }}
  markActive("all");
}}

function initLegend() {{
  const items = [
    ["small HSP / Z-disc", "#00a6b4"],
    ["HSP70/HSP90", "#2f80ed"],
    ["BAG co-chaperone", "#2ca25f"],
    ["ubiquitin/autophagy", "#7c3aed"],
    ["apoptosis/survival", "#f28e2b"],
    ["species-specific top partner", "#8b95a1"]
  ];
  const box = document.getElementById("legend");
  for (const [label, color] of items) {{
    const row = document.createElement("div");
    row.className = "legend-row";
    row.innerHTML = `<span class="dot" style="background:${{color}}"></span><span>${{label}}</span>`;
    box.appendChild(row);
  }}
}}

function initEvidence() {{
  const table = document.getElementById("evidenceTable");
  table.innerHTML = "<caption>Rat endurance-training BAG3 protein response</caption><thead><tr><th>Tissue</th><th>Sex</th><th>8w protein log<sub>2</sub>FC</th></tr></thead>";
  const body = document.createElement("tbody");
  for (const r of DATA.evidence) {{
    const tr = document.createElement("tr");
    tr.innerHTML = `<td>${{r.tissue}}</td><td>${{r.sex}}</td><td>${{fmt(r.logFC, 3)}}</td>`;
    body.appendChild(tr);
  }}
  table.appendChild(body);
}}

draw();
initButtons();
initLegend();
initEvidence();
clearFocus();
</script>
</body>
</html>
"""


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    data = build_data()
    data_path = OUT / "bag3_pathway_network_data.json"
    data_path.write_text(json.dumps(data, indent=2) + "\n")
    html_text = html_template(data)
    path = OUT / "bag3_pathway_interaction_network.html"
    path.write_text(html_text)
    print(f"Wrote {path}")
    print(f"Wrote {data_path}")


if __name__ == "__main__":
    main()
