/* TBI-HippoAtlas v1.0 Interactive Portal Engine (Zero-Backend Static WebGL + Plotly) */
(function () {
  "use strict";

  const PALETTE_CT = {
    "Excitatory": "#1f4e78",
    "Oligodendrocytes": "#008080",
    "Inhibitory": "#d95f02",
    "Microglia": "#c0392b",
    "Astrocytes": "#27ae60",
    "OPCs": "#8e44ad",
    "Vascular/Mural": "#b9770e",
    "All_Nuclei": "#111827"
  };

  const PALETTE_SUB = [
    "#1d4ed8", // CA3
    "#0f766e", // DG
    "#c2410c", // CA1
    "#7c3aed", // CA2
    "#94a3b8", // Unassigned
    "#e2e8f0"  // Non-Excitatory
  ];

  const PALETTE_SR = [
    "#1f4e78", "#008080", "#d95f02", "#27ae60", "#c0392b",
    "#8e44ad", "#b9770e", "#2980b9", "#64748b", "#475569"
  ];

  const STATE = {
    cells: null,
    genes: null,
    geneIndex: new Map(),
    zeroIndex: new Map(),
    trans: null,
    qc: null,
    lastQueriedRows: []
  };

  function fmtInt(n) {
    return Number(n).toLocaleString("en-US");
  }

  function setupTabs() {
    const btns = document.querySelectorAll(".tab-btn");
    const panels = document.querySelectorAll(".tab-panel");
    btns.forEach((btn) => {
      btn.addEventListener("click", () => {
        btns.forEach((b) => b.classList.remove("active"));
        panels.forEach((p) => p.classList.remove("active"));
        btn.classList.add("active");
        const target = document.getElementById(btn.dataset.tab);
        if (target) target.classList.add("active");
        window.setTimeout(() => {
          ["plot-atlas", "plot-dotplot", "plot-subfield", "plot-hipposeq", "plot-biomarkers", "plot-umi-curve"].forEach((id) => {
            const el = document.getElementById(id);
            if (el && el.offsetParent !== null && el.data) {
              Plotly.Plots.resize(el);
            }
          });
        }, 40);
      });
    });
  }

  function buildGeneLookup(genesData) {
    Object.entries(genesData.detected_genes).forEach(([mSym, arr]) => {
      STATE.geneIndex.set(mSym.toLowerCase(), mSym);
      const hSym = arr[0];
      if (hSym && !STATE.geneIndex.has(hSym.toLowerCase())) {
        STATE.geneIndex.set(hSym.toLowerCase(), mSym);
      }
    });
    genesData.undetected_genes.forEach((row) => {
      const [mSym, hSym, cat] = row;
      STATE.zeroIndex.set(mSym.toLowerCase(), { sym: mSym, human: hSym, cat: cat });
      if (hSym && !STATE.zeroIndex.has(hSym.toLowerCase())) {
        STATE.zeroIndex.set(hSym.toLowerCase(), { sym: mSym, human: hSym, cat: cat });
      }
    });
  }

  function renderAtlas() {
    if (!STATE.cells) return;
    const c = STATE.cells;
    const proj = document.getElementById("sel-proj").value;
    const colorMode = document.getElementById("sel-color").value;
    const singletOnly = document.getElementById("chk-singlet-only").checked;

    const xs = proj === "umap" ? c.umap_x : c.tsne_x;
    const ys = proj === "umap" ? c.umap_y : c.tsne_y;
    const xTitle = proj === "umap" ? "UMAP 1" : "t-SNE 1";
    const yTitle = proj === "umap" ? "UMAP 2" : "t-SNE 2";

    const keepIdx = [];
    for (let i = 0; i < c.n_nuclei; i++) {
      if (singletOnly && c.dbl[i] === 1) continue;
      keepIdx.push(i);
    }

    const traces = [];
    if (colorMode === "ct" || colorMode === "sub" || colorMode === "sr" || colorMode === "dbl") {
      let labels = [];
      let colArr = [];
      let paletteFn = null;
      if (colorMode === "ct") {
        labels = c.cell_classes;
        colArr = c.ct;
        paletteFn = (i, nm) => PALETTE_CT[nm] || "#475569";
      } else if (colorMode === "sub") {
        labels = c.subfields;
        colArr = c.sub;
        paletteFn = (i) => PALETTE_SUB[i % PALETTE_SUB.length];
      } else if (colorMode === "sr") {
        labels = c.singler_categories;
        colArr = c.sr;
        paletteFn = (i) => PALETTE_SR[i % PALETTE_SR.length];
      } else {
        labels = ["Singlet (scDblFinder)", "Flagged Multiplet (scDblFinder)"];
        colArr = c.dbl;
        paletteFn = (i) => (i === 0 ? "#0f766e" : "#dc2626");
      }

      labels.forEach((lbl, grpIdx) => {
        const gx = [];
        const gy = [];
        for (let k = 0; k < keepIdx.length; k++) {
          const idx = keepIdx[k];
          if (colArr[idx] === grpIdx) {
            gx.push(xs[idx]);
            gy.push(ys[idx]);
          }
        }
        if (gx.length === 0) return;
        const isBg = colorMode === "sub" && grpIdx === 5;
        traces.push({
          type: "scattergl",
          mode: "markers",
          name: `${lbl} (${fmtInt(gx.length)})`,
          x: gx,
          y: gy,
          marker: {
            size: isBg ? 2.5 : 3.4,
            opacity: isBg ? 0.32 : 0.78,
            color: paletteFn(grpIdx, lbl)
          },
          hovertemplate: `<b>${lbl}</b><br>${xTitle}: %{x:.2f}<br>${yTitle}: %{y:.2f}<extra></extra>`
        });
      });
    } else {
      const gx = new Array(keepIdx.length);
      const gy = new Array(keepIdx.length);
      const gz = new Array(keepIdx.length);
      for (let k = 0; k < keepIdx.length; k++) {
        const idx = keepIdx[k];
        gx[k] = xs[idx];
        gy[k] = ys[idx];
        gz[k] = colorMode === "dec" ? c.dec[idx] : Math.round(Math.log10(Math.max(1, c.umi[idx])) * 100) / 100;
      }
      const cbarTitle = colorMode === "dec" ? "decontX (%)" : "log10(UMIs)";
      traces.push({
        type: "scattergl",
        mode: "markers",
        name: cbarTitle,
        x: gx,
        y: gy,
        marker: {
          size: 3.3,
          opacity: 0.8,
          color: gz,
          colorscale: colorMode === "dec" ? "YlOrRd" : "Viridis",
          showscale: true,
          colorbar: { title: cbarTitle, thickness: 14, len: 0.75 }
        },
        hovertemplate: `${cbarTitle}: %{marker.color}<br>${xTitle}: %{x:.2f}<br>${yTitle}: %{y:.2f}<extra></extra>`
      });
    }

    const layout = {
      margin: { l: 52, r: 20, t: 18, b: 46 },
      paper_bgcolor: "#ffffff",
      plot_bgcolor: "#f8fafc",
      xaxis: { title: xTitle, zeroline: false, gridcolor: "#e2e8f0" },
      yaxis: { title: yTitle, zeroline: false, gridcolor: "#e2e8f0" },
      legend: { orientation: "v", x: 1.01, y: 1, font: { size: 11.5 }, bgcolor: "rgba(255,255,255,0)" }
    };

    Plotly.react("plot-atlas", traces, layout, { responsive: true, displaylogo: false });
    document.getElementById("atlas-summary-box").innerHTML =
      `<strong>Displaying ${fmtInt(keepIdx.length)} / 35,047 nuclei</strong> in ${proj.toUpperCase()} space ` +
      (singletOnly ? "(filtered to scDblFinder singlets)." : "(complete post-QC release).");
  }

  function renderGeneModule() {
    if (!STATE.genes) return;
    const rawTokens = document.getElementById("inp-genes").value
      .split(/[\s,;]+/)
      .map((s) => s.trim())
      .filter(Boolean)
      .slice(0, 16);

    const matched = [];
    const zeroFound = [];
    const notFound = [];
    const seen = new Set();

    rawTokens.forEach((tok) => {
      const key = tok.toLowerCase();
      if (STATE.geneIndex.has(key)) {
        const mSym = STATE.geneIndex.get(key);
        if (!seen.has(mSym)) {
          seen.add(mSym);
          matched.push(mSym);
        }
      } else if (STATE.zeroIndex.has(key)) {
        zeroFound.push(STATE.zeroIndex.get(key).sym);
      } else {
        notFound.push(tok);
      }
    });

    const statusParts = [`<strong>${matched.length}</strong> detected gene(s) plotted`];
    if (zeroFound.length) statusParts.push(`0-UMI in mm10-2020-A: <code>${zeroFound.join(", ")}</code>`);
    if (notFound.length) statusParts.push(`Unmatched token(s): <code>${notFound.join(", ")}</code>`);
    document.getElementById("gene-match-status").innerHTML = statusParts.join(" · ");

    if (matched.length === 0) return;

    const cts = STATE.genes.cell_classes;
    const dx = [];
    const dy = [];
    const dSize = [];
    const dColor = [];
    const dHover = [];
    const csvRows = [];

    matched.forEach((mSym) => {
      const rec = STATE.genes.detected_genes[mSym];
      const [hSym, ortCat, tau, ctPct, ctMean, sbPct, sbMean] = rec;
      const gLabel = hSym && hSym.toUpperCase() !== mSym.toUpperCase() ? `${mSym} (${hSym})` : mSym;
      cts.forEach((ctName, idx) => {
        const pct = ctPct[idx];
        const mn = ctMean[idx];
        dx.push(gLabel);
        dy.push(ctName);
        dSize.push(Math.max(4, Math.sqrt(pct) * 3.1));
        dColor.push(Math.round(Math.log1p(mn) * 1000) / 1000);
        dHover.push(
          `<b>${gLabel}</b> [${ortCat}, τ=${tau !== null ? tau.toFixed(3) : "NA"}]<br>` +
          `Class: ${ctName}<br>Detected: ${pct.toFixed(2)}%<br>Mean counts: ${mn.toFixed(3)}`
        );
      });
      csvRows.push({
        mouse_gene: mSym,
        human_ortholog: hSym || "",
        ortholog_category: ortCat,
        cell_class_tau: tau !== null ? tau : "",
        ...Object.fromEntries(cts.map((c, i) => [`${c}_pct`, ctPct[i]])),
        ...Object.fromEntries(STATE.genes.subfields.map((s, i) => [`${s}_pct`, sbPct[i]]))
      });
    });
    STATE.lastQueriedRows = csvRows;

    Plotly.react("plot-dotplot", [{
      type: "scatter",
      mode: "markers",
      x: dx,
      y: dy,
      text: dHover,
      hovertemplate: "%{text}<extra></extra>",
      marker: {
        size: dSize,
        color: dColor,
        colorscale: "YlGnBu",
        reversescale: false,
        showscale: true,
        line: { width: 0.7, color: "#334155" },
        colorbar: { title: "log1p(UMI)", thickness: 13, len: 0.82 }
      }
    }], {
      margin: { l: 125, r: 20, t: 14, b: 82 },
      paper_bgcolor: "#ffffff",
      plot_bgcolor: "#f8fafc",
      xaxis: { tickangle: -32, gridcolor: "#e2e8f0" },
      yaxis: { autorange: "reversed", gridcolor: "#e2e8f0" }
    }, { responsive: true, displaylogo: false });

    // Subfield heatmap across DG, CA3, CA2, CA1
    const sbs = STATE.genes.subfields; // ["DG", "CA3", "CA2", "CA1"]
    const zMat = sbs.map((_, sIdx) =>
      matched.map((mSym) => STATE.genes.detected_genes[mSym][5][sIdx])
    );
    const xLabels = matched.map((mSym) => {
      const h = STATE.genes.detected_genes[mSym][0];
      return h && h.toUpperCase() !== mSym.toUpperCase() ? `${mSym}` : mSym;
    });

    Plotly.react("plot-subfield", [{
      type: "heatmap",
      x: xLabels,
      y: sbs,
      z: zMat,
      colorscale: "Tealgrn",
      colorbar: { title: "% Det", thickness: 11, len: 0.85 },
      hovertemplate: "<b>%{x}</b> in <b>%{y}</b><br>Detected: %{z:.2f}%<extra></extra>"
    }], {
      margin: { l: 55, r: 16, t: 14, b: 68 },
      paper_bgcolor: "#ffffff",
      xaxis: { tickangle: -32 }
    }, { responsive: true, displaylogo: false });
  }

  function renderHipposeqHeatmap() {
    if (!STATE.trans) return;
    const order = ["DG", "CA3", "CA2", "CA1"];
    const z = order.map((rSub) =>
      order.map((cSub) => {
        const hit = STATE.trans.hipposeq_concordance.find(
          (d) => d.TBI_HippoAtlas_Subfield === rSub && d.Hipposeq_GSE74985_Subfield === cSub
        );
        return hit ? Number(hit.Spearman_rho) : 0;
      })
    );
    const textMat = z.map((row) => row.map((v) => v.toFixed(2)));

    Plotly.react("plot-hipposeq", [{
      type: "heatmap",
      x: order.map((s) => `Hipposeq ${s}`),
      y: order.map((s) => `Atlas ${s}`),
      z: z,
      text: textMat,
      texttemplate: "%{text}",
      zmin: -0.6,
      zmax: 0.8,
      colorscale: "RdBu",
      reversescale: true,
      colorbar: { title: "Spearman ρ", thickness: 11, len: 0.85 },
      hovertemplate: "%{y} vs %{x}<br>Spearman ρ = %{z:.3f}<extra></extra>"
    }], {
      margin: { l: 82, r: 16, t: 14, b: 58 },
      paper_bgcolor: "#ffffff"
    }, { responsive: true, displaylogo: false });
  }

  function renderTranslationalModule() {
    if (!STATE.trans) return;
    const bio = STATE.trans.biomarkers_12;
    const cts = ["Excitatory", "Oligodendrocytes", "Inhibitory", "Microglia", "Astrocytes", "OPCs", "Vascular/Mural"];

    const bx = [];
    const by = [];
    const bTxt = [];
    const bCol = [];
    const bSym = [];
    const bHover = [];
    const tbodyBio = document.querySelector("#tbl-biomarkers tbody");
    tbodyBio.innerHTML = "";

    bio.forEach((r) => {
      const maxPct = Math.max(...cts.map((c) => Number(r[`${c}_pct`] || 0)));
      const tau = Number(r.Cell_Class_Specificity_tau);
      const isTierA = String(r.Evidence_Tier).includes("Tier_A") || String(r.Evidence_Tier).includes("Tier A");
      bx.push(tau);
      by.push(maxPct);
      bTxt.push(`${r.Mouse_Gene} (${r.Human_Ortholog})`);
      bCol.push(PALETTE_CT[r.Dominant_Cell_Class] || "#334155");
      bSym.push(isTierA ? "circle" : "diamond");
      bHover.push(
        `<b>${r.Mouse_Gene} / ${r.Human_Ortholog}</b><br>` +
        `Tier: ${r.Evidence_Tier}<br>Dominant: ${r.Dominant_Cell_Class} (τ = ${tau.toFixed(3)})<br>` +
        `Peak detection: ${maxPct.toFixed(1)}%`
      );

      const pmids = String(r.Verified_PMIDs || "")
        .split(/[;,\s]+/)
        .filter(Boolean)
        .map((p) => {
          const clean = p.replace(/[^0-9]/g, "");
          return clean ? `<a href="https://pubmed.ncbi.nlm.nih.gov/${clean}/" target="_blank" rel="noopener">${clean}</a>` : p;
        })
        .join(", ");

      const tr = document.createElement("tr");
      tr.innerHTML =
        `<td><strong>${r.Mouse_Gene}</strong> / ${r.Human_Ortholog}</td>` +
        `<td><span class="pill ${isTierA ? "pill-green" : "pill-blue"}">${isTierA ? "Tier A (Validated)" : "Tier B (Exploratory)"}</span></td>` +
        `<td>${r.Dominant_Cell_Class} (<strong>${tau.toFixed(3)}</strong>)</td>` +
        `<td>${r.Dominant_Excitatory_Subfield}</td>` +
        `<td>${Number(r.Astrocytes_pct).toFixed(1)}% / ${Number(r.OPCs_pct).toFixed(1)}% / ${Number(r.Excitatory_pct).toFixed(1)}%</td>` +
        `<td>${pmids}</td>`;
      tbodyBio.appendChild(tr);
    });

    Plotly.react("plot-biomarkers", [{
      type: "scatter",
      mode: "markers+text",
      x: bx,
      y: by,
      text: bio.map((r) => r.Human_Ortholog),
      textposition: "top center",
      textfont: { size: 10.5, color: "#1e293b" },
      customdata: bHover,
      hovertemplate: "%{customdata}<extra></extra>",
      marker: {
        size: 11,
        color: bCol,
        symbol: bSym,
        line: { width: 1, color: "#0f172a" }
      }
    }], {
      margin: { l: 55, r: 22, t: 18, b: 46 },
      paper_bgcolor: "#ffffff",
      plot_bgcolor: "#f8fafc",
      xaxis: { title: "Cell-Class Specificity Index (Yanai τ)", range: [0.55, 1.03], gridcolor: "#e2e8f0" },
      yaxis: { title: "Peak Lineage Detection (%)", range: [0, 114], gridcolor: "#e2e8f0" },
      showlegend: false
    }, { responsive: true, displaylogo: false });

    filterOpenTargetsTable();
  }

  function filterOpenTargetsTable() {
    if (!STATE.trans) return;
    const ctSel = document.getElementById("flt-ot-ct").value;
    const stSel = document.getElementById("flt-ot-stage").value;
    const q = document.getElementById("flt-ot-q").value.trim().toLowerCase();

    const tbody = document.querySelector("#tbl-ot tbody");
    tbody.innerHTML = "";

    STATE.trans.druggable_targets_220.forEach((r) => {
      if (ctSel !== "ALL" && r.dominant_cell_class !== ctSel) return;
      const phase = Number(r.max_clinical_phase || 0);
      const statusStr = String(r.clinical_status || "");
      if (stSel === "Approved" && phase !== 4) return;
      if (stSel === "Clinical" && !(phase === 2 || phase === 3)) return;
      if (stSel === "Tractable" && !(phase === 0 && (r.sm_tractable === true || r.sm_tractable === "True" || r.ab_tractable === true || r.ab_tractable === "True"))) return;

      if (q) {
        const hay = `${r.mouse_gene} ${r.human_symbol} ${r.representative_drugs} ${r.dominant_cell_class}`.toLowerCase();
        if (!hay.includes(q)) return;
      }

      let badgeCls = "pill-slate";
      if (phase === 4) badgeCls = "pill-green";
      else if (phase >= 2) badgeCls = "pill-amber";
      else if (statusStr.includes("Tractable")) badgeCls = "pill-blue";

      const sm = r.sm_tractable === true || r.sm_tractable === "True" ? "SM✓" : "SM–";
      const ab = r.ab_tractable === true || r.ab_tractable === "True" ? "AB✓" : "AB–";
      const ensUrl = r.human_ensembl_id ? `https://platform.opentargets.org/target/${r.human_ensembl_id}` : "#";

      const tr = document.createElement("tr");
      tr.innerHTML =
        `<td><strong>${r.mouse_gene}</strong> &rarr; <a href="${ensUrl}" target="_blank" rel="noopener">${r.human_symbol}</a></td>` +
        `<td>${r.dominant_cell_class} (${Number(r.cell_class_tau_pub3dec).toFixed(3)})</td>` +
        `<td><span class="pill ${badgeCls}">${statusStr}</span></td>` +
        `<td><code>${sm} / ${ab}</code></td>` +
        `<td>${r.representative_drugs || "—"}</td>`;
      tbody.appendChild(tr);
    });
  }

  function renderQcModule() {
    if (!STATE.qc) return;
    const lib = document.getElementById("sel-qc-lib").value;
    const thr = Number(document.getElementById("sel-qc-thr").value);
    const rows = STATE.qc.umi_curve_224.filter((d) => d.Library === lib);

    const groups = ["All_Nuclei", "Excitatory", "Inhibitory", "Astrocytes", "OPCs", "Vascular/Mural", "Microglia", "Oligodendrocytes"];
    const traces = groups.map((grp) => {
      const sub = rows.filter((r) => r.CellClass === grp).sort((a, b) => a.Threshold_UMI - b.Threshold_UMI);
      const isAll = grp === "All_Nuclei";
      return {
        type: "scatter",
        mode: "lines+markers",
        name: grp === "All_Nuclei" ? "All Nuclei" : grp,
        x: sub.map((r) => Number(r.Threshold_UMI)),
        y: sub.map((r) => Number(r.Retained_Pct_of_Class)),
        line: {
          color: PALETTE_CT[grp] || "#334155",
          width: isAll ? 3.2 : 2.1,
          dash: isAll ? "dash" : "solid"
        },
        marker: { size: isAll ? 7 : 6 },
        hovertemplate: `<b>${grp}</b> (${lib})<br>Threshold: %{x} UMIs<br>Retained: %{y:.2f}%<extra></extra>`
      };
    });

    Plotly.react("plot-umi-curve", traces, {
      margin: { l: 55, r: 18, t: 16, b: 46 },
      paper_bgcolor: "#ffffff",
      plot_bgcolor: "#f8fafc",
      xaxis: { title: "UMI Threshold per Nucleus", gridcolor: "#e2e8f0" },
      yaxis: { title: "Retained Nuclei (% of ≥500 Baseline)", range: [0, 106], gridcolor: "#e2e8f0" },
      shapes: [{
        type: "line",
        x0: thr,
        x1: thr,
        y0: 0,
        y1: 104,
        line: { color: "#dc2626", width: 1.6, dash: "dot" }
      }],
      legend: { orientation: "h", y: 1.15, x: 0, font: { size: 11 } }
    }, { responsive: true, displaylogo: false });

    const allRow = rows.find((r) => r.CellClass === "All_Nuclei" && Number(r.Threshold_UMI) === thr);
    const oliRow = rows.find((r) => r.CellClass === "Oligodendrocytes" && Number(r.Threshold_UMI) === thr);
    const micRow = rows.find((r) => r.CellClass === "Microglia" && Number(r.Threshold_UMI) === thr);
    if (allRow && oliRow && micRow) {
      const decExcl = allRow.Median_decontX_Excluded_Pct !== null && !Number.isNaN(Number(allRow.Median_decontX_Excluded_Pct))
        ? `${Number(allRow.Median_decontX_Excluded_Pct).toFixed(2)}%`
        : "N/A (baseline)";
      document.getElementById("qc-readout-box").innerHTML =
        `<strong>${lib} @ ${allRow.Rule} UMIs:</strong> Overall retained <strong>${fmtInt(allRow.Retained_Nuclei)} / ${fmtInt(allRow.Baseline_Nuclei)} (${Number(allRow.Retained_Pct_of_Class).toFixed(2)}%)</strong> · ` +
        `Oligodendrocytes retained <strong>${Number(oliRow.Retained_Pct_of_Class).toFixed(2)}%</strong> · ` +
        `Microglia retained <strong>${Number(micRow.Retained_Pct_of_Class).toFixed(2)}%</strong> · ` +
        `Median decontX retained <strong>${Number(allRow.Median_decontX_Retained_Pct).toFixed(2)}%</strong> vs. excluded <strong>${decExcl}</strong>.`;
    }
  }

  function renderKmerTable() {
    if (!STATE.qc) return;
    const tbody = document.querySelector("#tbl-kmer tbody");
    tbody.innerHTML = "";
    STATE.qc.kmer_scan_20.forEach((r) => {
      const hits = Number(r.Total_Hits_in_516564586_R2_Reads || 0);
      const isCtrl = String(r.Probe_ID).startsWith("MT_CTRL");
      const tr = document.createElement("tr");
      tr.innerHTML =
        `<td><code>${r.Probe_ID}</code></td>` +
        `<td>${r.Cassette_or_ChrM_Pos_nt}</td>` +
        `<td>${r.Dist_Upstream_of_AATAAA_nt !== "" ? r.Dist_Upstream_of_AATAAA_nt + " nt" : "mtRNA +Ctrl"}</td>` +
        `<td><code>${r.Probe_23mer_Sequence}</code></td>` +
        `<td>${r.Region_Description}</td>` +
        `<td><span class="pill ${isCtrl ? "pill-green" : "pill-slate"}">${fmtInt(hits)}</span></td>`;
      tbody.appendChild(tr);
    });
  }

  function exportQueriedCsv() {
    if (!STATE.lastQueriedRows.length) return;
    const cols = Object.keys(STATE.lastQueriedRows[0]);
    const lines = [
      cols.join(","),
      ...STATE.lastQueriedRows.map((r) => cols.map((c) => `"${String(r[c]).replace(/"/g, '""')}"`).join(","))
    ];
    const blob = new Blob([lines.join("\n")], { type: "text/csv;charset=utf-8;" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = "TBI_HippoAtlas_gene_query.csv";
    a.click();
    URL.revokeObjectURL(url);
  }

  async function init() {
    setupTabs();
    try {
      const [cellsRes, genesRes, transRes, qcRes] = await Promise.all([
        fetch("data/cells_35047.json"),
        fetch("data/genes_32285.json"),
        fetch("data/translational_bundle.json"),
        fetch("data/qc_bundle.json")
      ]);
      STATE.cells = await cellsRes.json();
      STATE.genes = await genesRes.json();
      STATE.trans = await transRes.json();
      STATE.qc = await qcRes.json();

      buildGeneLookup(STATE.genes);
      renderAtlas();
      renderGeneModule();
      renderHipposeqHeatmap();
      renderTranslationalModule();
      renderQcModule();
      renderKmerTable();

      document.getElementById("sel-proj").addEventListener("change", renderAtlas);
      document.getElementById("sel-color").addEventListener("change", renderAtlas);
      document.getElementById("chk-singlet-only").addEventListener("change", renderAtlas);

      document.getElementById("btn-run-gene").addEventListener("click", renderGeneModule);
      document.getElementById("btn-dl-gene").addEventListener("click", exportQueriedCsv);
      document.querySelectorAll(".chip-btn[data-preset]").forEach((btn) => {
        btn.addEventListener("click", () => {
          document.getElementById("inp-genes").value = btn.dataset.preset;
          renderGeneModule();
        });
      });

      document.getElementById("flt-ot-ct").addEventListener("change", filterOpenTargetsTable);
      document.getElementById("flt-ot-stage").addEventListener("change", filterOpenTargetsTable);
      document.getElementById("flt-ot-q").addEventListener("input", filterOpenTargetsTable);

      document.getElementById("sel-qc-lib").addEventListener("change", renderQcModule);
      document.getElementById("sel-qc-thr").addEventListener("change", renderQcModule);
    } catch (err) {
      console.error("Failed to initialize TBI-HippoAtlas:", err);
      const box = document.getElementById("atlas-summary-box");
      if (box) box.textContent = "Error loading JSON bundles: " + err.message;
    }
  }

  document.addEventListener("DOMContentLoaded", init);
})();
