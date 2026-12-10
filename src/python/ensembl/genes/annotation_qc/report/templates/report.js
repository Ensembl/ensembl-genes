/* Annotation QC assessment report: renders the embedded bundle data. Computes no metric:
   every number shown is a value, numerator or denominator written in the bundle.
   All bundle text (ids, reasons, details) is inserted with textContent, never as HTML. */
(function () {
  "use strict";
  const DATA = JSON.parse(document.getElementById("report-data").textContent);
  const records = (t) => t.rows.map((r) => Object.fromEntries(t.columns.map((c, i) => [c, r[i]])));
  const METRICS = records(DATA.metrics);
  for (const m of Object.keys(DATA.distributions)) DATA.distributions[m] = records(DATA.distributions[m]);
  const DEFS = Object.fromEntries(DATA.definition_list.map((d) => [d.metric_id, d]));
  const MODULES = DATA.manifest.modules || {};
  let SCOPE = "all";

  // -- DOM helpers ---------------------------------------------------------
  function el(tag, attrs, ...children) {
    const node = document.createElement(tag);
    for (const [k, v] of Object.entries(attrs || {})) {
      if (v === null || v === undefined) continue;
      if (k === "class") node.className = v;
      else if (k === "text") node.textContent = String(v);
      else if (k.startsWith("on")) node.addEventListener(k.slice(2), v);
      else node.setAttribute(k, String(v));
    }
    for (const child of children.flat()) {
      if (child === null || child === undefined || child === false) continue;
      node.appendChild(typeof child === "string" || typeof child === "number" ? document.createTextNode(String(child)) : child);
    }
    return node;
  }
  const SVG = "http://www.w3.org/2000/svg";
  function svg(tag, attrs) {
    const node = document.createElementNS(SVG, tag);
    for (const [k, v] of Object.entries(attrs || {})) {
      if (k === "text") node.textContent = String(v);
      else node.setAttribute(k, String(v));
    }
    return node;
  }

  // -- values --------------------------------------------------------------
  function num(text) {
    if (text === null || text === undefined || text === "") return null;
    const v = Number(text);
    return Number.isFinite(v) ? v : null;
  }
  function fmtInt(v) { return Math.round(v).toLocaleString("en-US"); }
  function fmtNumber(v) {
    if (v === null) return "";
    if (Number.isInteger(v)) return fmtInt(v);
    const abs = Math.abs(v);
    return abs >= 100 ? v.toLocaleString("en-US", { maximumFractionDigits: 1 })
      : v.toLocaleString("en-US", { maximumSignificantDigits: 4 });
  }
  function fmtPct(v) {
    const p = v * 100;
    return (p !== 0 && Math.abs(p) < 0.1 ? p.toPrecision(2) : p.toFixed(p === 100 || p === 0 ? 0 : 1)) + "%";
  }
  function fmtValue(row) {
    const v = num(row.value);
    if (v === null) return "";
    if (row.statistic === "fraction" || row.unit === "fraction") return fmtPct(v);
    return fmtNumber(v);
  }
  function pill(status, label) {
    return el("span", { class: "pill " + status, text: label || status.replace(/_/g, " ") });
  }
  function valueNode(row, opts) {
    opts = opts || {};
    if (!row) return el("span", { class: "missing", text: "not reported" });
    if (row.status !== "ok") {
      return el("span", {}, pill(row.status), row.reason ? el("span", { class: "muted", text: " " + row.reason }) : null);
    }
    const shown = fmtValue(row);
    const parts = [el("span", { text: shown, title: "value " + row.value + (row.unit ? " " + row.unit : "") })];
    if (!opts.bare && num(row.denominator) !== null) {
      parts.push(el("span", { class: "muted", text: " " + fmtInt(num(row.numerator)) + " / " + fmtInt(num(row.denominator)) }));
    } else if (!opts.bare && row.unit && row.statistic !== "fraction" && !["count", "fraction"].includes(row.unit)) {
      parts.push(el("span", { class: "muted", text: " " + row.unit }));
    }
    return el("span", {}, parts);
  }

  // -- metric lookup -------------------------------------------------------
  function select(metricId, opts) {
    opts = opts || {};
    const scope = opts.scope || SCOPE;
    return METRICS.filter((r) => r.metric_id === metricId && r.scope === scope
      && (opts.stratum === undefined || r.stratum === opts.stratum)
      && (opts.statistic === undefined || r.statistic === opts.statistic));
  }
  function one(metricId, stratum, statistic) {
    const found = select(metricId, { stratum: stratum || "all", statistic: statistic });
    if (found.length) return found[0];
    // A metric without a value (not_applicable, not_available, ...) is written with statistic "value":
    // show its status and reason rather than "not reported".
    const missing = select(metricId, { stratum: stratum || "all" }).filter((r) => r.status !== "ok");
    return missing.length ? missing[0] : null;
  }
  function name(metricId) {
    const d = DEFS[metricId];
    return d ? d.name : metricId;
  }
  function moduleOf(metricId) {
    const d = DEFS[metricId];
    return d ? d.module : (metricId.startsWith("cmp.") ? "reference" : "");
  }

  // -- building blocks -----------------------------------------------------
  function tile(label, row, note) {
    return el("div", { class: "tile", title: DEFS[row && row.metric_id] ? DEFS[row.metric_id].definition : "" },
      el("div", { class: "label", text: label }),
      el("div", { class: "value" }, valueNode(row, { bare: true })),
      row && row.status === "ok" && num(row.denominator) !== null
        ? el("div", { class: "note", text: fmtInt(num(row.numerator)) + " of " + fmtInt(num(row.denominator)) })
        : (note ? el("div", { class: "note", text: note }) : null));
  }
  function textTile(label, value, note) {
    return el("div", { class: "tile" }, el("div", { class: "label", text: label }),
      el("div", { class: "value", text: value }), note ? el("div", { class: "note", text: note }) : null);
  }
  function definitionNote(metricId) {
    const d = DEFS[metricId];
    return d ? el("p", { class: "muted", text: d.definition }) : null;
  }

  function catBars(metricId, prefix, title) {
    const lead = prefix ? prefix + "|category=" : "category=";
    const rows = select(metricId).filter((r) => r.stratum.startsWith(lead));
    const box = el("div", {}, el("h3", { text: title || name(metricId) }));
    if (!rows.length) {
      const any = select(metricId);
      box.appendChild(any.length ? valueNode(any[0]) : el("span", { class: "missing", text: "not reported" }));
      return box;
    }
    const max = Math.max(1, ...rows.map((r) => num(r.numerator) || 0));
    const grid = el("div", { class: "catbars", role: "table" });
    for (const r of rows) {
      const count = num(r.numerator) || 0;
      const label = r.stratum.slice(lead.length);
      grid.appendChild(el("div", { class: "mono", text: label }));
      const fill = el("div", { class: "fill" });
      fill.style.width = (100 * count / max) + "%";
      if (!count) fill.style.background = "transparent";
      grid.appendChild(el("div", { class: "track", title: label + ": " + fmtInt(count) }, fill));
      grid.appendChild(el("div", { class: "num" },
        r.status === "ok" ? fmtInt(count) + " (" + fmtPct(num(r.value)) + ")" : valueNode(r)));
    }
    box.appendChild(grid);
    const total = num(rows[0].denominator);
    box.appendChild(el("div", { class: "stats", text: "Total " + (total === null ? "–" : fmtInt(total)) + " " + (DEFS[metricId] ? DEFS[metricId].unit : "") }));
    return box;
  }

  function summaryLine(metricId, stratum) {
    const stats = ["n", "mean", "median", "min", "max"].map((s) => [s, one(metricId, stratum, s)]);
    const node = el("div", { class: "stats" });
    for (const [s, row] of stats) {
      node.appendChild(el("span", { text: s + " " }));
      node.appendChild(row ? valueNode(row, { bare: true }) : el("span", { class: "missing", text: "–" }));
      node.appendChild(document.createTextNode("   "));
    }
    return node;
  }

  function distributionRows(metricId, stratum) {
    const rows = (DATA.distributions[moduleOf(metricId)] || []).filter((r) => r.metric_id === metricId
      && r.scope === SCOPE && r.stratum === stratum);
    return rows;
  }

  function histogram(metricId, opts) {
    opts = opts || {};
    const box = el("div", { class: "chart-box" });
    const strata = [...new Set((DATA.distributions[moduleOf(metricId)] || [])
      .filter((r) => r.metric_id === metricId && r.scope === SCOPE && r.bin_start !== null).map((r) => r.stratum))];
    let stratum = strata.includes(opts.stratum || "all") ? (opts.stratum || "all") : (strata[0] || "all");
    const head = el("h3", { text: opts.title || name(metricId) });
    box.appendChild(head);
    const body = el("div");
    box.appendChild(body);
    if (strata.length > 1) {
      const sel = el("select", { "aria-label": "stratum", onchange: (e) => { stratum = e.target.value; draw(); } },
        strata.map((s) => el("option", { value: s, text: s })));
      sel.value = stratum;
      head.appendChild(document.createTextNode(" "));
      head.appendChild(sel);
    }
    function draw() {
      body.textContent = "";
      body.appendChild(summaryLine(metricId, stratum));
      const all = distributionRows(metricId, stratum);
      const bins = all.filter((r) => r.bin_start !== null);
      const outside = all.find((r) => r.bin_label === "outside_bins");
      if (!bins.length) {
        body.appendChild(el("div", { class: "missing", text: "No distribution for this population." }));
        return;
      }
      // trim empty bins at both ends for legibility (all bins are listed in the table view)
      let lo = 0, hi = bins.length - 1;
      while (lo < hi && num(bins[lo].count) === 0) lo++;
      while (hi > lo && num(bins[hi].count) === 0) hi--;
      const shown = bins.slice(lo, hi + 1);
      const W = 640, H = 170, L = 44, B = 34, T = 8;
      const max = Math.max(1, ...shown.map((r) => num(r.count)));
      const bw = (W - L) / shown.length;
      const chart = el("div", { class: "chart" });
      const s = svg("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": name(metricId) + " histogram" });
      for (let i = 0; i <= 4; i++) {
        const y = T + (H - B - T) * (1 - i / 4);
        s.appendChild(svg("line", { class: "gridline", x1: L, x2: W, y1: y, y2: y }));
        s.appendChild(svg("text", { x: L - 6, y: y + 3, "text-anchor": "end", text: fmtNumber(Math.round(max * i / 4)) }));
      }
      s.appendChild(svg("line", { class: "axis", x1: L, x2: W, y1: H - B, y2: H - B }));
      const tip = el("div", { class: "tooltip" });
      const labelEvery = Math.max(1, Math.ceil(shown.length / 12));
      shown.forEach((r, i) => {
        const c = num(r.count);
        const h = (H - B - T) * c / max;
        const x = L + i * bw;
        const gap = bw > 6 ? 2 : (bw > 3 ? 1 : 0);
        const bar = svg("path", {
          class: "bar",
          d: roundedTop(x + gap / 2, H - B - h, Math.max(0.5, bw - gap), h, Math.min(4, (bw - gap) / 2)),
        });
        s.appendChild(bar);
        const hit = svg("rect", { class: "hit", x: x, y: T, width: bw, height: H - B - T });
        hit.addEventListener("mousemove", (ev) => {
          bar.classList.add("hot");
          tip.textContent = r.bin_label + ": " + fmtInt(c);
          tip.style.display = "block";
          const rect = chart.getBoundingClientRect();
          tip.style.left = (ev.clientX - rect.left + 12) + "px";
          tip.style.top = (ev.clientY - rect.top - 28) + "px";
        });
        hit.addEventListener("mouseleave", () => { bar.classList.remove("hot"); tip.style.display = "none"; });
        s.appendChild(hit);
        if (i % labelEvery === 0) {
          s.appendChild(svg("text", { x: x + bw / 2, y: H - B + 12, "text-anchor": "middle", text: r.bin_label }));
        }
      });
      s.appendChild(svg("text", { x: L + (W - L) / 2, y: H - 4, "text-anchor": "middle",
        text: (DEFS[metricId] ? DEFS[metricId].unit : "") + (stratum !== "all" ? " · " + stratum : "") }));
      chart.appendChild(s);
      chart.appendChild(tip);
      body.appendChild(chart);
      if (outside) body.appendChild(el("div", { class: "muted", text: "Outside bins: " + fmtInt(num(outside.count)) }));
      body.appendChild(el("details", {}, el("summary", { text: "Table view" }),
        table(["bin_label", "bin_start", "bin_end", "count"], all, { numeric: ["count"] })));
    }
    draw();
    return box;
  }
  function roundedTop(x, y, w, h, r) {
    if (h <= 0) return `M${x},${y}h${w}`;
    r = Math.min(r, h, w / 2);
    return `M${x},${y + h}V${y + r}Q${x},${y} ${x + r},${y}H${x + w - r}Q${x + w},${y} ${x + w},${y + r}V${y + h}Z`;
  }

  function table(columns, rows, opts) {
    opts = opts || {};
    const numeric = new Set(opts.numeric || []);
    const mono = new Set(opts.mono || []);
    const nowrap = new Set(opts.nowrap || []);
    const t = el("table", { class: "data" },
      el("thead", {}, el("tr", {}, columns.map((c) => el("th", { text: c })))));
    const tb = el("tbody");
    for (const r of rows) {
      tb.appendChild(el("tr", {}, columns.map((c) => {
        const v = r[c];
        if (opts.render && opts.render[c]) return el("td", {}, opts.render[c](r));
        const cls = numeric.has(c) ? "num" : (nowrap.has(c) ? "mono nowrap" : (mono.has(c) ? "mono" : null));
        return el("td", { class: cls, text: v === null || v === undefined ? "" : (numeric.has(c) && num(v) !== null ? fmtNumber(num(v)) : v) });
      })));
    }
    t.appendChild(tb);
    return el("div", { class: "tablewrap" }, t);
  }

  function searchTable(columns, rows, opts) {
    opts = opts || {};
    const limit = opts.limit || 200;
    const box = el("div");
    const filters = {};
    const controls = el("div", { class: "controls" });
    const search = el("input", { type: "search", placeholder: "Search " + (opts.what || "rows"), "aria-label": "search" });
    controls.appendChild(search);
    for (const col of opts.filters || []) {
      const values = [...new Set(rows.map((r) => r[col]))].filter((v) => v !== null && v !== "").sort();
      const sel = el("select", { "aria-label": col }, el("option", { value: "", text: "all " + col }),
        values.map((v) => el("option", { value: v, text: v })));
      filters[col] = sel;
      controls.appendChild(sel);
    }
    const count = el("span", { class: "muted" });
    controls.appendChild(count);
    const notice = truncationNotice(rows.length, opts);
    if (notice) box.appendChild(notice);
    box.appendChild(controls);
    const holder = el("div");
    box.appendChild(holder);
    let shown = limit;
    const more = el("button", { text: "Show more", onclick: () => { shown += limit; draw(); } });
    function draw() {
      const q = search.value.trim().toLowerCase();
      const hits = rows.filter((r) => Object.entries(filters).every(([c, s]) => !s.value || r[c] === s.value)
        && (!q || columns.some((c) => String(r[c] === null || r[c] === undefined ? "" : r[c]).toLowerCase().includes(q))));
      holder.textContent = "";
      holder.appendChild(table(columns, hits.slice(0, shown), opts));
      count.textContent = fmtInt(Math.min(shown, hits.length)) + " of " + fmtInt(hits.length)
        + (hits.length === rows.length ? "" : " matching") + " embedded " + (opts.what || "rows") + " shown";
      if (hits.length > shown) holder.appendChild(more);
    }
    search.addEventListener("input", () => { shown = limit; draw(); });
    Object.values(filters).forEach((s) => s.addEventListener("change", () => { shown = limit; draw(); }));
    draw();
    return box;
  }

  // A visible note whenever the page embeds fewer rows than the bundle holds.
  function truncationNotice(embedded, opts) {
    if (opts.total === undefined || opts.total <= embedded) return null;
    const box = el("div", { class: "banner truncated", role: "note" });
    box.appendChild(el("strong", { text: "Truncated: " }));
    box.appendChild(el("span", { text: "this report embeds " + fmtInt(embedded) + " of " + fmtInt(opts.total) + " " + (opts.what || "rows")
      + (opts.selection ? " (" + opts.selection + ")" : "") + ". All " + fmtInt(opts.total) + " are in " + opts.file + " in the bundle." }));
    const byCode = opts.byCode || {};
    const cut = Object.keys(byCode).sort().filter((c) => byCode[c].embedded < byCode[c].total);
    if (cut.length) {
      box.appendChild(table(["code", "embedded", "total"], cut.map((c) => ({ code: c, embedded: byCode[c].embedded, total: byCode[c].total })),
        { numeric: ["embedded", "total"] }));
    }
    return box;
  }

  function diagnostics(module) {
    const d = DATA.diagnostics[module];
    if (!d || !d.total) return el("p", { class: "muted", text: "No diagnostics." });
    return searchTable(["severity", "code", "seqid", "start", "end", "strand", "gene_id", "transcript_id", "feature", "value", "detail"],
      d.rows, { filters: ["severity", "code"], mono: ["gene_id", "transcript_id"], numeric: ["start", "end"],
        total: d.total, file: "diagnostics/" + module + ".tsv.gz", what: "diagnostics", selection: d.selection, byCode: d.by_code });
  }

  function moduleBanner(module) {
    const m = MODULES[module];
    if (!m) return el("div", { class: "banner", text: "Module not run." });
    if (m.status === "ok") return null;
    return el("div", { class: "banner " + m.status }, pill(m.status), " ", el("span", { text: m.reason || "" }));
  }

  function metricTable(predicate) {
    const rows = METRICS.filter((r) => r.scope === SCOPE && predicate(r));
    return searchTable(["metric_id", "stratum", "statistic", "value", "numerator", "denominator", "unit", "status", "reason"],
      rows, { filters: ["status"], nowrap: ["metric_id"], numeric: ["numerator", "denominator"], limit: 100,
        render: { value: (r) => valueNode(r, { bare: true }) }, what: "metrics" });
  }

  // -- sections ------------------------------------------------------------
  const SECTIONS = [];
  function section(id, title, lead, build) { SECTIONS.push({ id, title, lead, build }); }

  section("overview", "1. Overview and identity", "Inputs, modules, implementation identities and headline values.", (s) => {
    const conv = DATA.validation.stop_codon_convention;
    s.appendChild(el("div", { class: "grid" },
      tile("Sequences in FASTA", one("asm.sequence_count")),
      tile("Total sequence length", one("asm.total_length")),
      tile("Genes", one("ann.gene_count")),
      tile("Transcripts", one("ann.transcript_count")),
      tile("Coding transcripts", one("ann.coding_transcript_count")),
      tile("Complete ORFs (ORF-eligible models)", one("cds.orf_complete", "all", "fraction")),
      tile("Transcripts with structure errors", one("val.structure_issues", "all", "fraction")),
      textTile("Stop codon in CDS", conv ? conv.value : "–", conv ? conv.status : "not assessed")));
    s.appendChild(el("h3", { text: "Inputs" }));
    const inputs = Object.entries(DATA.manifest.inputs || {}).map(([role, rec]) => ({
      role, name: rec ? rec.name : "(not supplied)", format: rec && rec.format ? rec.format : "",
      bytes: rec ? rec.bytes : "", sha256: rec ? rec.sha256 : "" }));
    s.appendChild(table(["role", "name", "format", "bytes", "sha256"], inputs, { numeric: ["bytes"], mono: ["sha256"] }));
    s.appendChild(el("h3", { text: "Modules" }));
    const mods = Object.entries(MODULES).map(([m, rec]) => ({
      module: m, status: rec.status, reason: rec.reason, definition: rec.definition_version,
      fingerprint: rec.implementation.fingerprint.slice(0, 16), registry: rec.registry.status }));
    s.appendChild(table(["module", "status", "reason", "definition", "fingerprint", "registry"], mods, {
      mono: ["fingerprint"], render: { status: (r) => pill(r.status), registry: (r) => pill(r.registry) } }));
    const sw = DATA.manifest.software || {};
    s.appendChild(el("p", { class: "muted", text: "Software: ensembl-genes " + (sw.ensembl_genes || "?") + ", commit "
      + (sw.git_commit || "unknown") + (sw.git_uncommitted_changes ? " (with uncommitted changes)" : "")
      + ". Metric definitions " + DATA.manifest.definition_version + "." }));
  });

  section("validation", "2. Validation and limitations", "Compatibility with the FASTA, conventions and how each was established, limitations and diagnostics. Nothing is repaired.", (s) => {
    const v = DATA.validation;
    s.appendChild(el("div", { class: "grid" },
      tile("Annotation sequences in FASTA", one("val.sequences_in_fasta", "all", "fraction")),
      tile("Records within sequence bounds", one("val.features_within_bounds", "all", "fraction")),
      textTile("Annotation format", v.annotation_format || "–"),
      textTile("Errors / warnings / info", ["error", "warning", "info"].map((k) => fmtInt((v.severity_counts || {})[k] || 0)).join(" / "), "validity diagnostics")));
    const missing = (v.compatibility || {}).annotation_sequences_missing_from_fasta || [];
    if (missing.length) s.appendChild(el("div", { class: "banner failed" }, "Annotation sequences absent from the FASTA: ", el("span", { class: "mono", text: missing.join(", ") })));
    s.appendChild(el("h3", { text: "Conventions" }));
    s.appendChild(table(["name", "value", "status", "evidence"], (v.conventions || []).map((c) => ({
      name: c.name, value: typeof c.value === "string" ? c.value : JSON.stringify(c.value), status: c.status,
      evidence: typeof c.evidence === "string" ? c.evidence : JSON.stringify(c.evidence) })), {
      render: { status: (r) => pill(r.status) }, mono: ["evidence"] }));
    s.appendChild(el("h3", { text: "Limitations" }));
    const lims = v.limitations || [];
    s.appendChild(lims.length ? el("ul", {}, lims.map((l) => el("li", {}, el("b", { text: l.code }), " — ", el("span", { text: l.detail }),
      l.transcripts ? el("span", { class: "muted", text: " (" + fmtInt(l.transcripts) + " transcripts)" }) : null,
      l.sequences ? el("span", { class: "mono", text: " " + l.sequences.join(", ") }) : null)))
      : el("p", { class: "muted", text: "No limitations recorded." }));
    const scopes = Object.entries(v.analysis_scopes || {});
    if (scopes.length) {
      s.appendChild(el("h3", { text: "Analysis scopes" }));
      s.appendChild(table(["scope", "sequences", "missing_from_fasta", "missing_from_annotation"], scopes.map(([k, c]) => ({
        scope: k, sequences: c.sequences.join(", "), missing_from_fasta: c.missing_from_fasta.join(", "),
        missing_from_annotation: c.missing_from_annotation.join(", ") })), { mono: ["sequences"] }));
    }
    s.appendChild(catBars("val.issue_counts", null, "Diagnostics by issue code"));
    s.appendChild(el("h3", { text: "Validity diagnostics" }));
    s.appendChild(diagnostics("validity"));
  });

  section("assembly", "3. Assembly", "Properties of the supplied FASTA (which may be a subset of the published assembly).", (s) => {
    const banner = moduleBanner("assembly"); if (banner) s.appendChild(banner);
    s.appendChild(el("div", { class: "grid" },
      tile("Sequence N50", one("asm.sequence_n50")), tile("Sequence L50", one("asm.sequence_l50")),
      tile("Sequence N90", one("asm.sequence_n90")), tile("Contigs", one("asm.contig_count")),
      tile("Contig N50", one("asm.contig_n50")), tile("GC (of A/C/G/T)", one("asm.gc_fraction", "all", "fraction")),
      tile("N", one("asm.n_fraction", "all", "fraction")), tile("Ambiguity codes", one("asm.ambiguous_fraction", "all", "fraction")),
      tile("Soft-masked", one("asm.soft_masked_fraction", "all", "fraction")), tile("Invalid characters", one("asm.invalid_characters"))));
    s.appendChild(histogram("asm.sequence_length"));
    const seq = DATA.tables.assembly_sequences;
    if (seq) {
      s.appendChild(el("h3", { text: "Sequences" }));
      s.appendChild(searchTable(seq.columns, seq.rows, { numeric: seq.columns.filter((c) => c !== "seqid"), mono: ["seqid"],
        total: seq.total, file: "features/assembly.sequences.tsv.gz", what: "sequences", selection: seq.selection }));
    }
  });

  section("composition", "4. Gene and transcript composition", "All transcripts, by normalised class (original biotypes are kept).", (s) => {
    const banner = moduleBanner("composition"); if (banner) s.appendChild(banner);
    const strata = [...new Set(select("ann.transcript_count").map((r) => r.stratum))];
    const ids = ["ann.gene_count", "ann.transcript_count", "ann.coding_transcript_count", "ann.exon_count_transcript_level",
      "ann.exon_count_unique", "ann.cds_segment_count_transcript_level", "ann.cds_segment_count_unique",
      "ann.intron_count_transcript_level", "ann.intron_count_unique"];
    // A metric unavailable as a whole (e.g. introns of a CDS-only annotation) has only an "all" row: show it per class too.
    const whole = (id) => { const a = one(id, "all"); return a && a.status !== "ok" ? a : null; };
    const rows = strata.map((st) => { const r = { stratum: st }; ids.forEach((id) => { r[id] = one(id, st) || whole(id); }); return r; });
    const render = {}; ids.forEach((id) => { render[id] = (r) => valueNode(r[id], { bare: true }); });
    s.appendChild(el("h3", { text: "Counts by class (transcript-level and unique features)" }));
    s.appendChild(table(["stratum"].concat(ids), rows, { render }));
    s.appendChild(el("div", { class: "two" },
      catBars("ann.gene_class", null, "Genes by class and class source"),
      catBars("ann.transcript_biotype", null, "Transcripts by biotype as written")));
    s.appendChild(el("div", { class: "two" },
      histogram("ann.transcripts_per_gene"), histogram("ann.exons_per_transcript"),
      histogram("ann.transcript_length"), histogram("ann.cds_length"),
      histogram("ann.exon_length"), histogram("ann.intron_length"),
      histogram("ann.gene_span"), histogram("ann.representative_cds_length")));
    s.appendChild(el("div", { class: "grid" }, tile("Single-exon transcripts", one("ann.single_exon_transcripts", "all", "fraction"))));
    s.appendChild(el("p", { class: "muted", text: "Representative policy: " + (DATA.manifest.parameters || {}).representative_policy }));
  });

  section("structure", "5. Structural integrity", "Hierarchy, coordinates, strand, exon and CDS structure, phase, representation and partial models.", (s) => {
    const banner = moduleBanner("validity"); if (banner) s.appendChild(banner);
    s.appendChild(el("div", { class: "grid" },
      tile("Transcripts with structure errors", one("val.structure_issues", "all", "fraction")),
      tile("Transcripts with documented exceptions", one("val.translation_exceptions"))));
    s.appendChild(el("div", { class: "two" },
      catBars("val.annotation_type"), catBars("val.cds_phase"),
      catBars("val.partial_models", "source=annotated", "Partial models (annotation markers)"),
      catBars("val.partial_models", "source=first_cds_phase", "Partial models (first CDS phase)")));
    s.appendChild(el("details", {}, el("summary", { text: "All validity metrics" }), metricTable((r) => r.module === "validity")));
  });

  section("cds", "6. CDS and ORF integrity", "Codons read after the first segment's phase, with the translation table of each sequence.", (s) => {
    const banner = moduleBanner("cds_integrity"); if (banner) s.appendChild(banner);
    const conv = DATA.validation.stop_codon_convention;
    s.appendChild(el("div", { class: "grid" },
      tile("Complete ORFs (ORF-eligible models)", one("cds.orf_complete", "all", "fraction")),
      tile("Length in frame (3' complete)", one("cds.length_multiple_of_three", "all", "fraction")),
      tile("CDS with ambiguous bases", one("cds.ambiguous_bases", "all", "fraction")),
      textTile("Stop codon in CDS", conv ? conv.value : "–", conv ? conv.status + " (" + fmtInt(conv.evidence.informative_transcripts) + " informative of " +
        fmtInt(conv.evidence.decidable_transcripts) + " decidable models; " + fmtInt(conv.evidence.no_stop) + " without a stop"
        + (conv.evidence.minority_convention ? "; " + fmtInt(conv.evidence.minority_convention_transcripts) + " minority " + conv.evidence.minority_convention : "")
        + ")" : "")));
    s.appendChild(el("div", { class: "two" },
      catBars("cds.start_codon"), catBars("cds.terminal_stop"), catBars("cds.internal_stop"), catBars("cds.genetic_code"),
      ...(DEFS["cds.orf_eligibility"] ? [catBars("cds.orf_eligibility")] : []),
      histogram("ann.protein_length")));
    const reasons = DATA.validation.cds_not_assessable || {};
    s.appendChild(el("p", { class: "muted", text: "Not assessable — whole transcript: " + JSON.stringify(reasons.not_assessable_reasons || {})
      + "; start: " + JSON.stringify(reasons.start_not_assessable_reasons || {}) + "; stop: " + JSON.stringify(reasons.terminal_not_assessable_reasons || {}) }));
    const ex = DATA.examples.cds;
    if (ex) {
      s.appendChild(el("h3", { text: "Representative examples (incomplete or not assessable models)" }));
      s.appendChild(searchTable(ex.columns, ex.rows, { filters: ["start_class", "terminal_stop", "internal_stop"], mono: ["transcript_id", "gene_id"],
        total: ex.total, file: "features/cds_integrity.cds.tsv.gz", what: "incomplete or not assessable transcripts",
        selection: ex.selection }));
    }
    s.appendChild(el("h3", { text: "CDS diagnostics" }));
    s.appendChild(diagnostics("cds_integrity"));
  });

  section("gaps", "7. Splice motifs and gaps", "Gaps are classified by annotation structure only; length, motif and excised sequence are observations. No length threshold classifies a gap.", (s) => {
    const banner = moduleBanner("gaps"); if (banner) s.appendChild(banner);
    s.appendChild(el("div", { class: "grid" },
      tile("Frameshifting non-intron CDS gaps", one("gap.frameshifting_cds_gaps", "all", "fraction")),
      tile("3 bp in-frame non-intron gaps excising a stop", one("gap.excised_stop_codons", "all", "fraction")),
      ...(DEFS["spl.coding_intron_excised_stop_codons"]
        ? [tile("3 bp coding introns excising a stop", one("spl.coding_intron_excised_stop_codons", "all", "fraction"))] : [])));
    s.appendChild(el("div", { class: "two" },
      catBars("gap.category"), histogram("gap.length", { stratum: "category=annotated_intron" }),
      catBars("spl.annotated_intron_motif"), catBars("spl.coding_intron_motif"), catBars("spl.unresolved_gap_motif")));
    const thresholds = select("gap.short_gap_transcripts");
    s.appendChild(el("h3", { text: "Transcripts with a gap shorter than each reporting cut-off" }));
    s.appendChild(thresholds.length ? table(["stratum", "value"], thresholds, { render: { value: (r) => valueNode(r) } })
      : el("p", { class: "missing", text: "not reported" }));
    const ex = DATA.examples.gaps;
    if (ex) {
      s.appendChild(el("h3", { text: "Representative gaps (up to " + ex.per_category + " per category)" }));
      s.appendChild(searchTable(ex.columns, ex.rows, { filters: ["category", "motif"], mono: ["transcript_id", "excised"],
        numeric: ["start", "end", "length"], total: ex.total, file: "features/gaps.gaps.tsv.gz", what: "gaps",
        selection: ex.selection || ("up to " + ex.per_category + " per category") }));
    }
    s.appendChild(el("h3", { text: "Gap diagnostics" }));
    s.appendChild(diagnostics("gaps"));
  });

  section("utr", "8. Basic UTR and ncRNA", "UTRs from annotated UTR features, otherwise exon parts outside the coding span; not applicable without exon records.", (s) => {
    s.appendChild(el("div", { class: "two" },
      catBars("utr.presence"),
      el("div", {}, el("div", { class: "grid" }, tile("Introns inside UTRs", one("utr.introns")),
        tile("Transcripts of pseudogenes", one("nc.pseudogene_transcripts")))),
      histogram("utr.five_prime_length"), histogram("utr.three_prime_length"), histogram("nc.transcript_length")));
  });

  section("reference", "9. Reference agreement", "The validated pairwise comparator (contract 1.0), run unchanged; values copied verbatim.", (s) => {
    const m = MODULES.reference;
    const banner = moduleBanner("reference");
    if (banner) { s.appendChild(banner); if (m && m.status !== "ok") return; }
    const comp = (m.summary || {}).comparator || {};
    const impl = comp.implementation || {};
    s.appendChild(el("p", { class: "muted", text: "Comparator definitions " + (comp.definition_version || "?") + "; implementation "
      + (impl.fingerprint || "").slice(0, 16) + " (" + (impl.status || "?") + (impl.build_id ? ", build " + impl.build_id : "") + ")."
      + " Policies: " + JSON.stringify(comp.policies || {}) }));
    const pick = (id) => one("cmp." + id, "side=reference");
    s.appendChild(el("div", { class: "grid" },
      tile("Reference genes", pick("reference_genes")),
      tile("Query genes", one("cmp.query_genes", "side=query"))));
    s.appendChild(metricTable((r) => r.module === "reference"));
    s.appendChild(el("p", { class: "muted", text: "Full comparator bundle: " + ((m.summary || {}).bundle || "comparisons/pairwise") }));
  });

  section("evidence", "10. Biological evidence", "Optional evidence supplied with the assessment (never needed by the basic assessment). Sources are registered, sources with a content reader are read and checked against the assembly, and STAR junctions are compared with the annotated introns and CDS gaps.", (s) => {
    const ev = DATA.manifest.evidence;
    if (!ev || !ev.supplied) {
      s.appendChild(el("div", { class: "banner", text: "No biological evidence supplied." + (ev ? ""
        : " This bundle (schema " + DATA.manifest.bundle_schema_version + ") was written before evidence support.") }));
      return;
    }
    const c = ev.counts || {};
    const rd = ev.reading || {};
    const js = ev.junction_support || {};
    if (js.performed) {
      s.appendChild(el("div", { class: "banner", text: "Evidence registered and read; STAR junction support assessed (no other evidence type). "
        + "Support is agreement of annotated junctions with junction observations, counted only among features the evidence could assess; "
        + "it is not proof of correctness, and no qualifying support is never evidence that a feature is wrong. "
        + "Usability describes content and assembly compatibility only; missing or unusable evidence is never zero support." }));
    } else if (rd.performed) {
      s.appendChild(el("div", { class: "banner", text: "Evidence registered and read; biological assessment not performed"
        + (js.reason ? " (" + js.reason + ")" : "") + ". "
        + "Readers parse and validate each source and place every record on the assessed assembly. Usability describes the content and its "
        + "assembly compatibility only: it is not support for the annotation, and missing or unusable evidence is never zero support." }));
    } else {
      s.appendChild(el("div", { class: "banner", text: "Evidence registered; biological assessment not yet implemented. "
        + "Registration records file identity only (existence, size, SHA-256, declared metadata). Contents were not read, "
        + "so no source is described as verified or usable, and missing or unregistered evidence is never zero support." }));
    }
    const failed = Object.entries(ev.failed_sources || {});
    if (failed.length) s.appendChild(el("div", { class: "banner failed" }, "Source registration failed: ",
      el("span", { class: "mono", text: failed.map(([k, v]) => k + " (" + v + ")").join(", ") })));
    if ((rd.read_failed || []).length) s.appendChild(el("div", { class: "banner failed" }, "Source reading failed: ",
      el("span", { class: "mono", text: rd.read_failed.join(", ") })));
    const u = rd.usability || {};
    const rec = rd.records || {};
    const tiles = [
      textTile("Sources supplied", fmtInt(c.sources || 0), Object.entries(c.by_type || {}).map(([k, v]) => k + " " + v).join(", ")),
      textTile("Registered", fmtInt(c.registered || 0), "file identity observed"),
      textTile("Registration failed", fmtInt(c.registration_failed || 0)),
    ];
    if (rd.performed) {
      tiles.push(
        textTile("Reading attempted", fmtInt(rd.sources_read || 0), Object.entries(rd.readers || {}).map(([k, v]) => k + ": " + v).join(", ")),
        textTile("Read successfully", fmtInt((rd.sources_read || 0) - (rd.read_failed || []).length),
          (rd.read_failed || []).length ? fmtInt(rd.read_failed.length) + " failed (named above)" : "no reading failure"),
        textTile("Records read", fmtInt(rec.read || 0), fmtInt(rec.accepted || 0) + " accepted, " + fmtInt(rec.rejected || 0)
          + " rejected, " + fmtInt(rec.unresolved || 0) + " unresolved (none dropped)"),
        textTile("Usability of read sources", Object.entries(u).map(([k, v]) => k + " " + v).join(", ") || "–",
          "content and assembly compatibility only"),
        textTile("Assembly compatibility", Object.entries(rd.assembly_compatibility || {}).map(([k, v]) => k + " " + v).join(", ") || "–",
          rd.assembly_checked ? "coordinates within bounds never establish sequence identity" : "not checked: no FASTA"));
    }
    tiles.push(
      textTile("Duplicate content", fmtInt(c.duplicate_content || 0), "kept; never counted twice"),
      textTile("Missing interpretation-critical metadata", fmtInt(c.with_missing_critical || 0), "sources"));
    s.appendChild(el("div", { class: "grid" }, ...tiles));
    const E = DATA.evidence || {};
    s.appendChild(el("h3", { text: "Sources" }));
    const srcRows = (E.sources || []).map((r) => Object.assign({}, r, { limitations: [r.limitations_declared, r.limitations_derived].filter((x) => x).join(";") }));
    const cols = ["source_id", "type", "format", "level", "registration_status", "processing_state", "usability", "usability_reason",
      "records_read", "records_accepted", "records_rejected", "records_unresolved", "assembly_compatibility", "declared_checksum",
      "duplicate_of", "material_group", "strain", "derived_from", "missing_critical", "limitations"];
    s.appendChild(searchTable(cols, srcRows, {
      filters: ["type", "registration_status", "processing_state", "usability", "assembly_compatibility"], mono: ["source_id"], what: "sources",
      numeric: ["records_read", "records_accepted", "records_rejected", "records_unresolved"],
      render: { registration_status: (r) => pill(r.registration_status), usability: (r) => pill(r.usability) } }));
    if ((E.profiles || []).length) {
      s.appendChild(el("h3", { text: "Source content (descriptive)" }));
      s.appendChild(el("p", { class: "muted", text: "Properties of each evidence file over its valid records (evidence/source_profiles.tsv has every value): "
        + "counts, strands, motifs and read-count, overhang and intron-length quantiles. No threshold is applied; these are not measures of annotation support." }));
      const pcols = ["source_id", "observations", "distinct", "invalid", "dup_exact", "dup_conflicting", "regions", "strand_plus", "strand_minus",
        "strand_undefined", "non_canonical", "multimap_only", "unique_median", "unique_p90", "unique_max", "multi_max", "overhang_median",
        "overhang_max", "intron_min", "intron_max"];
      s.appendChild(table(pcols, E.profiles, { mono: ["source_id"], numeric: pcols.slice(1) }));
    }
    if (E.junction) junctionSupport(s, E.junction, js);
    if (E.relations) {
      s.appendChild(el("h3", { text: "Relation to this annotation" }));
      s.appendChild(el("p", { class: "muted", text: "Declared use of each source to build this annotation. Unknown is never shown as independent." }));
      s.appendChild(table(["source_id", "level", "relation", "relation_matched_by", "generation_independence", "annotation_identity_declared", "attachment"],
        E.relations, { mono: ["source_id"] }));
    }
    s.appendChild(el("h3", { text: "Checks by stage" }));
    s.appendChild(el("p", { class: "muted", text: "not_performed: the check exists but was not run (no reader for the format, or no FASTA); evidence/checks.tsv lists each check with its reason." }));
    s.appendChild(table(["stage", "result", "checks"], E.check_counts || [], { numeric: ["checks"] }));
    const impl = ev.registration_implementation || {};
    const readers = Object.entries(ev.reader_implementations || {}).map(([k, v]) => k + " " + (v.fingerprint || "").slice(0, 16)
      + " (" + ((v.registry || {}).status || "?") + ")").join(", ");
    s.appendChild(el("p", { class: "muted", text: "Evidence set " + (ev.evidence_set_id || "").slice(0, 16) + "; evidence definitions "
      + ((ev.policy || {}).definition_version || "?") + ", policy " + ((ev.policy || {}).policy_id || "").slice(0, 16)
      + "; registration implementation " + (impl.fingerprint || "").slice(0, 16) + " (" + ((impl.registry || {}).status || "?") + ")"
      + (readers ? "; readers " + readers : "") + "." }));
  });

  function junctionSupport(s, J, js) {
    const frac = (r) => r.status !== "ok" ? (r.status + (r.status_reason ? ": " + r.status_reason : ""))
      : (r.assessable === "0" || r.assessable === null) ? "0 assessable"
      : fmtInt(+r.supported_assessable) + " / " + fmtInt(+r.assessable) + " (" + (100 * (+r.supported_assessable_fraction)).toFixed(1) + "%)";
    const pol = js.policy || {};
    s.appendChild(el("h3", { text: "STAR junction support" }));
    s.appendChild(el("p", { class: "muted", text: "Exact coordinates and strand; headline: a qualifying observation in the supplied filtered STAR output, "
      + "at least " + pol.headline_min_unique_reads
      + " unique reads in one observation of one source (reads never summed; multimapping-only and undefined-strand observations are not support). "
      + "Fractions are supported / assessable: a feature is assessable only where the source's search scope, verified assembly identity and declared "
      + "detection limits allow its absence to be interpreted, decided before looking at observations; in pools, support must come from a source that can "
      + "itself assess the feature. Support from any usable assembly-verified source, and positives outside the assessable population, are counted separately. "
      + "Definition " + (js.definition_version || "?") + ", policy " + (js.policy_id || "?") + " (evidence/junction_support/policy.json)." }));
    const head = J.summary.filter((r) => r.scope === "all" && r.headline === "true");
    s.appendChild(table(["stratum", "population", "eligible_features", "supported / assessable", "supported_verified_source",
      "qualifying_non_assessing_only", "qualifying_outside_assessable", "identity_basis", "qualifiers"],
      head.map((r) => Object.assign({}, r, { "supported / assessable": frac(r) })),
      { mono: ["stratum"], numeric: ["eligible_features", "supported_verified_source", "qualifying_non_assessing_only",
        "qualifying_outside_assessable"] }));
    const pools = ["pooled_all", "pooled_all_excluding_flagged", "pooled_independent"];
    const sens = J.summary.filter((r) => r.scope === "all" && pools.includes(r.stratum)
      && (r.population === "transcript_intron" || r.population === "cds_splice_junction"));
    const variants = [...new Set(sens.map((r) => r.variant))];
    const sensRows = [];
    for (const st of pools) for (const pop of ["transcript_intron", "cds_splice_junction"]) {
      const row = { stratum: st, population: pop };
      for (const v of variants) { const r = sens.find((x) => x.stratum === st && x.population === pop && x.variant === v); row[v] = r ? frac(r) : "–"; }
      sensRows.push(row);
    }
    s.appendChild(el("h4", { text: "Sensitivity: thresholds, overhang, strict length limits, source exclusion" }));
    s.appendChild(table(["stratum", "population", ...variants], sensRows, { mono: ["stratum"] }));
    const tx = J.transcripts.filter((r) => pools.includes(r.stratum));
    if (tx.length) {
      s.appendChild(el("h4", { text: "Transcripts (junction chains, headline threshold)" }));
      s.appendChild(el("p", { class: "muted", text: "A model with any unassessable junction is incompletely assessable, never fully supported. "
        + "Single-exon models are not applicable; unresolved CDS gaps are a separate chain for CDS-only models." }));
      const trows = [];
      for (const st of pools) for (const chain of [...new Set(tx.map((r) => r.chain))]) {
        const rows = tx.filter((r) => r.stratum === st && r.chain === chain);
        if (!rows.length) continue;
        const row = { stratum: st, chain: chain };
        if (rows[0].status !== "ok") { row.fully_supported = rows[0].status + ": " + (rows[0].status_reason || ""); trows.push(row); continue; }
        for (const r of rows) row[r.class] = fmtInt(+r.transcripts) + (r.class === "not_applicable" ? "" : " / " + fmtInt(+r.denominator));
        trows.push(row);
      }
      s.appendChild(table(["stratum", "chain", "fully_supported", "partially_supported", "no_qualifying_support", "incompletely_assessable",
        "not_applicable"], trows, { mono: ["stratum"] }));
    }
    const reasons = J.distributions.filter((r) => r.stratum === "pooled_all" && r.variable === "assessability" && r.value !== "assessable"
      && (r.population === "transcript_intron" || r.population === "unresolved_cds_gap"));
    if (reasons.length) {
      s.appendChild(el("h4", { text: "Not assessable in pooled_all: reasons" }));
      s.appendChild(table(["population", "value", "count", "denominator"], reasons, { mono: ["value"], numeric: ["count", "denominator"] }));
    }
    const un = J.distributions.filter((r) => r.population === "observed_junction");
    if (un.length) {
      s.appendChild(el("h4", { text: "Observed junctions by coordinate match (novel coordinates: candidates for investigation)" }));
      s.appendChild(el("p", { class: "muted", text: "Opposite-strand and undefined-strand coordinate matches are recorded separately: never "
        + "contradictions, never exact annotated matches. location_class applies to novel coordinates only." }));
      s.appendChild(table(["variable", "value", "count", "denominator"], un, { mono: ["value"], numeric: ["count", "denominator"] }));
    }
    const ineligible = J.sources.filter((r) => r.eligible !== "true");
    if (ineligible.length) s.appendChild(el("p", { class: "muted", text: "Sources not used: " + ineligible.map((r) => r.source_id + " (" + r.eligibility_reason + ")").join(", ") + "." }));
    const impl = js.implementation || {};
    s.appendChild(el("p", { class: "muted", text: "Junction support implementation " + (impl.fingerprint || "").slice(0, 16) + " ("
      + ((impl.registry || {}).status || "?") + "); every table: evidence/junction_support/." }));
  }

  section("methods", "11. Methods, definitions and provenance", "Every definition used, the parameters, the implementation identity of each module and of this report.", (s) => {
    s.appendChild(el("h3", { text: "Parameters" }));
    const params = Object.entries(DATA.manifest.parameters || {}).map(([k, v]) => ({ parameter: k, value: typeof v === "string" ? v : JSON.stringify(v) }));
    s.appendChild(table(["parameter", "value"], params, { mono: ["value"] }));
    s.appendChild(el("h3", { text: "Metric definitions (" + DATA.manifest.definition_version + ")" }));
    s.appendChild(searchTable(["metric_id", "module", "name", "unit", "kind", "population", "definition", "applicability", "definition_status"],
      DATA.definition_list, { filters: ["module", "definition_status"], nowrap: ["metric_id"], limit: 100, what: "definitions" }));
    s.appendChild(el("h3", { text: "Conventions" }));
    s.appendChild(table(["topic", "convention"], Object.entries(DATA.conventions).map(([k, v]) => ({ topic: k, convention: typeof v === "string" ? v : JSON.stringify(v) }))));
    s.appendChild(el("h3", { text: "Implementation identity (scheme 3: static import closure + data files)" }));
    s.appendChild(table(["module", "scheme", "fingerprint", "registry", "files"], Object.entries(MODULES).map(([k, r]) => ({
      module: k, scheme: r.implementation.scheme, fingerprint: r.implementation.fingerprint, registry: r.registry.status,
      files: Object.keys(r.implementation_files || {}).length })), { mono: ["fingerprint"], numeric: ["files"] }));
    const ri = DATA.run_info;
    s.appendChild(el("h3", { text: "Run (volatile; not part of any identity)" }));
    s.appendChild(table(["item", "value"], ri ? [
      { item: "started", value: ri.started }, { item: "runtime_seconds", value: String(ri.runtime_seconds) },
      { item: "step_seconds", value: JSON.stringify(ri.step_seconds) },
      { item: "peak_memory_bytes", value: JSON.stringify(ri.peak_memory) }] : [], { mono: ["value"] }));
    s.appendChild(el("h3", { text: "Bundle files" }));
    s.appendChild(searchTable(["file", "bytes", "sha256"], Object.entries(DATA.manifest.outputs || {}).map(([f, r]) => ({ file: f, bytes: r.bytes, sha256: r.sha256 })),
      { mono: ["file", "sha256"], numeric: ["bytes"], what: "files" }));
  });

  // -- page ------------------------------------------------------------------
  function render() {
    const main = document.getElementById("main");
    main.textContent = "";
    for (const sec of SECTIONS) {
      const node = el("section", { class: "report", id: sec.id }, el("h2", { text: sec.title }), el("p", { class: "lead", text: sec.lead }));
      try { sec.build(node); } catch (err) {
        node.appendChild(el("div", { class: "banner failed", text: "This section could not be drawn: " + err.message }));
      }
      main.appendChild(node);
    }
  }
  const toc = document.getElementById("toc");
  for (const sec of SECTIONS) toc.appendChild(el("a", { href: "#" + sec.id, text: sec.title }));
  const scopeSel = document.getElementById("scope");
  for (const sc of DATA.scopes) scopeSel.appendChild(el("option", { value: sc, text: sc }));
  scopeSel.addEventListener("change", () => { SCOPE = scopeSel.value; render(); });
  const themeSel = document.getElementById("theme");
  themeSel.addEventListener("change", () => {
    if (themeSel.value) document.documentElement.setAttribute("data-theme", themeSel.value);
    else document.documentElement.removeAttribute("data-theme");
  });
  const ann = (DATA.manifest.inputs || {}).annotation;
  document.getElementById("subtitle").textContent = (ann ? ann.name : "") + " · bundle schema " + DATA.manifest.bundle_schema_version;
  document.getElementById("footer").textContent = "Generated from the result bundle only (manifest sha256 " + DATA.report.manifest_sha256.slice(0, 16)
    + "). Report implementation " + DATA.report.identity.fingerprint.slice(0, 16)
    + ". Regenerate with: annotation-qc report --results <bundle> --output report.html";
  render();
})();
