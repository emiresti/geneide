(() => {
  "use strict";

  const I18N = {
    en: {
      subtitle: "Pre-mRNA Splicing, Mutation & NMD Code Debugger",
      geneLabel: "Gene Model",
      resetWT: "Reset to WT",
      scanSNPs: "Scan Critical SNPs",
      statPrem: "Pre-mRNA",
      statMrna: "Mature mRNA",
      statProt: "Protein",
      statExons: "Exons",
      presetsTitle: "Clinical Disease Presets",
      oneClick: "1-Click",
      activeMutations: "Active Mutations",
      addMut: "Add",
      noMuts: "Wild-type reference (no active mutations).",
      nmdVerdictLabel: "EJC 50–55 nt NMD VERDICT",
      nmdZoneSensitive: ">55 nt: NMD Degraded",
      nmdZoneEscape: "<50 nt / Final Exon: Escape",
      molecularConsequence: "MOLECULAR CONSEQUENCE",
      canvasTitle: "Pre-mRNA Architecture & Splice-Arc Debugger",
      canvasHint: "Hover arcs or click exons/introns to inspect",
      legCanonical: "Canonical Splice",
      legCryptic: "Cryptic / Exon Skip",
      legDisrupted: "Disrupted / Retained",
      legBP: "Branch Point",
      legNmdZone: "50-nt NMD Boundary",
      seqEditorTitle: "Interactive Pre-mRNA Sequence Editor",
      seqEditorHint: "Click any nucleotide to introduce SNP, Deletion, or Insertion",
      selectBasePrompt: "Click a nucleotide below to edit...",
      tabProtDiff: "Proteome Git-Diff",
      tabPwm: "Splice-Site PWM Table",
      tabMrnaDiff: "Mature mRNA Diff",
      tabScanner: "Splice-Critical SNP Scanner",
      frameshiftDetected: "FRAMESHIFT",
      colIntron: "Intron",
      colEvent: "Event",
      colDonor: "5' Donor (bits)",
      colAcceptor: "3' Acceptor (bits)",
      colBP: "Branch Point (YURAY)",
      colDelta: "Δ Bases",
      colNotes: "Compiler Diagnostic",
      scannerIdle: "Click \"Scan Critical SNPs\" to run in-silico saturation mutagenesis across splice junctions & introns.",
      scanModeSplice: "Splice + Introns (Fast)",
      scanModeFull: "Full Gene (100%)",
      runScanBtn: "Run Scan",
      colVariant: "Variant",
      colRegion: "Region",
      colConsequence: "Consequence",
      colDeltaPwm: "|ΔPWM|",
      colNmd: "NMD",
      colProtein: "Protein",
      colAction: "Test",
      testBtn: "Load",
      scanning: "Scanning saturation mutagenesis...",
      nmdLabel: {
        NORMAL: "NORMAL — STABLE",
        NMD_TRIGGERED: "NMD TRIGGERED — DEGRADED",
        NMD_BORDERLINE: "NMD BORDERLINE (50–55 nt)",
        NMD_ESCAPE: "NMD ESCAPE — TRUNCATED",
        NONSTOP_DECAY: "NONSTOP DECAY RISK",
        NO_ORF: "NO VIABLE ORF",
      },
      del1: "Del 1bp",
      del2: "Del 2bp",
      insT: "+Ins T",
      ejcStopPrefix: "Stop → Last EJC:",
      nmdSensitiveTag: "NMD-Sensitive (>55 nt)",
      nmdEscapeTag: "50-nt EJC Escape Zone",
    },
    tr: {
      subtitle: "Pre-mRNA Kırpılma, Mutasyon ve NMD Kod Hata Ayıklayıcı",
      geneLabel: "Gen Modeli",
      resetWT: "WT'ye Sıfırla",
      scanSNPs: "Kritik SNP Tara",
      statPrem: "Pre-mRNA",
      statMrna: "Olgun mRNA",
      statProt: "Protein",
      statExons: "Ekzonlar",
      presetsTitle: "Klinik Hastalık Önayarları",
      oneClick: "Tek Tık",
      activeMutations: "Aktif Mutasyonlar",
      addMut: "Ekle",
      noMuts: "Yabanıl tip referans (aktif mutasyon yok).",
      nmdVerdictLabel: "EJC 50–55 nt NMD KARARI",
      nmdZoneSensitive: ">55 nt: NMD Yıkımı",
      nmdZoneEscape: "<50 nt / Son Ekzon: Kaçış",
      molecularConsequence: "MOLEKÜLER SONUÇ",
      canvasTitle: "Pre-mRNA Mimarisi & Kırpılma Yayı Hata Ayıklayıcı",
      canvasHint: "İncelemek için yayların üzerine gelin veya ekzonlara tıklayın",
      legCanonical: "Kanonik Kırpılma",
      legCryptic: "Kriptik / Ekzon Atlama",
      legDisrupted: "Bozulmuş / Tutulmuş",
      legBP: "Dallanma Noktası",
      legNmdZone: "50-nt NMD Sınırı",
      seqEditorTitle: "Etkileşimli Pre-mRNA Dizi Editörü",
      seqEditorHint: "SNP, Delesyon veya İnsersiyon eklemek için herhangi bir nükleotide tıklayın",
      selectBasePrompt: "Düzenlemek için aşağıdan bir nükleotide tıklayın...",
      tabProtDiff: "Proteom Git-Diff",
      tabPwm: "Kırpılma PWM Tablosu",
      tabMrnaDiff: "Olgun mRNA Diff",
      tabScanner: "Kritik SNP Tarayıcı",
      frameshiftDetected: "ÇERÇEVE KAYMASI",
      colIntron: "İntron",
      colEvent: "Olay",
      colDonor: "5' Donör (bit)",
      colAcceptor: "3' Akseptör (bit)",
      colBP: "Dallanma (YURAY)",
      colDelta: "Δ Baz",
      colNotes: "Derleyici Tanısı",
      scannerIdle: "Kırpılma kavşakları ve intronlarda in-silico doygunluk mutagenezi için \"Kritik SNP Tara\"ya tıklayın.",
      scanModeSplice: "Kırpılma + İntronlar (Hızlı)",
      scanModeFull: "Tüm Gen (%100)",
      runScanBtn: "Taramayı Başlat",
      colVariant: "Varyant",
      colRegion: "Bölge",
      colConsequence: "Sonuç",
      colDeltaPwm: "|ΔPWM|",
      colNmd: "NMD",
      colProtein: "Protein",
      colAction: "Dene",
      testBtn: "Yükle",
      scanning: "Doygunluk mutagenezi taranıyor...",
      nmdLabel: {
        NORMAL: "NORMAL — KARARLI",
        NMD_TRIGGERED: "NMD TETİKLENDİ — YIKIM",
        NMD_BORDERLINE: "NMD SINIRDA (50–55 nt)",
        NMD_ESCAPE: "NMD KAÇIŞI — KIRPILMIŞ",
        NONSTOP_DECAY: "NONSTOP YIKIM RİSKİ",
        NO_ORF: "GEÇERLİ ORF YOK",
      },
      del1: "1bp Sil",
      del2: "2bp Sil",
      insT: "+T Ekle",
      ejcStopPrefix: "Stop → Son EJC:",
      nmdSensitiveTag: "NMD Duyarlı (>55 nt)",
      nmdEscapeTag: "50-nt EJC Kaçış Bölgesi",
    },
  };

  const state = {
    lang: "en",
    genes: [],
    currentGeneId: "HBB",
    activePresetId: null,
    mutations: [],
    compileData: null,
    scanData: null,
    selectedPos1: null,
    canvasHitboxes: [],
  };

  const $ = (id) => document.getElementById(id);

  function t(key) {
    return I18N[state.lang][key] ?? I18N.en[key] ?? key;
  }

  function applyLanguage() {
    document.querySelectorAll("[data-i18n]").forEach((el) => {
      const k = el.getAttribute("data-i18n");
      if (k && I18N[state.lang][k]) {
        el.textContent = I18N[state.lang][k];
      }
    });
    $("langEN").classList.toggle("active", state.lang === "en");
    $("langTR").classList.toggle("active", state.lang === "tr");
    renderGeneSidebar();
    if (state.compileData) {
      renderCompilation();
    }
    if (state.scanData) {
      renderScanTable();
    }
  }

  function showError(msg) {
    const el = $("errorBanner");
    if (!msg) {
      el.classList.add("hidden");
      el.textContent = "";
      return;
    }
    el.textContent = msg;
    el.classList.remove("hidden");
  }

  async function apiGet(url) {
    const res = await fetch(url);
    const data = await res.json();
    if (!res.ok) throw new Error(data.error || `HTTP ${res.status}`);
    return data;
  }

  async function apiPost(url, payload) {
    const res = await fetch(url, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    const data = await res.json();
    if (!res.ok) throw new Error(data.error || `HTTP ${res.status}`);
    return data;
  }

  function getCurrentGene() {
    return state.genes.find((g) => g.id === state.currentGeneId) || state.genes[0];
  }

  function renderGeneSelect() {
    const sel = $("geneSelect");
    sel.innerHTML = "";
    state.genes.forEach((g) => {
      const opt = document.createElement("option");
      opt.value = g.id;
      opt.textContent = `${g.symbol} — ${state.lang === "tr" ? g.name_tr : g.name}`;
      if (g.id === state.currentGeneId) opt.selected = true;
      sel.appendChild(opt);
    });
  }

  function renderGeneSidebar() {
    const gene = getCurrentGene();
    if (!gene) return;
    renderGeneSelect();
    $("geneHeaderTitle").textContent = `${gene.symbol} · ${state.lang === "tr" ? gene.name_tr : gene.name}`;
    $("geneChrChip").textContent = gene.chromosome;
    $("geneSummary").textContent = state.lang === "tr" ? gene.summary_tr : gene.summary;

    const list = $("presetList");
    list.innerHTML = "";
    gene.presets.forEach((p) => {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "preset-card" + (state.activePresetId === p.id ? " active" : "");
      const title = state.lang === "tr" ? p.name_tr : p.name;
      const desc = state.lang === "tr" ? p.description_tr : p.description;
      const catColor =
        p.category === "therapy"
          ? "chip-emerald"
          : p.category === "missense"
          ? "chip-teal"
          : p.category === "nmd"
          ? "chip-red"
          : "chip-amber";
      btn.innerHTML = `
        <div class="preset-top">
          <span class="preset-name">${escapeHtml(title)}</span>
          <span class="chip ${catColor}">${escapeHtml(p.category)}</span>
        </div>
        <span class="preset-hgvs">${escapeHtml(p.hgvs)}</span>
        <div class="preset-desc">${escapeHtml(desc)}</div>
      `;
      btn.addEventListener("click", () => {
        state.activePresetId = p.id;
        state.mutations = p.mutations.map((m) => ({ ...m }));
        state.selectedPos1 = p.mutations[0]?.pos ?? null;
        runCompile();
      });
      list.appendChild(btn);
    });
  }

  function renderMutationQueue() {
    const box = $("mutationQueue");
    const locs = state.compileData?.mutant?.mutation_locations || [];
    $("mutCountChip").textContent = String(state.mutations.length);
    box.innerHTML = "";

    if (!state.mutations.length) {
      const empty = document.createElement("div");
      empty.className = "queue-empty";
      empty.textContent = t("noMuts");
      box.appendChild(empty);
      return;
    }

    state.mutations.forEach((m, idx) => {
      const loc = locs[idx];
      const label = loc ? loc.label : `${m.pos}${m.ref}>${m.alt}`;
      const region = loc ? loc.region : "";
      const row = document.createElement("div");
      row.className = "mut-item";
      row.innerHTML = `
        <div>
          <strong>${escapeHtml(label)}</strong>
          <span class="mut-region">${escapeHtml(region)}</span>
        </div>
        <button type="button" class="mut-remove" title="Remove">&times;</button>
      `;
      row.querySelector(".mut-remove").addEventListener("click", () => {
        state.mutations.splice(idx, 1);
        state.activePresetId = null;
        runCompile();
      });
      box.appendChild(row);
    });
  }

  async function runCompile() {
    showError("");
    try {
      const data = await apiPost("/api/compile", {
        gene: state.currentGeneId,
        mutations: state.mutations,
      });
      state.compileData = data;
      renderGeneSidebar();
      renderMutationQueue();
      renderCompilation();
    } catch (err) {
      showError(err.message);
    }
  }

  function renderCompilation() {
    const { wt, mutant, diff } = state.compileData;

    $("statPremLen").textContent = `${mutant.prem_length} nt`;
    $("statMrnaLen").textContent = `${mutant.mature_mrna_length} nt`;
    $("statProtLen").textContent = `${mutant.protein_length} aa`;
    $("statExonCount").textContent = `${mutant.included_exons.length}/${mutant.exons.length}`;

    // NMD Verdict Card
    const nmd = mutant.nmd;
    const nmdCard = $("nmdCard");
    const nmdBadge = $("nmdBadge");
    nmdCard.className = "verdict-card";
    nmdBadge.className = "nmd-badge";
    if (nmd.status === "NMD_TRIGGERED" || nmd.status === "NMD_BORDERLINE") {
      nmdCard.classList.add("status-nmd");
      nmdBadge.classList.add("badge-nmd");
    } else if (nmd.status === "NMD_ESCAPE" || nmd.status === "NONSTOP_DECAY") {
      nmdCard.classList.add("status-escape");
      nmdBadge.classList.add("badge-escape");
    } else {
      nmdCard.classList.add("status-normal");
      nmdBadge.classList.add("badge-normal");
    }
    nmdBadge.textContent = (I18N[state.lang].nmdLabel[nmd.status]) || nmd.status;
    $("nmdExplanation").textContent = nmd.explanation;

    const dEjc = nmd.distance_to_last_ejc;
    $("ejcDistanceLabel").textContent =
      dEjc === null || dEjc === undefined
        ? `${t("ejcStopPrefix")} N/A`
        : `${t("ejcStopPrefix")} ${dEjc > 0 ? "+" : ""}${dEjc} nt`;

    // Position the EJC gauge pin: >55 nt -> left red zone (0..52%), 50..55 -> amber (52..60%), <50 -> right emerald (60..100%)
    let pinPct = 88;
    if (dEjc !== null && dEjc !== undefined) {
      if (dEjc > 55) {
        const clamped = Math.min(220, dEjc);
        pinPct = Math.max(6, 50 - ((clamped - 55) / 165) * 44);
      } else if (dEjc >= 50) {
        pinPct = 52 + ((55 - dEjc) / 5) * 8;
      } else {
        const clamped = Math.max(-150, dEjc);
        pinPct = 62 + ((50 - clamped) / 200) * 34;
      }
    }
    $("ejcPin").style.left = `${Math.max(4, Math.min(96, pinPct))}%`;

    // Consequence Card
    $("consequenceTitle").textContent = diff.consequence;
    $("proteinHgvs").textContent = diff.protein_hgvs;
    $("consequenceSummary").textContent = diff.summary;
    const sevBadge = $("severityBadge");
    sevBadge.textContent = diff.severity;
    sevBadge.className = "severity-badge " + (
      diff.severity === "CRITICAL" ? "badge-nmd" :
      diff.severity === "HIGH" || diff.severity === "MODERATE" ? "badge-escape" :
      "badge-normal"
    );

    const tags = $("exonUsageTags");
    tags.innerHTML = "";
    if (diff.exon_usage_changes.length) {
      diff.exon_usage_changes.forEach((txt) => {
        const sp = document.createElement("span");
        sp.className = "chip chip-amber";
        sp.textContent = txt;
        tags.appendChild(sp);
      });
    } else {
      const sp = document.createElement("span");
      sp.className = "chip chip-teal";
      sp.textContent = state.lang === "tr" ? "Kanonik Ekzon Kullanımı" : "Canonical Exon Usage";
      tags.appendChild(sp);
    }

    // Proteome Git-Diff
    $("protDiffMeta").textContent =
      `WT: ${diff.wt_protein_length} aa  →  Mutant: ${diff.mut_protein_length} aa  (Δ ${diff.delta_aa >= 0 ? "+" : ""}${diff.delta_aa} aa)`;
    $("frameshiftPill").classList.toggle("hidden", !diff.is_frameshift);
    renderTokenDiff(diff.protein_tokens);
    renderColorDiff($("proteinUnifiedDiff"), diff.protein_unified_diff);

    // Mature mRNA Diff
    $("mrnaMeta").textContent =
      `WT mRNA: ${wt.mature_mrna_length} nt  →  Mutant mRNA: ${mutant.mature_mrna_length} nt  |  Exon-Exon Junctions: [${mutant.junction_positions_mrna.join(", ")}]`;
    renderColorDiff($("mrnaUnifiedDiff"), diff.mrna_unified_diff);

    // PWM Table
    renderPwmTable(mutant.splice_events);

    // Nucleotide Sequence Grid & Canvas 2D
    renderSequenceGrid();
    drawSpliceCanvas();
  }

  function renderTokenDiff(tokens) {
    const el = $("proteinTokenDiff");
    el.innerHTML = "";
    tokens.forEach((tok) => {
      if (tok.op === "equal") {
        const s = document.createElement("span");
        s.className = "tok-eq";
        s.textContent = tok.wt_seq;
        el.appendChild(s);
      } else {
        if (tok.wt_seq) {
          const d = document.createElement("span");
          d.className = "tok-del";
          d.textContent = tok.wt_seq;
          el.appendChild(d);
        }
        if (tok.mut_seq) {
          const ins = document.createElement("span");
          ins.className = "tok-ins";
          ins.textContent = tok.mut_seq;
          el.appendChild(ins);
        }
      }
    });
  }

  function renderColorDiff(preEl, diffText) {
    preEl.innerHTML = "";
    diffText.split("\n").forEach((line) => {
      const span = document.createElement("span");
      if (line.startsWith("+++") || line.startsWith("---") || line.startsWith("@@")) {
        span.className = "diff-line-hdr";
      } else if (line.startsWith("+")) {
        span.className = "diff-line-add";
      } else if (line.startsWith("-")) {
        span.className = "diff-line-del";
      } else {
        span.className = "diff-line-ctx";
      }
      span.textContent = line;
      preEl.appendChild(span);
    });
  }

  function renderPwmTable(events) {
    const tbody = $("pwmTableBody");
    tbody.innerHTML = "";
    events.forEach((ev) => {
      const tr = document.createElement("tr");
      const kindChip =
        ev.kind === "canonical"
          ? "chip-teal"
          : ev.kind === "intron_retention"
          ? "chip-red"
          : "chip-amber";
      const bp = ev.branch_point
        ? `${ev.branch_point.motif} (${ev.branch_point.score.toFixed(1)}b, -${ev.branch_point.distance_to_acceptor}nt)`
        : "—";
      const dDelta = ev.donor_delta !== 0 ? ` (${ev.donor_delta > 0 ? "+" : ""}${ev.donor_delta.toFixed(1)})` : "";
      const aDelta = ev.acceptor_delta !== 0 ? ` (${ev.acceptor_delta > 0 ? "+" : ""}${ev.acceptor_delta.toFixed(1)})` : "";
      tr.innerHTML = `
        <td><strong>IVS${ev.intron_index}</strong></td>
        <td><span class="chip ${kindChip}">${escapeHtml(ev.kind)}</span></td>
        <td>${ev.donor_score.toFixed(2)}${escapeHtml(dDelta)}</td>
        <td>${ev.acceptor_score.toFixed(2)}${escapeHtml(aDelta)}</td>
        <td>${escapeHtml(bp)}</td>
        <td>${ev.delta_bases > 0 ? "+" : ""}${ev.delta_bases} nt</td>
        <td style="font-family:var(--font-sans);color:var(--text-muted);">${escapeHtml(ev.note)}</td>
      `;
      tbody.appendChild(tr);
    });
  }

  function renderSequenceGrid() {
    const gene = getCurrentGene();
    const grid = $("sequenceGrid");
    if (!gene || !state.compileData) return;

    const seq = gene.sequence;
    const isExon = new Uint8Array(seq.length);
    const isSplice = new Uint8Array(seq.length);
    gene.exons.forEach((ex, idx) => {
      for (let i = ex.start; i < ex.end; i++) isExon[i] = 1;
      if (idx < gene.exons.length - 1) {
        isSplice[ex.end] = 1;
        isSplice[ex.end + 1] = 1;
      }
      if (idx > 0) {
        isSplice[ex.start - 2] = 1;
        isSplice[ex.start - 1] = 1;
      }
    });

    const mutSet = new Set();
    state.mutations.forEach((m) => {
      const len = Math.max(1, (m.ref || "").length);
      for (let k = 0; k < len; k++) mutSet.add(m.pos + k);
    });

    const frag = document.createDocumentFragment();
    for (let i = 0; i < seq.length; i++) {
      if (i % 60 === 0) {
        const coord = document.createElement("span");
        coord.className = "seq-coord";
        coord.textContent = String(i + 1);
        frag.appendChild(coord);
      }
      const pos1 = i + 1;
      const base = seq[i];
      const cell = document.createElement("span");
      cell.className =
        `nt nt-${base} ` +
        (isExon[i] ? "nt-exon" : "nt-intron") +
        (isSplice[i] ? " nt-splice" : "") +
        (mutSet.has(pos1) ? " nt-mutated" : "") +
        (state.selectedPos1 === pos1 ? " nt-selected" : "");
      cell.textContent = base;
      cell.dataset.pos = String(pos1);
      cell.title = `Pos ${pos1} (${base})`;
      cell.addEventListener("click", () => selectNucleotide(pos1));
      frag.appendChild(cell);
    }

    grid.innerHTML = "";
    grid.appendChild(frag);
    renderBaseInspector();
  }

  function selectNucleotide(pos1) {
    state.selectedPos1 = pos1;
    renderSequenceGrid();
  }

  function renderBaseInspector() {
    const box = $("baseInspector");
    const gene = getCurrentGene();
    if (!gene || !state.selectedPos1) {
      box.innerHTML = `<span class="inspector-empty">${escapeHtml(t("selectBasePrompt"))}</span>`;
      return;
    }
    const pos1 = state.selectedPos1;
    const ref = gene.sequence[pos1 - 1];
    const ref2 = gene.sequence.slice(pos1 - 1, pos1 + 1);
    box.innerHTML = `<span class="inspector-pos">@${pos1} (${ref})</span>`;

    ["A", "C", "G", "T"].forEach((alt) => {
      if (alt === ref) return;
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "base-action-btn";
      btn.textContent = `${ref}>${alt}`;
      btn.addEventListener("click", () => addOrReplaceMutation({ pos: pos1, ref, alt }));
      box.appendChild(btn);
    });

    const del1 = document.createElement("button");
    del1.type = "button";
    del1.className = "base-action-btn danger";
    del1.textContent = t("del1");
    del1.addEventListener("click", () => addOrReplaceMutation({ pos: pos1, ref, alt: "" }));
    box.appendChild(del1);

    if (ref2.length === 2) {
      const del2 = document.createElement("button");
      del2.type = "button";
      del2.className = "base-action-btn danger";
      del2.textContent = `${t("del2")} (${ref2})`;
      del2.addEventListener("click", () => addOrReplaceMutation({ pos: pos1, ref: ref2, alt: "" }));
      box.appendChild(del2);
    }

    const insBtn = document.createElement("button");
    insBtn.type = "button";
    insBtn.className = "base-action-btn";
    insBtn.textContent = t("insT");
    insBtn.addEventListener("click", () => addOrReplaceMutation({ pos: pos1, ref: "", alt: "T" }));
    box.appendChild(insBtn);
  }

  function addOrReplaceMutation(newMut) {
    // Replace any existing mutation overlapping the same pos
    state.mutations = state.mutations.filter((m) => m.pos !== newMut.pos);
    state.mutations.push(newMut);
    state.activePresetId = null;
    runCompile();
  }

  /* ==================== Canvas 2D Pre-mRNA Splice-Arc Debugger ==================== */
  function drawSpliceCanvas() {
    const canvas = $("spliceCanvas");
    if (!canvas || !state.compileData) return;

    const dpr = window.devicePixelRatio || 1;
    const rect = canvas.getBoundingClientRect();
    const width = Math.max(560, rect.width || 800);
    const height = 270;
    canvas.width = Math.round(width * dpr);
    canvas.height = Math.round(height * dpr);

    const ctx = canvas.getContext("2d");
    ctx.scale(dpr, dpr);
    ctx.clearRect(0, 0, width, height);

    const { mutant } = state.compileData;
    const totalLen = Math.max(1, mutant.prem_length);
    const padX = 36;
    const trackW = width - padX * 2;
    const trackY = 152;
    const exonH = 34;

    const xOf = (pos0) => padX + (pos0 / totalLen) * trackW;
    state.canvasHitboxes = [];

    // 1) Shade 50-nt NMD-Sensitive Zone vs EJC Escape Zone on pre-mRNA
    const nmd = mutant.nmd;
    if (nmd.nmd_boundary_55_prem !== null && nmd.last_ejc_prem !== null) {
      const xStart = xOf(mutant.orf_start_prem ?? 0);
      const x55 = xOf(nmd.nmd_boundary_55_prem);
      const x50 = xOf(nmd.nmd_boundary_50_prem ?? nmd.nmd_boundary_55_prem);
      const xEnd = xOf(totalLen);

      // NMD-Sensitive zone (>55 nt upstream of final EJC)
      ctx.fillStyle = "rgba(244, 63, 94, 0.065)";
      ctx.fillRect(xStart, 24, Math.max(0, x55 - xStart), 192);

      // Escape zone (<50 nt upstream of final EJC + terminal exon)
      ctx.fillStyle = "rgba(16, 185, 129, 0.055)";
      ctx.fillRect(x50, 24, Math.max(0, xEnd - x50), 192);

      // Dashed vertical 50-nt EJC NMD boundary line
      ctx.save();
      ctx.setLineDash([4, 4]);
      ctx.strokeStyle = "rgba(244, 63, 94, 0.65)";
      ctx.lineWidth = 1.3;
      ctx.beginPath();
      ctx.moveTo(x50, 24);
      ctx.lineTo(x50, 218);
      ctx.stroke();
      ctx.restore();

      ctx.font = "600 10.5px JetBrains Mono, monospace";
      ctx.fillStyle = "rgba(251, 113, 133, 0.85)";
      ctx.fillText(t("nmdSensitiveTag"), xStart + 6, 38);
      ctx.fillStyle = "rgba(52, 211, 153, 0.85)";
      const escLabel = t("nmdEscapeTag");
      const escW = ctx.measureText(escLabel).width;
      ctx.fillText(escLabel, Math.min(xEnd - escW - 4, x50 + 6), 38);
    }

    // 2) Pre-mRNA intron backbone line
    ctx.strokeStyle = "#334155";
    ctx.lineWidth = 3;
    ctx.beginPath();
    ctx.moveTo(xOf(0), trackY);
    ctx.lineTo(xOf(totalLen), trackY);
    ctx.stroke();

    // 3) Highlight retained introns directly on backbone
    const retainedSet = new Set(mutant.retained_introns);
    const skippedSet = new Set(mutant.skipped_exons);

    mutant.splice_events.forEach((ev) => {
      if (ev.kind === "intron_retention") {
        const x1 = xOf(ev.canonical_donor_pos);
        const x2 = xOf(ev.canonical_acceptor_pos);
        ctx.fillStyle = "rgba(244, 63, 94, 0.28)";
        ctx.strokeStyle = "#f43f5e";
        ctx.lineWidth = 1.5;
        ctx.fillRect(x1, trackY - 12, x2 - x1, 24);
        ctx.strokeRect(x1, trackY - 12, x2 - x1, 24);
        ctx.fillStyle = "#fda4af";
        ctx.font = "700 10px JetBrains Mono, monospace";
        ctx.textAlign = "center";
        ctx.fillText(`RETAINED IVS${ev.intron_index}`, (x1 + x2) / 2, trackY + 3);
        ctx.textAlign = "left";
      }
    });

    // 4) Draw Exon blocks
    mutant.exons.forEach((ex) => {
      const x1 = xOf(ex.start);
      const x2 = xOf(ex.end);
      const w = Math.max(8, x2 - x1);
      const y1 = trackY - exonH / 2;
      const isSkipped = skippedSet.has(ex.index);

      ctx.save();
      if (isSkipped) {
        ctx.fillStyle = "rgba(245, 158, 11, 0.10)";
        ctx.strokeStyle = "rgba(245, 158, 11, 0.7)";
        ctx.setLineDash([4, 3]);
      } else {
        const grad = ctx.createLinearGradient(x1, y1, x1, y1 + exonH);
        grad.addColorStop(0, "#155e75");
        grad.addColorStop(1, "#0f3f52");
        ctx.fillStyle = grad;
        ctx.strokeStyle = "#14b8a6";
      }
      ctx.lineWidth = 1.6;
      roundRect(ctx, x1, y1, w, exonH, 5);
      ctx.fill();
      ctx.stroke();
      ctx.restore();

      // Exon label
      ctx.fillStyle = isSkipped ? "#fbbf24" : "#f1f5f9";
      ctx.font = "700 11px JetBrains Mono, monospace";
      ctx.textAlign = "center";
      ctx.fillText(isSkipped ? `E${ex.index} (SKIP)` : `Exon ${ex.index}`, (x1 + x2) / 2, trackY + 4);
      ctx.font = "500 9.5px JetBrains Mono, monospace";
      ctx.fillStyle = "#94a3b8";
      ctx.fillText(`${ex.length} nt`, (x1 + x2) / 2, trackY + exonH / 2 + 13);
      ctx.textAlign = "left";

      state.canvasHitboxes.push({
        x1, y1, x2, y2: y1 + exonH,
        pos1: ex.start + 1,
        tooltip: `${ex.name} [${ex.start_1based}..${ex.end_1based}] (${ex.length} nt)${isSkipped ? " — SKIPPED" : ""}`,
      });
    });

    // 5) Draw Splice Arcs + Branch Point pins + Disrupted markers
    mutant.splice_events.forEach((ev) => {
      const xd = xOf(ev.donor_pos);
      const xa = xOf(ev.acceptor_pos);
      const midX = (xd + xa) / 2;

      // Branch point pin
      if (ev.branch_point) {
        const xbp = xOf(ev.branch_point.branch_a_pos);
        ctx.fillStyle = "#a78bfa";
        ctx.beginPath();
        ctx.moveTo(xbp, trackY - 7);
        ctx.lineTo(xbp + 5, trackY);
        ctx.lineTo(xbp, trackY + 7);
        ctx.lineTo(xbp - 5, trackY);
        ctx.closePath();
        ctx.fill();
        state.canvasHitboxes.push({
          x1: xbp - 7, y1: trackY - 10, x2: xbp + 7, y2: trackY + 10,
          pos1: ev.branch_point.branch_a_pos_1based,
          tooltip: `Branch Point (IVS${ev.intron_index}): ${ev.branch_point.motif} | PWM ${ev.branch_point.score.toFixed(2)} bits (-${ev.branch_point.distance_to_acceptor} nt to 3'SS)`,
        });
      }

      if (ev.kind === "intron_retention") {
        drawDisruptedMark(ctx, xOf(ev.canonical_donor_pos), trackY - 22, `IVS${ev.intron_index} ✕`);
        return;
      }

      const isCanonical = ev.kind === "canonical";
      const isSkip = ev.kind === "exon_skip";
      const arcPeakY = isSkip ? trackY - 96 : isCanonical ? trackY - 64 : trackY - 82;

      ctx.save();
      ctx.strokeStyle = isCanonical ? "#14b8a6" : "#f59e0b";
      ctx.lineWidth = isCanonical ? 2.2 : 2.8;
      if (!isCanonical) ctx.setLineDash([6, 4]);
      ctx.beginPath();
      ctx.moveTo(xd, trackY - exonH / 2);
      ctx.quadraticCurveTo(midX, arcPeakY, xa, trackY - exonH / 2);
      ctx.stroke();
      ctx.restore();

      // Arc score badge at apex
      const labelY = (trackY - exonH / 2 + arcPeakY) / 2 + 2;
      const badgeText = isCanonical
        ? `IVS${ev.intron_index} (${ev.donor_score.toFixed(1)} / ${ev.acceptor_score.toFixed(1)}b)`
        : isSkip
        ? `SKIP E${ev.skipped_exons.join("+")} (${ev.delta_bases} nt)`
        : `${ev.kind === "cryptic_donor" ? "CRYPTIC 5'SS" : "CRYPTIC 3'SS"} (${ev.delta_bases > 0 ? "+" : ""}${ev.delta_bases}nt)`;

      ctx.font = "700 10px JetBrains Mono, monospace";
      const tw = ctx.measureText(badgeText).width;
      ctx.fillStyle = "rgba(10, 16, 27, 0.92)";
      ctx.strokeStyle = isCanonical ? "rgba(20, 184, 166, 0.55)" : "rgba(245, 158, 11, 0.75)";
      ctx.lineWidth = 1;
      roundRect(ctx, midX - tw / 2 - 6, labelY - 11, tw + 12, 16, 4);
      ctx.fill();
      ctx.stroke();

      ctx.fillStyle = isCanonical ? "#5eead4" : "#fcd34d";
      ctx.textAlign = "center";
      ctx.fillText(badgeText, midX, labelY);
      ctx.textAlign = "left";

      state.canvasHitboxes.push({
        x1: midX - tw / 2 - 8, y1: labelY - 14, x2: midX + tw / 2 + 8, y2: labelY + 8,
        pos1: ev.donor_pos_1based,
        tooltip: `${ev.kind.toUpperCase()} | 5'SS: ${ev.donor_score.toFixed(2)}b | 3'SS: ${ev.acceptor_score.toFixed(2)}b | ${ev.note}`,
      });

      // Mark disrupted canonical donor or acceptor if shifted
      if (!ev.donor_intact) {
        drawDisruptedMark(ctx, xOf(ev.canonical_donor_pos), trackY + 25, "5'SS ✕");
      }
      if (!ev.acceptor_intact) {
        drawDisruptedMark(ctx, xOf(ev.canonical_acceptor_pos), trackY + 25, "3'SS ✕");
      }
    });

    // 6) Active Mutations pins along track
    mutant.mutation_locations.forEach((loc) => {
      const xm = xOf(loc.mut_pos0);
      ctx.fillStyle = "#f59e0b";
      ctx.beginPath();
      ctx.arc(xm, trackY, 5, 0, Math.PI * 2);
      ctx.fill();
      ctx.strokeStyle = "#080c14";
      ctx.lineWidth = 1.5;
      ctx.stroke();

      ctx.font = "700 10px JetBrains Mono, monospace";
      ctx.fillStyle = "#fde68a";
      ctx.textAlign = "center";
      ctx.fillText(loc.label, xm, trackY + 40);
      ctx.textAlign = "left";
    });

    // 7) Stop Codon / PTC flag marker
    if (nmd.stop_codon_prem !== null && nmd.stop_codon_prem !== undefined) {
      const xs = xOf(nmd.stop_codon_prem);
      const isPtc = nmd.is_ptc;
      const col = nmd.triggers_nmd ? "#f43f5e" : isPtc ? "#f59e0b" : "#10b981";
      ctx.strokeStyle = col;
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.moveTo(xs, trackY - exonH / 2 - 2);
      ctx.lineTo(xs, 48);
      ctx.stroke();

      const stopTxt = `${isPtc ? "PTC" : "STOP"} ${nmd.stop_codon || ""}`;
      ctx.font = "700 10.5px JetBrains Mono, monospace";
      const sw = ctx.measureText(stopTxt).width;
      const bx = Math.min(width - padX - sw - 10, Math.max(padX, xs - sw / 2 - 5));
      ctx.fillStyle = col;
      roundRect(ctx, bx, 45, sw + 10, 17, 4);
      ctx.fill();
      ctx.fillStyle = "#04080f";
      ctx.fillText(stopTxt, bx + 5, 57);
    }

    // 8) Optional Mutational Sensitivity Heatmap strip (if scanData matches current gene)
    if (state.scanData && state.scanData.gene_id === state.currentGeneId) {
      const sens = state.scanData.sensitivity_by_pos || [];
      const barY = 232;
      const barH = 12;
      ctx.fillStyle = "#0b1322";
      ctx.fillRect(padX, barY, trackW, barH);
      for (let i = 0; i < sens.length; i++) {
        const v = sens[i];
        if (v <= 0.08) continue;
        const bx = xOf(i);
        const bw = Math.max(1.2, trackW / sens.length);
        ctx.fillStyle =
          v >= 0.9 ? "rgba(244, 63, 94, 0.9)" :
          v >= 0.6 ? "rgba(245, 158, 11, 0.85)" :
          "rgba(56, 189, 248, 0.55)";
        ctx.fillRect(bx, barY + (1 - v) * barH, bw, v * barH);
      }
      ctx.font = "600 9.5px JetBrains Mono, monospace";
      ctx.fillStyle = "#64748b";
      ctx.fillText("SNP Sensitivity Track (Scan)", padX, barY + 24);
    } else {
      // Scale ruler ticks
      ctx.font = "500 9.5px JetBrains Mono, monospace";
      ctx.fillStyle = "#475569";
      for (let p = 0; p <= totalLen; p += 100) {
        const xp = xOf(p);
        ctx.fillRect(xp, 224, 1, 6);
        ctx.fillText(`${p + 1} nt`, xp + 3, 236);
      }
    }
  }

  function drawDisruptedMark(ctx, x, y, text) {
    ctx.fillStyle = "rgba(244, 63, 94, 0.22)";
    ctx.strokeStyle = "#f43f5e";
    ctx.lineWidth = 1.2;
    ctx.font = "700 9.5px JetBrains Mono, monospace";
    const w = ctx.measureText(text).width + 8;
    roundRect(ctx, x - w / 2, y - 9, w, 15, 4);
    ctx.fill();
    ctx.stroke();
    ctx.fillStyle = "#fda4af";
    ctx.textAlign = "center";
    ctx.fillText(text, x, y + 2);
    ctx.textAlign = "left";
  }

  function roundRect(ctx, x, y, w, h, r) {
    const rad = Math.min(r, w / 2, h / 2);
    ctx.beginPath();
    ctx.moveTo(x + rad, y);
    ctx.arcTo(x + w, y, x + w, y + h, rad);
    ctx.arcTo(x + w, y + h, x, y + h, rad);
    ctx.arcTo(x, y + h, x, y, rad);
    ctx.arcTo(x, y, x + w, y, rad);
    ctx.closePath();
  }

  /* ==================== Splice-Critical SNP Scanner ==================== */
  async function runScanner() {
    const mode = $("scanModeSelect").value || "splice";
    $("scannerSummary").textContent = t("scanning");
    switchTab("tabScanner");
    try {
      const data = await apiPost("/api/scan", {
        gene: state.currentGeneId,
        mode,
        top: 30,
      });
      state.scanData = data;
      renderScanTable();
      drawSpliceCanvas();
    } catch (err) {
      showError(err.message);
    }
  }

  function renderScanTable() {
    const data = state.scanData;
    const tbody = $("scannerTableBody");
    tbody.innerHTML = "";
    if (!data || data.gene_id !== state.currentGeneId) {
      $("scannerSummary").textContent = t("scannerIdle");
      return;
    }
    $("scannerSummary").textContent =
      state.lang === "tr"
        ? `${data.variants_evaluated} SNP tarandı · ${data.splice_disrupting_count} kırpılma-bozucu · ${data.nmd_triggering_count} NMD-tetikleyici (en yüksek ${data.top_hits.length} varyant)`
        : `Evaluated ${data.variants_evaluated} SNPs · ${data.splice_disrupting_count} splice-altering · ${data.nmd_triggering_count} NMD-triggering (top ${data.top_hits.length})`;

    data.top_hits.forEach((hit) => {
      const tr = document.createElement("tr");
      const nmdClass =
        hit.nmd_status === "NMD_TRIGGERED"
          ? "chip-red"
          : hit.nmd_status === "NMD_ESCAPE"
          ? "chip-amber"
          : "chip-teal";
      tr.innerHTML = `
        <td><strong>${escapeHtml(hit.label)}</strong></td>
        <td>${escapeHtml(hit.region)}</td>
        <td><span class="chip ${hit.splicing_change ? "chip-amber" : "chip-red"}">${escapeHtml(hit.consequence)}</span></td>
        <td>${hit.max_pwm_delta.toFixed(2)}</td>
        <td><span class="chip ${nmdClass}">${escapeHtml(hit.nmd_status)}</span></td>
        <td>${escapeHtml(hit.protein_hgvs)}</td>
        <td><button type="button" class="btn btn-sm btn-secondary load-hit-btn">${escapeHtml(t("testBtn"))}</button></td>
      `;
      tr.querySelector(".load-hit-btn").addEventListener("click", () => {
        state.activePresetId = null;
        state.mutations = [{ pos: hit.pos, ref: hit.ref, alt: hit.alt }];
        state.selectedPos1 = hit.pos;
        runCompile();
        switchTab("tabProtDiff");
      });
      tbody.appendChild(tr);
    });
  }

  function switchTab(tabId) {
    document.querySelectorAll(".tab-btn").forEach((b) => {
      b.classList.toggle("active", b.dataset.tab === tabId);
    });
    document.querySelectorAll(".tab-pane").forEach((p) => {
      p.classList.toggle("active", p.id === tabId);
    });
  }

  function escapeHtml(str) {
    return String(str)
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  /* ==================== Event Wiring ==================== */
  function bindEvents() {
    $("geneSelect").addEventListener("change", (e) => {
      state.currentGeneId = e.target.value;
      state.activePresetId = null;
      state.mutations = [];
      state.selectedPos1 = null;
      state.scanData = null;
      renderScanTable();
      runCompile();
    });

    $("btnResetWT").addEventListener("click", () => {
      state.activePresetId = null;
      state.mutations = [];
      runCompile();
    });

    $("btnRunScan").addEventListener("click", runScanner);
    $("btnRunScanTab").addEventListener("click", runScanner);

    $("langEN").addEventListener("click", () => {
      state.lang = "en";
      applyLanguage();
    });
    $("langTR").addEventListener("click", () => {
      state.lang = "tr";
      applyLanguage();
    });

    document.querySelectorAll(".tab-btn").forEach((btn) => {
      btn.addEventListener("click", () => switchTab(btn.dataset.tab));
    });

    $("manualMutForm").addEventListener("submit", async (e) => {
      e.preventDefault();
      const raw = $("manualMutInput").value.trim();
      if (!raw) return;
      showError("");
      // Let backend parse & validate mutation strings directly by testing compile!
      const candidate = [...state.mutations, raw];
      try {
        const data = await apiPost("/api/compile", {
          gene: state.currentGeneId,
          mutations: candidate,
        });
        state.mutations = data.mutant.mutations.map((m) => ({
          pos: m.pos,
          ref: m.ref,
          alt: m.alt,
        }));
        state.activePresetId = null;
        state.compileData = data;
        $("manualMutInput").value = "";
        renderGeneSidebar();
        renderMutationQueue();
        renderCompilation();
      } catch (err) {
        showError(err.message);
      }
    });

    // Canvas hover tooltips & click-to-select base
    const canvas = $("spliceCanvas");
    const tooltip = $("canvasTooltip");
    canvas.addEventListener("mousemove", (e) => {
      const rect = canvas.getBoundingClientRect();
      const mx = e.clientX - rect.left;
      const my = e.clientY - rect.top;
      const hit = state.canvasHitboxes.find(
        (h) => mx >= h.x1 && mx <= h.x2 && my >= h.y1 && my <= h.y2
      );
      if (hit) {
        tooltip.textContent = hit.tooltip;
        tooltip.style.left = `${Math.min(rect.width - 280, Math.max(8, mx + 12))}px`;
        tooltip.style.top = `${Math.max(8, my - 36)}px`;
        tooltip.classList.remove("hidden");
      } else {
        tooltip.classList.add("hidden");
      }
    });
    canvas.addEventListener("mouseleave", () => tooltip.classList.add("hidden"));
    canvas.addEventListener("click", (e) => {
      const rect = canvas.getBoundingClientRect();
      const mx = e.clientX - rect.left;
      const my = e.clientY - rect.top;
      const hit = state.canvasHitboxes.find(
        (h) => mx >= h.x1 && mx <= h.x2 && my >= h.y1 && my <= h.y2
      );
      if (hit && hit.pos1) {
        selectNucleotide(hit.pos1);
      }
    });

    window.addEventListener("resize", () => {
      if (state.compileData) drawSpliceCanvas();
    });
  }

  async function init() {
    bindEvents();
    try {
      const data = await apiGet("/api/genes");
      state.genes = data.genes || [];
      if (state.genes.length) {
        state.currentGeneId = state.genes[0].id;
        renderGeneSidebar();
        await runCompile();
      }
    } catch (err) {
      showError(err.message);
    }
  }

  init();
})();
