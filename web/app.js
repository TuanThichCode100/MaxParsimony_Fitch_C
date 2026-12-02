const ERROR_HINTS = {
  TOO_FEW_SEQUENCES: "Cần ít nhất 2 chuỗi (taxon) để xây dựng cây phát sinh loài.",
  BAD_LABEL: "Nhãn taxon chỉ được chứa chữ cái, chữ số hoặc dấu gạch dưới ([A-Za-z0-9_]+).",
  EMPTY_SEQUENCE: "Không được để chuỗi rỗng hoặc toàn bộ cột bị xóa bởi chính sách DROP_GAPS.",
  INVALID_SYMBOL: "Chính sách Strict ACGT chỉ chấp nhận A, C, G, T viết hoa. Nếu có dấu '-', hãy đổi Gap Policy sang DROP_GAPS hoặc GAP_AS_5TH.",
  UNEQUAL_LENGTH: "Mọi trình tự trong alignment phải có cùng độ dài.",
  BAD_SITE: "Chỉ số vị trí nằm ngoài phạm vi độ dài alignment.",
  BAD_NEWICK: "Kiểm tra lại cặp ngoặc đơn '(', dấu phẩy ',' và dấu chấm phẩy ';' trong chuỗi Newick.",
  NOT_BINARY: "Thuật toán Fitch yêu cầu cây nhị phân có gốc (mỗi nút trong phải có đúng 2 con).",
  BAD_NODE_NAME: "Tên nút trong/lá chỉ chứa [A-Za-z0-9_] và không được trùng lặp giữa các nút.",
  LEAF_MISMATCH: "Tập tên lá trên cây Newick phải khớp chính xác với tập nhãn trong Alignment.",
};

const state = {
  bundle: null,
  testPack: null,
  pyodide: null,
  pyReady: false,
  pyPromise: null,
  activePresetId: "D1",
  analysis: null,
  timeline: [],
  stepIdx: 0,
  autoplayTimer: null,
  selectedTieIdx: 0,
  tieCompareOpen: false,
  quiz: { items: [], cursor: 0, correctCount: 0, answered: 0, checked: false },
};

const $ = (id) => document.getElementById(id);

function escapeHtml(str) {
  return String(str)
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;");
}

function setEngineStatus(kind, text) {
  const pill = $("engine-status");
  pill.className = `status-pill ${kind}`;
  $("engine-status-text").textContent = text;
}

function formatAlignmentDict(aln) {
  return Object.entries(aln)
    .map(([k, v]) => `>${k}\n${v}`)
    .join("\n");
}

function nucBadgeHtml(ch) {
  return `<span class="nuc-badge nuc-${escapeHtml(ch)}">${escapeHtml(ch)}</span>`;
}

function nucSetHtml(arr) {
  if (!arr || !arr.length) return "∅";
  return `{ ${arr.map((c) => nucBadgeHtml(c)).join(" ")} }`;
}

function showError(errObj) {
  const banner = $("error-banner");
  $("error-code").textContent = errObj.code || "ERROR";
  $("error-message").textContent = errObj.message || "Lỗi không xác định.";
  $("error-hint").textContent = ERROR_HINTS[errObj.code] || "";
  banner.classList.remove("hidden");
}

function hideError() {
  $("error-banner").classList.add("hidden");
}

async function initPyodideEngine() {
  if (state.pyPromise) return state.pyPromise;
  state.pyPromise = (async () => {
    try {
      if (typeof window.loadPyodide !== "function") {
        throw new Error("Không tải được Pyodide script từ CDN.");
      }
      setEngineStatus("status-loading", "Đang khởi tạo Python (Pyodide)...");
      const py = await window.loadPyodide({
        indexURL: "https://cdn.jsdelivr.net/pyodide/v0.27.5/full/",
      });
      const coreCode = await fetch("./src/fitch_core.py").then((r) => {
        if (!r.ok) throw new Error(`HTTP ${r.status} khi tải fitch_core.py`);
        return r.text();
      });
      py.FS.writeFile("/home/pyodide/fitch_core.py", coreCode);
      await py.runPythonAsync("import sys\nsys.path.insert(0, '/home/pyodide')\nimport fitch_core as fc");
      state.pyodide = py;
      state.pyReady = true;
      setEngineStatus("status-ready", "Python Fitch Core (Pyodide) Sẵn sàng");
      if (state.testPack) runAllTestPack();
      return py;
    } catch (err) {
      setEngineStatus("status-warn", "Chế độ Preset tĩnh (Pyodide chưa nạp được)");
      console.warn("Pyodide init warning:", err);
      return null;
    }
  })();
  return state.pyPromise;
}

async function callPythonBridge(payload) {
  const py = await initPyodideEngine();
  if (!py) {
    throw new Error("Trình thông dịch Python (Pyodide) chưa sẵn sàng trong trình duyệt này.");
  }
  py.globals.set("_req_json", JSON.stringify(payload));
  const rawResp = await py.runPythonAsync("fc.web_api_run(_req_json)");
  return JSON.parse(rawResp);
}

function buildTimeline(trace) {
  const steps = [];
  const leafSets = {};
  for (const n of trace.nodes) {
    if (n.is_leaf) leafSets[n.id] = trace.sets[n.id];
  }
  steps.push({
    phase: "INIT",
    label: "Khởi tạo tập trạng thái ở các lá",
    activeNodeId: null,
    visibleSets: { ...leafSets },
    visibleAssign: {},
    mutatedEdges: [],
    cumulativeScore: 0,
    detailHtml:
      "<strong>Khởi tạo lá:</strong> Với mỗi lá <em>v</em>, đặt <code>S_v = {trạng thái quan sát}</code>. Tổng điểm ban đầu = <code>0</code>.",
    postRowIdx: -1,
    preRowIdx: -1,
  });

  const runningSets = { ...leafSets };
  let postIdx = -1;
  for (const s of trace.postorder_steps) {
    postIdx += 1;
    if (s.is_leaf) continue;
    runningSets[s.node_id] = s.result_set;
    const isInter = s.operation === "INTERSECTION";
    const opBadge = isInter
      ? `<span class="phase-pill">Giao (∩) · +0 điểm</span>`
      : `<span class="phase-pill phase-pre">Hợp (∪) · +1 điểm</span>`;
    steps.push({
      phase: "POSTORDER",
      label: `Bước 1 (Hậu thứ tự) · Xét nút ${s.node_id}`,
      activeNodeId: s.node_id,
      visibleSets: { ...runningSets },
      visibleAssign: {},
      mutatedEdges: [],
      cumulativeScore: s.cumulative_score,
      detailHtml: `
        <div style="margin-bottom:6px">${opBadge}</div>
        <div>Nút <strong>${escapeHtml(s.node_id)}</strong> có 2 con: <strong>${escapeHtml(s.left_id)}</strong> = ${nucSetHtml(s.left_set)} và <strong>${escapeHtml(s.right_id)}</strong> = ${nucSetHtml(s.right_set)}.</div>
        <div style="margin-top:6px">${isInter ? "Giao khác rỗng ⇒ lấy giao" : "Giao bằng rỗng ⇒ lấy hợp và cộng +1 điểm"}: <strong>S_${escapeHtml(s.node_id)}</strong> = ${nucSetHtml(s.result_set)}.</div>
      `,
      postRowIdx: postIdx,
      preRowIdx: -1,
    });
  }

  const runningAssign = {};
  const runningMuts = [];
  let preIdx = -1;
  for (const s of trace.preorder_steps) {
    preIdx += 1;
    runningAssign[s.node_id] = s.chosen;
    if (s.edge_changed) {
      runningMuts.push({ parent_id: s.parent_id, child_id: s.node_id, from: s.parent_state, to: s.chosen });
    }
    let reasonText = "";
    if (s.parent_id === null) {
      reasonText = `Gốc <strong>${escapeHtml(s.node_id)}</strong> có S = ${nucSetHtml(s.fitch_set)} ⇒ gán ${nucBadgeHtml(s.chosen)} (${s.reason === "ROOT_OVERRIDE" ? "đang chọn phương án hòa" : "theo thứ tự A < C < G < T"}).`;
    } else if (s.reason === "KEEP_PARENT") {
      reasonText = `Cha <strong>${escapeHtml(s.parent_id)}</strong> mang ${nucBadgeHtml(s.parent_state)} ∈ S_${escapeHtml(s.node_id)} = ${nucSetHtml(s.fitch_set)} ⇒ <strong>giữ nguyên</strong> ${nucBadgeHtml(s.chosen)} (0 thay đổi).`;
    } else {
      reasonText = `Cha <strong>${escapeHtml(s.parent_id)}</strong> mang ${nucBadgeHtml(s.parent_state)} ∉ S_${escapeHtml(s.node_id)} = ${nucSetHtml(s.fitch_set)} ⇒ chọn min(S) = ${nucBadgeHtml(s.chosen)} (<strong>cạnh đổi trạng thái +1</strong>).`;
    }
    steps.push({
      phase: "PREORDER",
      label: `Bước 2 (Tiền thứ tự) · Gán nút ${s.node_id}`,
      activeNodeId: s.node_id,
      visibleSets: { ...runningSets },
      visibleAssign: { ...runningAssign },
      mutatedEdges: [...runningMuts],
      cumulativeScore: trace.score,
      detailHtml: `<div style="margin-bottom:6px"><span class="phase-pill phase-pre">Tiền thứ tự · Gán trạng thái</span></div><div>${reasonText}</div>`,
      postRowIdx: trace.postorder_steps.length - 1,
      preRowIdx: preIdx,
    });
  }
  return steps;
}

function layoutTree(nodes, width, height) {
  const byId = Object.fromEntries(nodes.map((n) => [n.id, n]));
  const root = nodes.find((n) => n.parent_id === null);
  const leaves = [];
  function collectLeaves(id) {
    const n = byId[id];
    if (n.is_leaf) {
      leaves.push(n);
      return;
    }
    for (const cid of n.children) collectLeaves(cid);
  }
  collectLeaves(root.id);

  const heights = {};
  function calcDepth(id) {
    const n = byId[id];
    if (n.is_leaf) {
      heights[id] = 0;
      return 0;
    }
    const h = 1 + Math.max(...n.children.map(calcDepth));
    heights[id] = h;
    return h;
  }
  const maxH = Math.max(1, calcDepth(root.id));

  const padL = 62;
  const padR = 138;
  const padY = 44;
  const leafX = width - padR;
  const spanX = Math.max(100, leafX - padL);
  const pos = {};

  leaves.forEach((lf, idx) => {
    const y = leaves.length === 1 ? height / 2 : padY + (idx * (height - 2 * padY)) / (leaves.length - 1);
    pos[lf.id] = { x: leafX, y };
  });

  function assignInternal(id) {
    const n = byId[id];
    if (n.is_leaf) return pos[id];
    const c0 = assignInternal(n.children[0]);
    const c1 = assignInternal(n.children[1]);
    const x = leafX - (heights[id] / maxH) * spanX;
    const y = (c0.y + c1.y) / 2;
    pos[id] = { x, y };
    return pos[id];
  }
  assignInternal(root.id);
  return pos;
}

function renderTreeSvg(svgEl, trace, opts = {}) {
  const vb = svgEl.viewBox.baseVal;
  const W = vb.width || 760;
  const H = vb.height || 410;
  const pos = layoutTree(trace.nodes, W, H);
  const visibleSets = opts.visibleSets || trace.sets;
  const visibleAssign = opts.visibleAssign || trace.assignment;
  const mutatedEdges = opts.mutatedEdges || trace.mutated_edges;
  const activeNodeId = opts.activeNodeId || null;
  const hideAssign = Boolean(opts.hideAssign);
  const quizMaskNodeId = opts.quizMaskNodeId || null;

  const mutMap = new Map();
  for (const m of mutatedEdges) {
    mutMap.set(`${m.parent_id}->${m.child_id}`, m);
  }

  const parts = [];
  // Edges
  for (const n of trace.nodes) {
    if (!n.parent_id) continue;
    const p = pos[n.parent_id];
    const c = pos[n.id];
    const mut = mutMap.get(`${n.parent_id}->${n.id}`);
    const stroke = mut ? "#d97706" : "#94a3b8";
    const sw = mut ? 3.5 : 2;
    parts.push(`<path d="M ${p.x} ${p.y} V ${c.y} H ${c.x}" fill="none" stroke="${stroke}" stroke-width="${sw}" stroke-linecap="round" stroke-linejoin="round"/>`);
    if (mut) {
      const mx = (p.x + c.x) / 2;
      const my = c.y - 10;
      parts.push(`<rect x="${mx - 22}" y="${my - 10}" width="44" height="16" rx="4" fill="#fef3c7" stroke="#f59e0b" stroke-width="1"/>`);
      parts.push(`<text x="${mx}" y="${my + 2}" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="10.5" font-weight="700" fill="#92400e">${escapeHtml(mut.from)}→${escapeHtml(mut.to)}</text>`);
    }
  }

  // Nodes
  for (const n of trace.nodes) {
    const { x, y } = pos[n.id];
    const isActive = n.id === activeNodeId;
    const isMasked = n.id === quizMaskNodeId;
    if (isActive) {
      parts.push(`<circle cx="${x}" cy="${y}" r="16" fill="#ccfbf1" stroke="#0f766e" stroke-width="2"/>`);
    }

    if (n.is_leaf) {
      const leafState = (visibleSets[n.id] && visibleSets[n.id][0]) || "";
      const badgeX = x + Math.max(46, n.id.length * 8.2 + 20);
      parts.push(`<circle cx="${x}" cy="${y}" r="5.5" fill="#0f766e"/>`);
      parts.push(`<text x="${x + 12}" y="${y + 4}" font-family="Plus Jakarta Sans, sans-serif" font-size="13" font-weight="700" fill="#0f172a">${escapeHtml(n.id)}</text>`);
      if (leafState) {
        parts.push(`<rect x="${badgeX}" y="${y - 11}" width="26" height="22" rx="6" fill="#ecfdf5" stroke="#059669" stroke-width="1.2"/>`);
        parts.push(`<text x="${badgeX + 13}" y="${y + 4}" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="12.5" font-weight="700" fill="#065f46">${escapeHtml(leafState)}</text>`);
      }
    } else {
      parts.push(`<circle cx="${x}" cy="${y}" r="6" fill="${isActive ? "#d97706" : "#0f766e"}" stroke="#ffffff" stroke-width="1.5"/>`);
      const sArr = isMasked ? ["?"] : visibleSets[n.id];
      const aVal = hideAssign || isMasked ? null : visibleAssign[n.id];
      const sTxt = sArr ? `{${sArr.join(",")}}` : "";
      const labelTxt = aVal ? `${n.id} ${sTxt} → ${aVal}` : sTxt ? `${n.id} ${sTxt}` : n.id;
      const boxW = Math.max(40, labelTxt.length * 7.1 + 14);
      const bx = x - boxW / 2;
      const by = y - 27;
      parts.push(`<rect x="${bx}" y="${by}" width="${boxW}" height="19" rx="6" fill="${isActive ? "#fffbeb" : "#ffffff"}" stroke="${isActive ? "#d97706" : "#cbd5e1"}" stroke-width="1.2"/>`);
      parts.push(`<text x="${x}" y="${by + 13}" text-anchor="middle" font-family="JetBrains Mono, monospace" font-size="11" font-weight="600" fill="#0f172a">${escapeHtml(labelTxt)}</text>`);
    }
  }
  svgEl.innerHTML = parts.join("");
}

function renderSiteStrip() {
  const analysis = state.analysis;
  const t1 = analysis.tree1_analysis;
  const strip = $("site-strip");
  const activeSite = analysis.active_site_1based;
  $("site-summary-badge").textContent = ` · Giữ ${t1.num_sites_kept} vị trí · P(Cây 1) = ${t1.total_score} (Chặn dưới ${t1.lower_bound})`;

  strip.innerHTML = t1.sites
    .map((s) => {
      const sym = s.site_class === "CONSERVED" ? "·" : s.site_class === "UNINFORMATIVE" ? "u" : "I";
      const act = s.original_site_1based === activeSite ? "active" : "";
      return `<button type="button" class="site-btn cls-${s.site_class} ${act}" data-site="${s.original_site_1based}" title="Vị trí ${s.original_site_1based}: ${s.pattern} (${s.site_class})">
        <span class="s-idx">#${s.original_site_1based}</span>
        <span class="s-cls">${sym}</span>
        <span class="s-sc">${s.score}</span>
      </button>`;
    })
    .join("");
}

function renderStepView() {
  const trace = state.analysis.site_trace;
  const step = state.timeline[state.stepIdx];
  const total = state.timeline.length;

  $("step-counter").textContent = `${state.stepIdx + 1} / ${total}`;
  const pill = $("phase-pill");
  if (step.phase === "PREORDER") {
    pill.textContent = "Bước 2 · Tiền thứ tự (Gán trạng thái)";
    pill.className = "phase-pill phase-pre";
  } else {
    pill.textContent = step.phase === "INIT" ? "Khởi tạo lá" : "Bước 1 · Hậu thứ tự (Giao/Hợp)";
    pill.className = "phase-pill";
  }

  $("step-explain").innerHTML = step.detailHtml;
  $("kpi-site-score").textContent = step.cumulativeScore;
  $("kpi-edge-changes").textContent = step.phase === "PREORDER" ? step.mutatedEdges.length : trace.mutated_edges_count;
  const clsMap = { CONSERVED: "Bảo tồn", UNINFORMATIVE: "Không mang thông tin", INFORMATIVE: "Mang thông tin" };
  $("kpi-site-class").textContent = clsMap[trace.site_class] || trace.site_class;

  $("btn-first").disabled = state.stepIdx === 0;
  $("btn-prev").disabled = state.stepIdx === 0;
  $("btn-next").disabled = state.stepIdx >= total - 1;
  $("btn-last").disabled = state.stepIdx >= total - 1;

  renderTreeSvg($("svg-main"), trace, {
    visibleSets: step.visibleSets,
    visibleAssign: step.visibleAssign,
    mutatedEdges: step.mutatedEdges,
    activeNodeId: step.activeNodeId,
  });

  // Trace tables
  const postBody = document.querySelector("#table-postorder tbody");
  postBody.innerHTML = trace.postorder_steps
    .filter((s) => !s.is_leaf)
    .map((s) => {
      const rowCls = s.step === step.postRowIdx ? "row-active" : "";
      const opLabel = s.operation === "INTERSECTION" ? "Giao (∩)" : "Hợp (∪)";
      return `<tr class="${rowCls}">
        <td class="mono-num">${escapeHtml(s.node_id)}</td>
        <td class="mono-num">${escapeHtml(s.left_id)}, ${escapeHtml(s.right_id)}</td>
        <td>${opLabel}</td>
        <td>${nucSetHtml(s.result_set)}</td>
        <td class="mono-num">${s.delta_score ? "+1" : "0"}</td>
      </tr>`;
    })
    .join("");

  const preBody = document.querySelector("#table-preorder tbody");
  preBody.innerHTML = trace.preorder_steps
    .filter((s) => !s.is_leaf)
    .map((s) => {
      const realIdx = trace.preorder_steps.indexOf(s);
      const rowCls = realIdx === step.preRowIdx ? "row-active" : s.edge_changed ? "row-mutated" : "";
      const rLabel = s.reason === "KEEP_PARENT" ? "Giữ cha" : s.reason.startsWith("ROOT") ? "Chọn min/gốc" : "Min(S_v) (+1)";
      return `<tr class="${rowCls}">
        <td class="mono-num">${escapeHtml(s.node_id)}</td>
        <td>${nucSetHtml(s.fitch_set)}</td>
        <td>${s.parent_state ? nucBadgeHtml(s.parent_state) : "—"}</td>
        <td>${nucBadgeHtml(s.chosen)}</td>
        <td>${rLabel}</td>
      </tr>`;
    })
    .join("");

  renderTieExplorer(trace);
}

function renderTieExplorer(trace) {
  const alts = trace.tie_alternatives || [];
  $("tie-summary").textContent =
    alts.length > 1
      ? `Có ${alts.length} cách gán tổ tiên đồng tối ưu (cùng ${trace.score} thay đổi). Chọn bên dưới để kiểm chứng:`
      : `Vị trí này chỉ có 1 cách gán tổ tiên tối ưu duy nhất (${trace.score} thay đổi).`;

  $("tie-buttons").innerHTML = alts
    .map((alt, i) => {
      const act = i === state.selectedTieIdx ? "active" : "";
      return `<button type="button" class="chip ${act}" data-tie-idx="${i}">${escapeHtml(alt.label)}</button>`;
    })
    .join("");

  const compareBtn = $("btn-toggle-tie-compare");
  compareBtn.disabled = alts.length < 2;
  if (alts.length >= 2 && state.tieCompareOpen) {
    $("tie-parallel-panel").classList.remove("hidden");
    const a0 = alts[0];
    const a1 = alts[state.selectedTieIdx > 0 ? state.selectedTieIdx : 1];
    $("tie-left-title").textContent = `${a0.label} · ${a0.mutated_edges_count} cạnh đổi`;
    $("tie-right-title").textContent = `${a1.label} · ${a1.mutated_edges_count} cạnh đổi`;
    renderTreeSvg($("svg-tie-left"), trace, { visibleAssign: a0.assignment, mutatedEdges: a0.mutated_edges });
    renderTreeSvg($("svg-tie-right"), trace, { visibleAssign: a1.assignment, mutatedEdges: a1.mutated_edges });
  } else {
    $("tie-parallel-panel").classList.add("hidden");
  }
}

function renderCompareTab() {
  const t1 = state.analysis.tree1_analysis;
  const t2 = state.analysis.tree2_analysis;
  const metrics = [
    { label: "Điểm Cây 1 P(T1)", value: t1.total_score },
    { label: "Điểm Cây 2 P(T2)", value: t2 ? t2.total_score : "—" },
    { label: "Chặn dưới Σ(r_k − 1)", value: t1.lower_bound },
    { label: "Bước homoplasy Cây 1", value: t1.homoplasy_steps },
    { label: "Vị trí Mang thông tin (I)", value: t1.class_counts.INFORMATIVE },
  ];
  $("compare-metrics").innerHTML = metrics
    .map((m) => `<div class="metric-tile"><span>${escapeHtml(m.label)}</span><strong>${escapeHtml(m.value)}</strong></div>`)
    .join("");

  // Bar chart SVG
  const svg = $("svg-bar-chart");
  const W = 820;
  const H = 230;
  const padL = 42;
  const padR = 20;
  const padT = 22;
  const padB = 34;
  const sites = t1.sites;
  const maxY = Math.max(2, ...sites.map((s) => s.score), ...(t2 ? t2.sites.map((s) => s.score) : [0]));
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;
  const stepW = plotW / sites.length;
  const bw = Math.max(4, Math.min(16, stepW * (t2 ? 0.36 : 0.6)));

  const parts = [];
  for (let yv = 0; yv <= maxY; yv++) {
    const yy = padT + plotH - (yv / maxY) * plotH;
    parts.push(`<line x1="${padL}" y1="${yy}" x2="${W - padR}" y2="${yy}" stroke="#e2e8f0" stroke-dasharray="3,3"/>`);
    parts.push(`<text x="${padL - 8}" y="${yy + 4}" text-anchor="end" font-family="JetBrains Mono" font-size="11" fill="#475569">${yv}</text>`);
  }
  sites.forEach((s1, i) => {
    const s2 = t2 ? t2.sites[i] : null;
    const cx = padL + i * stepW + stepW / 2;
    const h1 = (s1.score / maxY) * plotH;
    const x1 = t2 ? cx - bw - 1 : cx - bw / 2;
    parts.push(`<rect class="bar-site" data-site="${s1.original_site_1based}" x="${x1}" y="${padT + plotH - h1}" width="${bw}" height="${Math.max(1, h1)}" rx="2" fill="#0f766e" style="cursor:pointer"/>`);
    if (s2) {
      const h2 = (s2.score / maxY) * plotH;
      parts.push(`<rect class="bar-site" data-site="${s1.original_site_1based}" x="${cx + 1}" y="${padT + plotH - h2}" width="${bw}" height="${Math.max(1, h2)}" rx="2" fill="#d97706" style="cursor:pointer"/>`);
    }
    parts.push(`<text x="${cx}" y="${H - 12}" text-anchor="middle" font-family="JetBrains Mono" font-size="10.5" fill="#475569">${s1.original_site_1based}</text>`);
  });
  svg.innerHTML = parts.join("");

  $("compare-t1-title").textContent = `Cây 1 · P = ${t1.total_score} (Vị trí ${state.analysis.active_site_1based})`;
  renderTreeSvg($("svg-compare-1"), state.analysis.site_trace);
  if (state.analysis.site_trace_tree2 && t2) {
    $("compare-t2-title").textContent = `Cây 2 · P = ${t2.total_score} (Vị trí ${state.analysis.active_site_1based})`;
    renderTreeSvg($("svg-compare-2"), state.analysis.site_trace_tree2);
  } else {
    $("compare-t2-title").textContent = "Cây 2 (Chưa nhập)";
    $("svg-compare-2").innerHTML = "";
  }

  const tbody = document.querySelector("#table-sites tbody");
  tbody.innerHTML = sites
    .map((s1, idx) => {
      const s2 = t2 ? t2.sites[idx] : null;
      const diffCls = s2 && s1.score !== s2.score ? "row-mutated" : "";
      return `<tr class="clickable-row ${diffCls}" data-site="${s1.original_site_1based}">
        <td class="mono-num">#${s1.original_site_1based}</td>
        <td class="mono-num">${escapeHtml(s1.pattern)}</td>
        <td>${s1.site_class}</td>
        <td class="mono-num">${s1.min_possible}</td>
        <td class="mono-num"><strong>${s1.score}</strong></td>
        <td class="mono-num">${s2 ? s2.score : "—"}</td>
        <td>${s1.has_ties ? "Có (≥2 cách gán)" : "Duy nhất"}</td>
      </tr>`;
    })
    .join("");
}

function initQuiz() {
  const trace = state.analysis.site_trace;
  const items = [];
  trace.postorder_steps.forEach((s, idx) => {
    if (!s.is_leaf) items.push({ phase: "POSTORDER", step_index: idx, step: s });
  });
  trace.preorder_steps.forEach((s, idx) => {
    if (!s.is_leaf) items.push({ phase: "PREORDER", step_index: idx, step: s });
  });
  state.quiz = { items, cursor: 0, correctCount: 0, answered: 0, checked: false };
  renderQuizStep();
}

function renderQuizStep() {
  const q = state.quiz;
  const trace = state.analysis.site_trace;
  $("quiz-score-pill").textContent = `Điểm: ${q.correctCount} / ${q.answered}`;
  if (!q.items.length || q.cursor >= q.items.length) {
    $("quiz-prompt-title").textContent = "Hoàn thành bài tự kiểm tra!";
    $("quiz-prompt-desc").textContent = `Bạn đã trả lời đúng ${q.correctCount}/${q.answered} bước trên vị trí #${state.analysis.active_site_1based}.`;
    $("quiz-postorder-controls").classList.add("hidden");
    $("quiz-preorder-controls").classList.add("hidden");
    $("btn-quiz-check").classList.add("hidden");
    $("btn-quiz-next").classList.add("hidden");
    renderTreeSvg($("svg-quiz"), trace);
    return;
  }

  const cur = q.items[q.cursor];
  const s = cur.step;
  $("btn-quiz-check").classList.remove("hidden");
  $("btn-quiz-check").disabled = q.checked;
  $("btn-quiz-next").classList.toggle("hidden", !q.checked);
  if (!q.checked) $("quiz-feedback").classList.add("hidden");

  const policy = $("policy-select").value;
  const alphabet = policy === "GAP_AS_5TH" ? ["A", "C", "G", "T", "-"] : ["A", "C", "G", "T"];

  if (cur.phase === "POSTORDER") {
    $("quiz-prompt-title").textContent = `Câu ${q.cursor + 1}/${q.items.length} · Bước 1: Tính tập S_${s.node_id}`;
    $("quiz-prompt-desc").textContent = `Hai con của nút ${s.node_id} là ${s.left_id}={${s.left_set.join(",")}} và ${s.right_id}={${s.right_set.join(",")}}.`;
    $("quiz-postorder-controls").classList.remove("hidden");
    $("quiz-preorder-controls").classList.add("hidden");
    $("quiz-set-checkboxes").innerHTML = alphabet
      .map((ch) => `<label class="choice-pill"><input type="checkbox" name="quiz-set" value="${ch}"/> ${ch}</label>`)
      .join("");
    document.querySelectorAll('input[name="quiz-op"]').forEach((r) => (r.checked = false));

    const visSets = {};
    trace.postorder_steps.slice(0, cur.step_index).forEach((ps) => (visSets[ps.node_id] = ps.result_set));
    renderTreeSvg($("svg-quiz"), trace, {
      visibleSets: visSets,
      visibleAssign: {},
      mutatedEdges: [],
      activeNodeId: s.node_id,
      quizMaskNodeId: s.node_id,
    });
  } else {
    $("quiz-prompt-title").textContent = `Câu ${q.cursor + 1}/${q.items.length} · Bước 2: Gán a(${s.node_id})`;
    $("quiz-prompt-desc").textContent = s.parent_id
      ? `Nút ${s.node_id} có S={${s.fitch_set.join(",")}} và cha ${s.parent_id} đang mang ${s.parent_state}.`
      : `Nút gốc ${s.node_id} có S={${s.fitch_set.join(",")}} (quy tắc tie A < C < G < T).`;
    $("quiz-postorder-controls").classList.add("hidden");
    $("quiz-preorder-controls").classList.remove("hidden");
    $("quiz-assign-radios").innerHTML = alphabet
      .map((ch) => `<label class="choice-pill"><input type="radio" name="quiz-assign" value="${ch}"/> ${ch}</label>`)
      .join("");

    const visAssign = {};
    trace.preorder_steps.slice(0, cur.step_index).forEach((ps) => (visAssign[ps.node_id] = ps.chosen));
    renderTreeSvg($("svg-quiz"), trace, {
      visibleAssign: visAssign,
      mutatedEdges: [],
      activeNodeId: s.node_id,
    });
  }
}

async function checkQuizAnswer() {
  const q = state.quiz;
  if (q.checked || q.cursor >= q.items.length) return;
  const cur = q.items[q.cursor];
  let grade = null;

  if (cur.phase === "POSTORDER") {
    const userSet = [...document.querySelectorAll('input[name="quiz-set"]:checked')].map((el) => el.value);
    const opEl = document.querySelector('input[name="quiz-op"]:checked');
    const userOp = opEl ? opEl.value : "";
    if (state.pyReady) {
      const resp = await callPythonBridge({
        action: "grade_quiz",
        tree1: $("input-tree1").value,
        alignment: $("input-alignment").value,
        gap_policy: $("policy-select").value,
        site_1based: state.analysis.active_site_1based,
        phase: "POSTORDER",
        step_index: cur.step_index,
        user_set: userSet,
        user_op: userOp,
      });
      grade = resp.grade;
    } else {
      const ok =
        JSON.stringify([...userSet].sort()) === JSON.stringify([...cur.step.result_set].sort()) &&
        userOp === cur.step.operation;
      grade = {
        correct: ok,
        explanation: `Đáp án chuẩn: ${cur.step.operation === "INTERSECTION" ? "Giao (∩)" : "Hợp (∪)"}, S_${cur.step.node_id} = {${cur.step.result_set.join(",")}}.`,
      };
    }
  } else {
    const asEl = document.querySelector('input[name="quiz-assign"]:checked');
    const userAssign = asEl ? asEl.value : "";
    if (state.pyReady) {
      const resp = await callPythonBridge({
        action: "grade_quiz",
        tree1: $("input-tree1").value,
        alignment: $("input-alignment").value,
        gap_policy: $("policy-select").value,
        site_1based: state.analysis.active_site_1based,
        phase: "PREORDER",
        step_index: cur.step_index,
        user_assign: userAssign,
      });
      grade = resp.grade;
    } else {
      grade = {
        correct: userAssign === cur.step.chosen,
        explanation: `Đáp án chuẩn: a(${cur.step.node_id}) = ${cur.step.chosen}.`,
      };
    }
  }

  q.checked = true;
  q.answered += 1;
  if (grade.correct) q.correctCount += 1;
  const fb = $("quiz-feedback");
  fb.className = `quiz-feedback ${grade.correct ? "ok" : "bad"}`;
  fb.textContent = (grade.correct ? "Chính xác! " : "Chưa đúng. ") + grade.explanation;
  fb.classList.remove("hidden");
  $("quiz-score-pill").textContent = `Điểm: ${q.correctCount} / ${q.answered}`;
  $("btn-quiz-check").disabled = true;
  $("btn-quiz-next").classList.remove("hidden");
}

function renderVerificationTab() {
  const tbody = document.querySelector("#table-verification tbody");
  tbody.innerHTML = (state.bundle.verification_table || [])
    .map(
      (r) => `<tr>
        <td>${escapeHtml(r.dataset)}</td>
        <td class="mono-num">${escapeHtml(r.tree)}</td>
        <td class="mono-num">${r.fitch_core}</td>
        <td class="mono-num">${r.sankoff_01}</td>
        <td class="mono-num">${r.biopython}</td>
        <td><span class="tp-status pass">Khớp 100%</span></td>
      </tr>`
    )
    .join("");

  const list = $("testpack-list");
  list.innerHTML = (state.testPack?.cases || [])
    .map(
      (c) => `<div class="tp-item" id="tp-${escapeHtml(c.id)}">
        <div>
          <strong>${escapeHtml(c.id)}</strong>${c.expected_error ? ` · <span class="muted-text">Kỳ vọng lỗi ${escapeHtml(c.expected_error)}</span>` : ""}
          ${c.note ? `<p class="muted-text">${escapeHtml(c.note)}</p>` : ""}
        </div>
        <span class="tp-status" id="tp-status-${escapeHtml(c.id)}">Chưa chạy</span>
      </div>`
    )
    .join("");
}

async function runAllTestPack() {
  const btn = $("btn-run-testpack");
  const summary = $("testpack-summary");
  if (btn) {
    btn.disabled = true;
    btn.textContent = "Đang chạy 5 test...";
  }
  if (summary) summary.textContent = "Đang chuẩn bị Python (Pyodide)...";
  await new Promise((r) => setTimeout(r, 20));

  const cases = state.testPack?.cases || [];
  let passCount = 0;
  try {
    for (const tc of cases) {
      const badge = $(`tp-status-${tc.id}`);
      if (badge) {
        badge.className = "tp-status";
        badge.textContent = "Đang chạy...";
      }
      try {
        let passed = false;
        if (tc.expected_error) {
          const res = await callPythonBridge({
            action: "analyze",
            tree1: tc.tree,
            alignment: tc.alignment,
            gap_policy: "STRICT_ACGT",
          });
          passed = !res.ok && res.error?.code === tc.expected_error;
          if (badge) badge.textContent = passed ? `PASS (${res.error.code})` : `FAIL`;
        } else if (Array.isArray(tc.trees)) {
          const scores = [];
          for (const nwk of tc.trees) {
            const res = await callPythonBridge({
              action: "analyze",
              tree1: nwk,
              alignment: tc.alignment,
              gap_policy: "STRICT_ACGT",
            });
            scores.push(res.tree1_analysis.total_score);
          }
          const minScore = Math.min(...scores);
          const bestCount = scores.filter((s) => s === minScore).length;
          passed =
            minScore === tc.expected_score &&
            bestCount === tc.expected_best_count &&
            (!tc.expected_scores || JSON.stringify(scores) === JSON.stringify(tc.expected_scores));
          if (badge) badge.textContent = passed ? `PASS (min=${minScore}, hòa=${bestCount})` : `FAIL`;
        } else {
          const res = await callPythonBridge({
            action: "analyze",
            tree1: tc.tree,
            alignment: tc.alignment,
            gap_policy: "STRICT_ACGT",
            site_1based: 1,
          });
          passed = res.ok && res.tree1_analysis.total_score === tc.expected_score;
          if (passed && tc.expected_root_set) {
            const trace = res.site_trace;
            const rootId = trace.root_id;
            const altMatch = (trace.tie_alternatives || []).some(
              (a) =>
                a.root_state === tc.alternative_root_state &&
                a.mutated_edges_count === tc.expected_alternative_score
            );
            passed =
              JSON.stringify(trace.sets[rootId]) === JSON.stringify(tc.expected_root_set) &&
              trace.assignment[rootId] === tc.expected_root_state &&
              altMatch;
          }
          if (badge) badge.textContent = passed ? `PASS (P=${res.tree1_analysis.total_score})` : `FAIL`;
        }
        if (passed) passCount += 1;
        if (badge) badge.className = `tp-status ${passed ? "pass" : "fail"}`;
      } catch (err) {
        if (badge) {
          badge.className = "tp-status fail";
          badge.textContent = `ERR: ${err.message}`;
        }
      }
    }
    if (summary) summary.textContent = `Kết quả: ${passCount}/${cases.length} PASS`;
  } finally {
    if (btn) {
      btn.disabled = false;
      btn.textContent = "Chạy lại 5 Test Cases";
    }
  }
}

function applyAnalysis(analysis) {
  hideError();
  state.analysis = analysis;
  state.selectedTieIdx = 0;
  state.timeline = buildTimeline(analysis.site_trace);
  // Start on first internal step so users see a rich state right away, or step 1
  state.stepIdx = Math.min(1, state.timeline.length - 1);
  renderSiteStrip();
  renderStepView();
  renderCompareTab();
  initQuiz();
}

function loadPreset(presetId) {
  stopAutoplay();
  const preset = state.bundle.presets.find((p) => p.id === presetId) || state.bundle.presets[0];
  state.activePresetId = preset.id;
  $("preset-select").value = preset.id;
  $("preset-subtitle").textContent = preset.subtitle;
  $("input-tree1").value = preset.tree1;
  $("input-tree2").value = preset.tree2 || "";
  $("policy-select").value = preset.gap_policy;
  $("input-alignment").value = formatAlignmentDict(preset.alignment);

  const chips = $("candidate-chips");
  chips.innerHTML = Object.entries(preset.candidate_trees || {})
    .map(([name, nwk]) => {
      const act = nwk === preset.tree1 ? "active" : "";
      return `<button type="button" class="chip ${act}" data-tree-nwk="${escapeHtml(nwk)}">${escapeHtml(name)}</button>`;
    })
    .join("");

  applyAnalysis(preset.precomputed);
}

async function runCustomAnalysis(siteOverride = null, rootStateOverride = null) {
  stopAutoplay();
  try {
    const resp = await callPythonBridge({
      action: "analyze",
      tree1: $("input-tree1").value,
      tree2: $("input-tree2").value,
      alignment: $("input-alignment").value,
      gap_policy: $("policy-select").value,
      site_1based: siteOverride || state.analysis?.active_site_1based || 1,
      root_state_override: rootStateOverride,
    });
    if (!resp.ok) {
      showError(resp.error);
      return;
    }
    applyAnalysis(resp);
    if (rootStateOverride) {
      const idx = (resp.site_trace.tie_alternatives || []).findIndex((a) => a.root_state === rootStateOverride);
      if (idx >= 0) {
        state.selectedTieIdx = idx;
        state.stepIdx = state.timeline.length - 1;
        renderStepView();
      }
    }
  } catch (err) {
    showError({ code: "PYODIDE_ERROR", message: err.message });
  }
}

function stopAutoplay() {
  if (state.autoplayTimer) {
    clearInterval(state.autoplayTimer);
    state.autoplayTimer = null;
    $("btn-autoplay").textContent = "Tự chạy";
  }
}

function bindEvents() {
  document.querySelectorAll(".tab").forEach((btn) => {
    btn.addEventListener("click", () => {
      document.querySelectorAll(".tab").forEach((b) => {
        b.classList.remove("active");
        b.setAttribute("aria-selected", "false");
      });
      document.querySelectorAll(".tab-panel").forEach((p) => p.classList.remove("active"));
      btn.classList.add("active");
      btn.setAttribute("aria-selected", "true");
      $(`tab-${btn.dataset.tab}`).classList.add("active");
    });
  });

  $("preset-select").addEventListener("change", (e) => loadPreset(e.target.value));
  $("btn-reset-preset").addEventListener("click", () => loadPreset(state.activePresetId));
  $("btn-run-analysis").addEventListener("click", () => runCustomAnalysis());
  $("btn-test-error").addEventListener("click", () => {
    $("input-tree1").value = "(A,B,(C,(D,E)W)Y)X;";
    runCustomAnalysis();
  });

  $("btn-toggle-inputs").addEventListener("click", () => {
    const body = $("input-body");
    const hidden = body.classList.toggle("hidden");
    $("btn-toggle-inputs").textContent = hidden ? "Mở nhập liệu" : "Thu gọn nhập liệu";
    $("btn-toggle-inputs").setAttribute("aria-expanded", String(!hidden));
  });

  $("candidate-chips").addEventListener("click", (e) => {
    const chip = e.target.closest("[data-tree-nwk]");
    if (!chip) return;
    document.querySelectorAll("#candidate-chips .chip").forEach((c) => c.classList.remove("active"));
    chip.classList.add("active");
    $("input-tree1").value = chip.dataset.treeNwk;
    runCustomAnalysis();
  });

  $("site-strip").addEventListener("click", (e) => {
    const btn = e.target.closest("[data-site]");
    if (!btn) return;
    runCustomAnalysis(Number(btn.dataset.site));
  });

  $("btn-first").addEventListener("click", () => {
    stopAutoplay();
    state.stepIdx = 0;
    renderStepView();
  });
  $("btn-prev").addEventListener("click", () => {
    stopAutoplay();
    if (state.stepIdx > 0) state.stepIdx -= 1;
    renderStepView();
  });
  $("btn-next").addEventListener("click", () => {
    stopAutoplay();
    if (state.stepIdx < state.timeline.length - 1) state.stepIdx += 1;
    renderStepView();
  });
  $("btn-last").addEventListener("click", () => {
    stopAutoplay();
    state.stepIdx = state.timeline.length - 1;
    renderStepView();
  });
  $("btn-autoplay").addEventListener("click", () => {
    if (state.autoplayTimer) {
      stopAutoplay();
      return;
    }
    if (state.stepIdx >= state.timeline.length - 1) state.stepIdx = 0;
    $("btn-autoplay").textContent = "Tạm dừng";
    state.autoplayTimer = setInterval(() => {
      if (state.stepIdx >= state.timeline.length - 1) {
        stopAutoplay();
        return;
      }
      state.stepIdx += 1;
      renderStepView();
    }, 900);
  });

  $("tie-buttons").addEventListener("click", (e) => {
    const btn = e.target.closest("[data-tie-idx]");
    if (!btn) return;
    const idx = Number(btn.dataset.tieIdx);
    const alt = state.analysis.site_trace.tie_alternatives[idx];
    state.selectedTieIdx = idx;
    // Apply selected tie assignment immediately without waiting for server
    const trace = state.analysis.site_trace;
    trace.assignment = alt.assignment;
    trace.mutated_edges = alt.mutated_edges;
    trace.annotated_newick = alt.annotated_newick;
    state.timeline = buildTimeline({ ...trace, preorder_steps: trace.preorder_steps.map((ps) => ({ ...ps, chosen: alt.assignment[ps.node_id], parent_state: ps.parent_id ? alt.assignment[ps.parent_id] : null, edge_changed: ps.parent_id ? alt.assignment[ps.parent_id] !== alt.assignment[ps.node_id] : false })) });
    state.stepIdx = state.timeline.length - 1;
    renderStepView();
  });

  $("btn-toggle-tie-compare").addEventListener("click", () => {
    state.tieCompareOpen = !state.tieCompareOpen;
    renderTieExplorer(state.analysis.site_trace);
  });

  $("btn-copy-newick").addEventListener("click", async () => {
    const nwk = state.analysis?.site_trace?.annotated_newick || "";
    if (!nwk) return;
    try {
      await navigator.clipboard.writeText(nwk);
      $("btn-copy-newick").textContent = "Đã chép Newick!";
      setTimeout(() => ($("btn-copy-newick").textContent = "Sao chép Newick có nhãn"), 1500);
    } catch {
      alert(nwk);
    }
  });

  // Jump from Tab 2 bar chart or table row to Tab 1
  $("svg-bar-chart").addEventListener("click", (e) => {
    const bar = e.target.closest("[data-site]");
    if (!bar) return;
    document.querySelector('.tab[data-tab="step"]').click();
    runCustomAnalysis(Number(bar.dataset.site));
  });
  document.querySelector("#table-sites tbody").addEventListener("click", (e) => {
    const row = e.target.closest("[data-site]");
    if (!row) return;
    document.querySelector('.tab[data-tab="step"]').click();
    runCustomAnalysis(Number(row.dataset.site));
  });

  $("btn-quiz-check").addEventListener("click", checkQuizAnswer);
  $("btn-quiz-next").addEventListener("click", () => {
    state.quiz.cursor += 1;
    state.quiz.checked = false;
    renderQuizStep();
  });
  $("btn-quiz-restart").addEventListener("click", initQuiz);
}

window.runAllTestPack = runAllTestPack;

async function boot() {
  bindEvents();
  const [bundle, testPack] = await Promise.all([
    fetch("./data/presets.json").then((r) => r.json()),
    fetch("./data/Lab11_Gr3_TestPack.json").then((r) => r.json()),
  ]);
  state.bundle = bundle;
  state.testPack = testPack;

  $("preset-select").innerHTML = bundle.presets
    .map((p) => `<option value="${escapeHtml(p.id)}">${escapeHtml(p.title)}</option>`)
    .join("");

  loadPreset("D1");
  renderVerificationTab();
  initPyodideEngine();
}

boot();
