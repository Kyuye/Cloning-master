// UI layer. Holds no biology: every sequence computation is a call into the
// WASM engine, so there is exactly one implementation of each rule.
//
// This file deliberately contains no fetch, XMLHttpRequest, WebSocket,
// EventSource, sendBeacon, Worker-from-URL, dynamic import, innerHTML or eval.
// tools/bundle.py refuses to build a bundle containing any of them, and the
// page's Content-Security-Policy sets connect-src 'none' so the browser would
// refuse them anyway.

'use strict';

// ---------------------------------------------------------------- engine ----

let engine = null;

function decodeBase64(text) {
  const raw = atob(text.replace(/\s+/g, ''));
  const bytes = new Uint8Array(raw.length);
  for (let i = 0; i < raw.length; i += 1) bytes[i] = raw.charCodeAt(i);
  return bytes;
}

async function loadEngine() {
  // The empty import object is the point: the module declares no imports, so
  // there is nothing here for it to call back into.
  const { instance } = await WebAssembly.instantiate(decodeBase64(WASM_BASE64), {});
  const ex = instance.exports;
  for (const name of ['allocate', 'deallocate', 'handle', 'response_ptr', 'memory']) {
    if (!(name in ex)) throw new Error(`engine is missing export '${name}'`);
  }
  engine = ex;
}

const encoder = new TextEncoder();
const decoder = new TextDecoder();

function callEngine(request) {
  if (!engine) throw new Error('engine not loaded');
  const bytes = encoder.encode(JSON.stringify(request));
  const ptr = engine.allocate(bytes.length);
  // The memory view is taken fresh each time: an allocation can grow the WASM
  // memory, which detaches any ArrayBuffer view held across the call.
  new Uint8Array(engine.memory.buffer, ptr, bytes.length).set(bytes);
  const outLen = engine.handle(ptr, bytes.length);
  const outPtr = engine.response_ptr();
  const text = decoder.decode(new Uint8Array(engine.memory.buffer, outPtr, outLen));
  engine.deallocate(ptr, bytes.length);
  return JSON.parse(text);
}

// ----------------------------------------------------------------- state ----

const state = {
  sequence: '',
  topology: 'circular',
  name: '',
  snapshot: null,
  library: null,
  libraryPassphrase: '',
  insertCount: 1,
  shelf: [],
  lastRanking: null,
  guided: null,
  features: [],
};

// --------------------------------------------------------------- helpers ----

const $ = (id) => document.getElementById(id);

// All text reaches the DOM through textContent, never innerHTML, so a hostile
// annotation in an imported file cannot inject markup.
function el(tag, className, text) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (text !== undefined && text !== null) node.textContent = String(text);
  return node;
}

function clear(node) {
  while (node.firstChild) node.removeChild(node.firstChild);
}

function setStatus(message, kind) {
  const bar = $('status');
  clear(bar);
  bar.appendChild(el('span', 'status-dot ' + (kind || 'info')));
  bar.appendChild(el('span', 'status-text', message));
}

function fmt(v, digits) {
  return v === null || v === undefined ? '--' : Number(v).toFixed(digits);
}

function table(headers, rows, className) {
  const t = el('table', 'grid ' + (className || ''));
  const head = el('tr');
  for (const h of headers) head.appendChild(el('th', null, h));
  t.appendChild(head);
  for (const row of rows) {
    const tr = el('tr');
    for (const cell of row) {
      if (cell && cell.node) tr.appendChild(cell.node);
      else tr.appendChild(el('td', cell && cell.cls ? cell.cls : null,
        cell && cell.text !== undefined ? cell.text : cell));
    }
    t.appendChild(tr);
  }
  return t;
}

function chip(text, kind) {
  return el('span', 'chip ' + (kind || ''), text);
}

function section(parent, title) {
  parent.appendChild(el('h3', null, title));
}

const TIER_LABEL = { A_PREFERRED: 'A', B_FALLBACK: 'B', C_CONDITIONAL: 'C', D_REPLAN: 'D' };
const TIER_NOTE = {
  A_PREFERRED: 'Preferred: core Tm 60-65 C, pair delta <= 5 C',
  B_FALLBACK: 'Fallback: outside the preferred window, confirm before ordering',
  C_CONDITIONAL: 'Conditional: needs a recorded exception approval',
  D_REPLAN: 'Replan: outside every window, not order-ready',
};

// ------------------------------------------------------------- template ----

function applyImport(result) {
  state.sequence = result.sequence;
  state.topology = result.topology;
  state.name = result.name;

  $('seq-name').textContent = result.name;
  $('seq-length').textContent = `${result.length.toLocaleString()} bp`;
  $('seq-topology').textContent = result.topology;
  $('seq-gc').textContent = `${fmt(result.gc_percent, 1)}% GC`;
  $('topology').value = result.topology;
  $('sequence-summary').hidden = false;
  $('region-end').value = Math.min(result.length, 1000);

  const warnBox = $('import-warnings');
  clear(warnBox);
  const warnings = result.warnings || [];
  warnBox.hidden = warnings.length === 0;
  if (warnings.length) {
    warnBox.appendChild(el('h3', null, `Confirm before designing (${warnings.length})`));
    const list = el('ul');
    for (const w of warnings) list.appendChild(el('li', null, w));
    warnBox.appendChild(list);
  }

  renderRepeats(callEngine({
    op: 'analyse_repeats',
    sequence: result.sequence,
    topology: result.topology,
  }));

  const featureBox = $('features');
  clear(featureBox);
  const features = result.features || [];
  // Kept so a guided plan can report an edit landing in a protected feature.
  state.features = features.map((f) => ({
    name: f.name,
    kind: f.kind,
    start: f.start,
    end: f.end,
    edit_permitted: !f.protected,
  }));
  featureBox.hidden = features.length === 0;
  if (features.length) {
    section(featureBox, `Features (${features.length})`);
    featureBox.appendChild(table(
      ['Name', 'Type', 'From', 'To', 'Strand', ''],
      features.map((f) => [
        f.name, { text: f.kind, cls: 'mono dim' },
        { text: f.start.toLocaleString(), cls: 'num' },
        { text: f.end.toLocaleString(), cls: 'num' },
        f.strand === 'plus' ? '+' : '-',
        { node: (() => { const td = el('td'); if (f.protected) td.appendChild(chip('protected', 'warn')); return td; })() },
      ]),
    ));
  }
}

// --------------------------------------------------------------- repeats ----

// The repeat map of the loaded molecule.
//
// Shown on load rather than behind a button, because a repeat is something the
// researcher needs to know before choosing where to put a primer, not after
// the design has failed. Nothing here is a verdict: the engine returns no pass
// or fail for repeats, and this view does not invent one. Whether a primer can
// be placed uniquely is Gate 1's answer, in the Design panel.
function renderRepeats(report) {
  const box = $('repeats');
  clear(box);
  if (!report || !report.ok) { box.hidden = true; return; }
  box.hidden = false;

  const counts = [
    ['tandem array', (report.tandems || []).length],
    ['direct repeat pair', (report.direct_repeats || []).length],
    ['inverted repeat', (report.inverted_repeats || []).length],
    ['homopolymer run', (report.homopolymers || []).length],
    ['high-multiplicity motif', (report.high_multiplicity || []).length],
  ];
  const total = counts.reduce((a, [, n]) => a + n, 0);

  section(box, `Repeats (${total})`);

  if (report.truncated) {
    const warn = el('p', 'blocked');
    warn.textContent = 'The repeat search was cut short, so these counts are a lower '
      + 'bound. A missing entry is not evidence that there is no repeat.';
    box.appendChild(warn);
  } else if (total === 0) {
    box.appendChild(el('p', 'hint',
      'No tandem array, duplicated segment, inverted repeat or long single-base run '
      + 'was found. Primer placement is not constrained by repeats in this molecule.'));
    return;
  }

  const summary = el('div', 'summary');
  for (const [label, n] of counts) {
    if (n > 0) summary.appendChild(chip(`${n} ${label}${n === 1 ? '' : 's'}`, 'warn'));
  }
  box.appendChild(summary);

  const rows = [];
  for (const t of report.tandems || []) {
    rows.push([
      'tandem array',
      { text: `${t.start.toLocaleString()}-${t.end.toLocaleString()}`, cls: 'num' },
      { text: `${t.length_bp.toLocaleString()} bp`, cls: 'num' },
      { text: `${t.whole_copies} x ${t.motif_len} bp`, cls: 'mono' },
      { text: t.motif, cls: 'mono dim' },
      t.exact ? 'exact' : `near-exact, differs at ${(t.variant_positions || []).length} position(s)`,
      { text: `${fmt(t.entropy_bits, 2)} bits`, cls: 'num dim' },
    ]);
  }
  for (const p of report.direct_repeats || []) {
    rows.push([
      'direct repeat',
      { text: `${p.first_start.toLocaleString()} and ${p.second_start.toLocaleString()}`, cls: 'num' },
      { text: `${p.length_bp.toLocaleString()} bp`, cls: 'num' },
      { text: '2 copies', cls: 'mono' },
      '',
      'a junction overlap landing here could assemble in the wrong place',
      '',
    ]);
  }
  for (const p of report.inverted_repeats || []) {
    rows.push([
      p.palindrome ? 'palindrome' : 'inverted repeat',
      { text: `${p.first_start.toLocaleString()} and ${p.second_start.toLocaleString()}`, cls: 'num' },
      { text: `${p.length_bp.toLocaleString()} bp arm`, cls: 'num' },
      { text: p.loop_bp === null ? '' : `${p.loop_bp} bp loop`, cls: 'mono' },
      '',
      'secondary structure: check the hairpin Tm of any primer here',
      '',
    ]);
  }
  for (const h of report.homopolymers || []) {
    rows.push([
      'homopolymer',
      { text: `${h.start.toLocaleString()}-${h.end.toLocaleString()}`, cls: 'num' },
      { text: `${h.run} bp`, cls: 'num' },
      { text: `${h.base} x ${h.run}`, cls: 'mono' },
      '',
      'polymerase slippage, and Sanger miscounts long runs',
      '',
    ]);
  }
  for (const m of report.high_multiplicity || []) {
    rows.push([
      'frequent motif',
      '',
      { text: `${m.motif.length} bp`, cls: 'num' },
      { text: `${m.occurrences} copies`, cls: 'mono' },
      { text: m.motif, cls: 'mono dim' },
      'too many copies to list individually',
      '',
    ]);
  }

  if (rows.length) {
    box.appendChild(table(
      ['Kind', 'Position', 'Length', 'Copies', 'Motif', 'What it means', 'Entropy'],
      rows,
    ));
  }
  box.appendChild(el('p', 'hint',
    'A repeat is evidence, not a verdict: it neither passes nor blocks a design on '
    + 'its own. If an edit cannot be told apart from another copy, the Design panel '
    + 'reports AMBIGUOUS_TARGET_POSITION and refuses rather than guessing which copy '
    + 'you meant.'));
}

function readSequence() {
  const text = $('seq-input').value;
  if (!text.trim()) { setStatus('Paste a sequence, or open a file.', 'warn'); return; }
  const request = { op: 'import', text };
  const declared = $('topology').value;
  if (declared !== 'auto') request.topology = declared;
  const result = callEngine(request);
  if (!result.ok) { setStatus(`${result.error}: ${result.detail}`, 'error'); return; }
  applyImport(result);
  setStatus(`Loaded ${result.length.toLocaleString()} bp (${result.topology}). Nothing has left this page.`, 'ok');
}

// A deterministic synthetic plasmid with a reading frame, so the tool can be
// tried without anyone's real sequence.
function loadDemo() {
  let st = 0x9e3779b9n;
  const M = 0xffffffffffffffffn;
  const next = () => { st ^= (st << 13n) & M; st ^= st >> 7n; st ^= (st << 17n) & M; return Number(st % 4n); };
  const rnd = (n) => Array.from({ length: n }, () => 'ACGT'[next()]).join('');
  let body = 'ATG';
  for (let i = 0; i < 300; i += 1) {
    let c;
    do { c = rnd(3); } while (c === 'TAA' || c === 'TAG' || c === 'TGA');
    body += c;
  }
  body += 'TAA';
  const seq = rnd(600) + body + rnd(900);
  $('seq-input').value = `>pSynthetic_demo (generated locally, not a real plasmid)\n${
    seq.match(/.{1,70}/g).join('\n')}\n`;
  $('topology').value = 'circular';
  readSequence();
}

// -------------------------------------------------------------- compare ----

function runCompare() {
  if (!state.sequence) { setStatus('Load a template first.', 'warn'); return; }
  const target = $('target-input').value;
  if (!target.trim()) { setStatus('Paste the target sequence.', 'warn'); return; }
  const result = callEngine({
    op: 'compare_sequences',
    source: state.sequence,
    target,
    topology: state.topology,
    target_topology: state.topology,
    min_orf_aa: Number($('min-orf').value),
  });
  const box = $('compare-results');
  clear(box);
  if (!result.ok) { setStatus(`${result.error}: ${result.detail}`, 'error'); return; }

  const head = el('div', 'results-header');
  head.appendChild(el('h2', null, 'Differences'));
  box.appendChild(head);
  box.appendChild(el('p', 'summary-line', result.summary));

  if (result.identical) {
    setStatus('The two sequences are the same molecule.', 'ok');
    return;
  }

  box.appendChild(table(
    ['#', 'Kind', 'From', 'To', 'bp', 'Net', 'What it is'],
    (result.blocks || []).map((b) => [
      { text: b.index + 1, cls: 'num dim' },
      { text: b.kind, cls: 'mono' },
      { text: b.source_start.toLocaleString(), cls: 'num' },
      { text: b.source_end.toLocaleString(), cls: 'num' },
      { text: b.footprint_bp.toLocaleString(), cls: 'num' },
      { text: (b.delta > 0 ? '+' : '') + b.delta, cls: 'num' },
      b.description,
    ]),
  ));

  const impacts = result.orf_impacts || [];
  if (impacts.length) {
    section(box, 'Reading frames');
    box.appendChild(table(
      ['From', 'To', 'Consequence', 'aa before', 'aa after', 'Identity'],
      impacts.map((i) => [
        { text: i.source_start.toLocaleString(), cls: 'num' },
        { text: i.source_end.toLocaleString(), cls: 'num' },
        { node: (() => { const td = el('td'); td.appendChild(chip(i.consequence, i.disruptive ? 'fail' : 'ok')); return td; })() },
        { text: i.aa_before, cls: 'num' },
        { text: i.aa_after, cls: 'num' },
        { text: `${fmt(i.identity_percent, 0)}%`, cls: 'num' },
      ]),
    ));
  }

  if (result.ambiguous) {
    const amb = el('div', 'panel warn-panel');
    amb.appendChild(el('h3', null, 'Ambiguous placement'));
    for (const m of result.ambiguous_mappings || []) {
      amb.appendChild(el('p', null,
        `Change ${m.block_index + 1} could also be described at: ${m.alternative_starts.join(', ')}. `
        + 'All of these give the same molecule.'));
    }
    box.appendChild(amb);
  }

  section(box, 'Which method fits');
  for (const r of result.routes || []) {
    const card = el('article', 'card' + (r.feasible ? '' : ' blocked'));
    const h = el('header', 'card-head');
    h.appendChild(chip(r.feasible ? 'available' : 'not usable', r.feasible ? 'pass' : 'fail'));
    h.appendChild(el('h3', null, r.method));
    card.appendChild(h);
    card.appendChild(el('p', null, r.rationale));
    for (const bl of r.blockers || []) card.appendChild(el('p', 'finding hard', bl));
    for (const rq of r.requirements || []) card.appendChild(el('p', 'finding soft', rq));
    box.appendChild(card);
  }
  setStatus(`${result.edit_count} change(s) found, computed in this tab.`, 'ok');
}

// --------------------------------------------------------------- design ----

function switchMode() {
  const mode = $('mode').value;
  $('mode-pcr').hidden = mode !== 'pcr';
  $('mode-cloning').hidden = mode !== 'cloning';
  $('mode-check').hidden = mode !== 'check';
}

function switchMethod() {
  const m = $('method').value;
  for (const id of ['SDM', 'INFUSION', 'INVERSE_PCR']) {
    $('opts-' + id).hidden = id !== m;
  }
}

function switchLinearization() {
  const re = $('linearization').value === 'RE_DIGEST';
  $('field-enzyme').hidden = !re;
  $('field-cut').hidden = !re;
  $('field-removed').hidden = re;
  $('field-removed-end').hidden = re;
}

function renderInserts() {
  const box = $('inserts');
  clear(box);
  for (let i = 0; i < state.insertCount; i += 1) {
    const row = el('div', 'insert-row');
    row.appendChild(el('h4', null, `Insert ${i + 1}`));
    const f = el('div', 'row');
    const add = (label, id, type, value, placeholder) => {
      const field = el('div', 'field' + (type === 'textarea' ? ' grow' : ''));
      field.appendChild(el('label', null, label));
      const input = type === 'textarea' ? el('textarea') : el('input');
      if (type !== 'textarea') input.type = type;
      input.id = id;
      input.spellcheck = false;
      if (value !== undefined) input.value = value;
      if (placeholder) input.placeholder = placeholder;
      field.appendChild(input);
      f.appendChild(field);
    };
    add('Donor sequence', `ins-src-${i}`, 'textarea', '', 'paste the donor');
    add('From', `ins-start-${i}`, 'number', 201);
    add('To', `ins-end-${i}`, 'number', 800);
    const orient = el('div', 'field');
    orient.appendChild(el('label', null, 'Orientation'));
    const sel = el('select');
    sel.id = `ins-dir-${i}`;
    for (const [v, t] of [['plus', 'Forward'], ['minus', 'Reverse complement']]) {
      const o = el('option', null, t);
      o.value = v;
      sel.appendChild(o);
    }
    orient.appendChild(sel);
    f.appendChild(orient);
    row.appendChild(f);
    box.appendChild(row);
  }
}

function cloningRequest(op) {
  const method = $('method').value;
  const request = {
    op,
    method,
    template: state.sequence,
    topology: state.topology,
  };
  if (method === 'SDM') {
    request.sdm_overlap_bp = Number($('sdm-overlap').value);
    request.edits = [{
      start: Number($('edit-start').value),
      length: Number($('edit-length').value),
      replacement: $('edit-replacement').value.trim(),
    }];
  } else if (method === 'INFUSION') {
    request.vector_linearization = $('linearization').value;
    if (request.vector_linearization === 'RE_DIGEST') {
      request.enzyme = $('enzyme').value;
      request.cut_at = Number($('cut-at').value);
    } else {
      request.removed_start = Number($('removed-start').value);
      request.removed_end = Number($('removed-end').value);
    }
    request.inserts = [];
    for (let i = 0; i < state.insertCount; i += 1) {
      request.inserts.push({
        source: $(`ins-src-${i}`).value,
        source_topology: 'linear',
        start: Number($(`ins-start-${i}`).value),
        end: Number($(`ins-end-${i}`).value),
        orientation: $(`ins-dir-${i}`).value,
        source_id: `donor_${i + 1}`,
      });
    }
  } else {
    request.removed_start = Number($('inv-start').value);
    request.removed_end = Number($('inv-end').value);
    request.want_circular_product = $('inv-circular').value === 'circular';
    if ($('inv-route').value === 'IN_FUSION_OVERLAP') {
      request.recircularization = { kind: 'IN_FUSION_OVERLAP', bp: 20 };
    }
  }
  return request;
}

function runCloning() {
  if (!state.sequence) { setStatus('Load a template first.', 'warn'); return; }
  const result = callEngine(cloningRequest('design_cloning'));
  const box = $('results');
  clear(box);
  if (!result.ok) { setStatus(`${result.error}: ${result.detail}`, 'error'); return; }
  state.lastCloning = result;

  const head = el('div', 'results-header');
  head.appendChild(el('h2', null, `${result.method} plan`));
  head.appendChild(chip(result.status, result.order_ready ? 'pass' : 'fail'));
  box.appendChild(head);

  for (const f of result.failures || []) box.appendChild(el('p', 'finding hard', f));

  const plan = result.plan || {};
  box.appendChild(table(
    ['Fragments', 'Junctions', 'Product', 'Topology'],
    [[
      { text: plan.fragment_count, cls: 'num' },
      { text: plan.junction_count, cls: 'num' },
      { text: plan.product_bp === null ? 'none' : `${Number(plan.product_bp).toLocaleString()} bp`, cls: 'num' },
      plan.product_topology || '--',
    ]],
  ));
  for (const n of plan.notes || []) box.appendChild(el('p', 'hint', n));

  if ((plan.primers || []).length) {
    section(box, 'Primers');
    box.appendChild(table(
      ['ID', 'Role', 'Sequence 5′→3′', 'nt', '5′ tail', '3′ core', 'Core Tm', 'GC'],
      plan.primers.map((p) => [
        { text: p.id, cls: 'mono' }, p.role,
        { text: p.sequence_5to3, cls: 'mono seq' },
        { text: p.length, cls: 'num' },
        { text: p.tail_5to3 || '--', cls: 'mono tail' },
        { text: p.core_5to3, cls: 'mono core' },
        { text: fmt(p.tm_core, 1), cls: 'num' },
        { text: `${fmt(p.gc_percent, 0)}%`, cls: 'num' },
      ]),
    ));
  }

  section(box, 'Validation gates');
  const gates = result.gates || {};
  const spec = [
    ['Gate 1', 'sequence and rules', gates.gate1_sequence_and_rules, 'passed'],
    ['Gate 2', 'reaction simulation', gates.gate2_reaction_simulation, 'assessment'],
    ['Gate 3', 'target reconstruction', gates.gate3_target_reconstruction, 'verdict'],
  ];
  for (const [name, what, g, key] of spec) {
    if (!g) continue;
    const card = el('article', 'card' + (g.passed ? '' : ' blocked'));
    const h = el('header', 'card-head');
    h.appendChild(chip(g.passed ? 'pass' : 'blocked', g.passed ? 'pass' : 'fail'));
    h.appendChild(el('h3', null, `${name} — ${what}`));
    h.appendChild(el('span', 'spacer'));
    h.appendChild(el('span', 'dim', key === 'passed' ? '' : String(g[key] || '')));
    card.appendChild(h);

    for (const f of g.findings || []) {
      const row = el('div', 'finding ' + f.severity);
      row.appendChild(chip(f.severity, f.severity));
      row.appendChild(el('code', null, f.code));
      row.appendChild(el('span', null, f.detail));
      card.appendChild(row);
    }
    for (const o of g.observations || []) {
      const row = el('div', 'finding ' + (o.severity === 'blocking' ? 'hard' : o.severity === 'warning' ? 'soft' : 'info'));
      row.appendChild(chip(o.severity, o.severity === 'blocking' ? 'hard' : 'soft'));
      row.appendChild(el('code', null, o.code));
      row.appendChild(el('span', null, o.detail));
      card.appendChild(row);
    }
    if ((g.products || []).length) {
      const strip = el('div', 'bands');
      for (const p of g.products.slice(0, 10)) {
        const band = el('span', 'band' + (p.intended ? ' intended' : '') + (p.mismatches === 0 ? ' perfect' : ''),
          `${Number(p.bp).toLocaleString()} bp`);
        band.title = `${p.intended ? 'intended' : 'competing'}, ${p.mismatches} mismatch(es)`;
        strip.appendChild(band);
      }
      card.appendChild(strip);
    }
    for (const d of g.differences || []) card.appendChild(el('p', 'finding hard', d));
    for (const n of g.notes || []) card.appendChild(el('p', 'hint', n));
    box.appendChild(card);
  }

  setStatus(result.order_ready
    ? `All three gates passed (${result.status}).`
    : `${result.status}: see the gate that objected.`,
  result.order_ready ? 'ok' : 'warn');
}

function renderPairs(result) {
  const box = $('results');
  clear(box);
  const header = el('div', 'results-header');
  header.appendChild(el('h2', null, 'Candidates'));
  header.appendChild(el('p', 'hint',
    `${result.candidate_count} evaluated, ${result.gate1_passing} passed Gate 1`));
  box.appendChild(header);

  if (result.status === 'NO_FEASIBLE_CANDIDATE') {
    const warn = el('div', 'panel blocked');
    warn.appendChild(el('h3', null, 'No feasible candidate'));
    warn.appendChild(el('p', null, result.status_detail));
    box.appendChild(warn);
  }

  (result.candidates || []).forEach((c, index) => {
    const card = el('article', 'card' + (c.passes_gate1 ? '' : ' blocked'));
    const head = el('header', 'card-head');
    const tier = el('span', 'tier tier-' + TIER_LABEL[c.tier], TIER_LABEL[c.tier]);
    tier.title = TIER_NOTE[c.tier];
    head.appendChild(tier);
    head.appendChild(el('h3', null, `Candidate ${index + 1}`));
    head.appendChild(chip(c.passes_gate1 ? 'Gate 1 pass' : 'Gate 1 blocked', c.passes_gate1 ? 'pass' : 'fail'));
    if (c.requires_approval) head.appendChild(chip('exception approval required', 'warn'));
    head.appendChild(el('span', 'spacer'));
    head.appendChild(el('span', 'dim', `delta Tm ${fmt(c.delta_tm, 1)} C`));
    card.appendChild(head);

    card.appendChild(table(
      ['', 'Sequence 5′→3′', 'nt', 'Core Tm', 'GC', 'Clamp', 'Binds', 'Sites'],
      [['F', c.forward], ['R', c.reverse]].map(([label, p]) => [
        { text: label, cls: 'rowlabel' },
        { text: p.sequence_5to3, cls: 'mono seq' },
        { text: p.length, cls: 'num' },
        { text: fmt(p.tm_core, 1), cls: 'num' },
        { text: `${fmt(p.gc_percent, 0)}%`, cls: 'num' },
        { text: p.gc_clamp, cls: 'num' },
        { text: `${p.binding_start}-${p.binding_end}`, cls: 'num dim' },
        { text: p.exact_site_count, cls: 'num' },
      ]),
      'primers',
    ));

    const strip = el('div', 'bands');
    for (const p of (c.products || []).slice(0, 10)) {
      const band = el('span', 'band' + (p.intended ? ' intended' : '') + (p.mismatches === 0 ? ' perfect' : ''),
        `${Number(p.bp).toLocaleString()} bp`);
      band.title = `${p.intended ? 'intended' : 'competing'}, ${p.mismatches} mismatch(es)`;
      strip.appendChild(band);
    }
    card.appendChild(strip);

    for (const f of c.findings || []) {
      const row = el('div', 'finding ' + f.severity);
      row.appendChild(chip(f.severity, f.severity));
      row.appendChild(el('code', null, f.code));
      row.appendChild(el('span', null, f.detail));
      card.appendChild(row);
    }
    box.appendChild(card);
  });
}

function runDesign() {
  if (!state.sequence) { setStatus('Load a template first.', 'warn'); return; }
  const began = performance.now();
  const result = callEngine({
    op: 'design_pcr',
    template: state.sequence,
    topology: state.topology,
    region_start: Number($('region-start').value),
    region_end: Number($('region-end').value),
    shift: Number($('shift').value),
    max_results: Number($('max-results').value),
  });
  if (!result.ok) { setStatus(`${result.error}: ${result.detail}`, 'error'); return; }
  renderPairs(result);
  setStatus(`${result.gate1_passing} of ${result.candidate_count} passed Gate 1 (${
    Math.round(performance.now() - began)} ms).`, result.gate1_passing ? 'ok' : 'warn');
}

function checkOwnPrimers() {
  if (!state.sequence) { setStatus('Load a template first.', 'warn'); return; }
  const forward = $('own-fwd').value.trim();
  const reverse = $('own-rev').value.trim();
  if (!forward || !reverse) { setStatus('Enter both primers.', 'warn'); return; }
  const result = callEngine({
    op: 'evaluate_pair', template: state.sequence, topology: state.topology, forward, reverse,
  });
  if (!result.ok) { setStatus(`${result.error}: ${result.detail}`, 'error'); return; }
  renderPairs({
    candidates: [result.candidate],
    candidate_count: 1,
    gate1_passing: result.candidate.passes_gate1 ? 1 : 0,
  });
  setStatus('Re-checked from the sequences; being hand-entered grants no exemption.',
    result.candidate.passes_gate1 ? 'ok' : 'warn');
}

// ---------------------------------------------------------------- freeze ----

// The length of the longest PCR product in the plan.
//
// Not the product length: the molecule that comes out of the PCR is the
// amplicon, which carries the 5' tails, so an SDM amplicon is longer than the
// plasmid it circularises into by the length of its terminal repeat. Extension
// time is computed from this, and the PRD is explicit that it must be
// recalculated on the real PCR product length rather than on the final
// construct. The longest fragment sets the time, because they share a cycler
// programme.
function ampliconLength() {
  const plan = state.lastCloning && state.lastCloning.plan;
  const fragments = (plan && plan.fragments) || [];
  const longest = fragments.reduce(
    (best, f) => Math.max(best, f.amplified_bp || 0), 0,
  );
  if (longest > 0) return longest;
  if (plan && plan.product_bp) return plan.product_bp;
  return state.sequence.length;
}


// ---------------------------------------------------------------- guided ----

// The Guided Manual wizard.
//
// The plan is a plain value: rounds, each holding named operations. Undo and
// redo are a stack of whole plans, which is why they cannot leave a plan half
// changed and why re-running always gives the same molecules. The engine owns
// everything that needs to know about DNA -- it compiles each operation
// against the molecule that round actually edits, which is how a stale
// coordinate or an undecidable repeat change becomes a refusal rather than a
// silently wrong edit.
const G = {
  past: [],
  plan: { rounds: [] },
  future: [],
};

function gPush(plan) {
  if (JSON.stringify(plan) === JSON.stringify(G.plan)) return;
  G.past.push(G.plan);
  G.plan = plan;
  G.future = [];
  gRender();
}

function gClone() {
  return JSON.parse(JSON.stringify(G.plan));
}

function gUndo() {
  if (!G.past.length) { setStatus('Nothing to undo.', 'info'); return; }
  G.future.push(G.plan);
  G.plan = G.past.pop();
  gRender();
  setStatus('Undone.', 'ok');
}

function gRedo() {
  if (!G.future.length) { setStatus('Nothing to redo.', 'info'); return; }
  G.past.push(G.plan);
  G.plan = G.future.pop();
  gRender();
  setStatus('Redone.', 'ok');
}

function gAddRound() {
  const next = gClone();
  const n = next.rounds.length;
  const id = `R${n + 1}`;
  next.rounds.push({
    id,
    // A new round builds on the previous one, which is the common case; the
    // template can be changed to fork a branch.
    template: n === 0 ? 'SOURCE' : next.rounds[n - 1].id,
    ops: [],
    intent: '',
  });
  gPush(next);
}

// The fields each operation needs. Kept here rather than in markup so the
// engine's operation list and this stay side by side.
const G_FIELDS = {
  POINT_MUTATION: [
    ['at', 'Position (1-based)', 'number'],
    ['to', 'New base', 'text'],
    ['expect', 'Expect (optional)', 'text'],
  ],
  INSERTION: [
    ['at', 'Insert before (1-based)', 'number'],
    ['bases', 'Bases to insert', 'text'],
  ],
  SUBSTITUTION: [
    ['start', 'From (1-based)', 'number'],
    ['end', 'To (inclusive)', 'number'],
    ['replacement', 'New sequence', 'text'],
    ['expect', 'Expect (optional)', 'text'],
  ],
  DELETION: [
    ['start', 'From (1-based)', 'number'],
    ['end', 'To (inclusive)', 'number'],
    ['expect', 'Expect (optional)', 'text'],
  ],
  INVERSION: [
    ['start', 'From (1-based)', 'number'],
    ['end', 'To (inclusive)', 'number'],
  ],
  DOMAIN_SWAP: [
    ['start', 'From (1-based)', 'number'],
    ['end', 'To (inclusive)', 'number'],
    ['donor_source', 'Donor sequence', 'text'],
    ['donor_id', 'Donor name', 'text'],
    ['donor_start', 'Donor from (1-based)', 'number'],
    ['donor_end', 'Donor to (inclusive)', 'number'],
    ['donor_orientation', 'Orientation', 'orientation'],
  ],
  FUSION: [
    ['at', 'Join at (1-based)', 'number'],
    ['donor_source', 'Partner sequence', 'text'],
    ['donor_id', 'Partner name', 'text'],
    ['donor_start', 'Partner from (1-based)', 'number'],
    ['donor_end', 'Partner to (inclusive)', 'number'],
    ['donor_orientation', 'Orientation', 'orientation'],
    ['linker', 'Linker (optional)', 'text'],
    ['frame_start', 'Frame from (optional)', 'number'],
    ['frame_end', 'Frame to (optional)', 'number'],
  ],
  REPEAT_COPY_CHANGE: [
    ['inside', 'A position inside the array (1-based)', 'number'],
    ['target_copies', 'Copies wanted', 'number'],
  ],
  ADD_TAG: [
    ['placement', 'Placement', 'placement'],
    ['at', 'Position (internal only)', 'number'],
    ['tag', 'Tag sequence', 'text'],
    ['linker', 'Linker (optional)', 'text'],
    ['frame_start', 'Frame from (1-based)', 'number'],
    ['frame_end', 'Frame to (inclusive)', 'number'],
  ],
};

const G_OP_NOTES = {
  INVERSION: 'A region that is its own reverse complement is refused: inverting '
    + 'it would change no base.',
  REPEAT_COPY_CHANGE: 'Point at any base inside the array. If its copies are not '
    + 'identical the engine refuses, because which copies to drop would change '
    + 'the answer.',
  ADD_TAG: 'N- and C-terminal positions are worked out from the reading frame, so '
    + 'the frame is required for those. An out-of-frame tag is refused.',
  FUSION: 'Give the reading frame to have it enforced; leave it empty and the '
    + 'frame is not checked, which the result says.',
  DOMAIN_SWAP: 'The donor is a region of another molecule, taken as-is or '
    + 'reverse-complemented.',
};

function gRenderFields() {
  const kind = $('g-op-kind').value;
  const box = $('g-fields');
  clear(box);
  for (const [key, label, type] of G_FIELDS[kind] || []) {
    const field = el('div', 'field');
    const id = `g-f-${key}`;
    const labelNode = el('label', null, label);
    labelNode.setAttribute('for', id);
    field.appendChild(labelNode);
    let input;
    if (type === 'orientation') {
      input = el('select');
      for (const [value, text] of [['plus', 'as given'], ['minus', 'reverse complement']]) {
        const o = el('option', null, text);
        o.value = value;
        input.appendChild(o);
      }
    } else if (type === 'placement') {
      input = el('select');
      for (const [value, text] of [
        ['INTERNAL', 'internal'], ['N_TERMINAL', 'N-terminal'], ['C_TERMINAL', 'C-terminal'],
      ]) {
        const o = el('option', null, text);
        o.value = value;
        input.appendChild(o);
      }
    } else {
      input = el('input');
      input.type = type;
      input.spellcheck = false;
    }
    input.id = id;
    field.appendChild(input);
    box.appendChild(field);
  }
  $('g-op-note').textContent = G_OP_NOTES[kind] || '';
}

function gFieldValue(key) {
  const node = $(`g-f-${key}`);
  return node ? node.value.trim() : '';
}

// Builds the op object the engine expects. Empty optional fields are left out
// rather than sent as zero: a missing frame means "not checked", and a frame
// of 0 would be a coordinate error.
function gBuildOp() {
  const kind = $('g-op-kind').value;
  const op = { kind };
  const num = (key) => {
    const raw = gFieldValue(key);
    return raw === '' ? null : Number(raw);
  };
  const put = (key, value) => { if (value !== null && value !== '') op[key] = value; };

  if (kind === 'POINT_MUTATION') {
    put('at', num('at')); put('to', gFieldValue('to')); put('expect', gFieldValue('expect'));
  } else if (kind === 'INSERTION') {
    put('at', num('at')); put('bases', gFieldValue('bases'));
  } else if (kind === 'SUBSTITUTION') {
    put('start', num('start')); put('end', num('end'));
    put('replacement', gFieldValue('replacement')); put('expect', gFieldValue('expect'));
  } else if (kind === 'DELETION') {
    put('start', num('start')); put('end', num('end')); put('expect', gFieldValue('expect'));
  } else if (kind === 'INVERSION') {
    put('start', num('start')); put('end', num('end'));
  } else if (kind === 'DOMAIN_SWAP' || kind === 'FUSION') {
    if (kind === 'FUSION') put('at', num('at'));
    else { put('start', num('start')); put('end', num('end')); }
    op.donor = {
      source: gFieldValue('donor_source'),
      source_id: gFieldValue('donor_id') || 'donor',
      source_topology: 'linear',
      start: num('donor_start'),
      end: num('donor_end'),
      orientation: gFieldValue('donor_orientation') || 'plus',
    };
    put('linker', gFieldValue('linker'));
    const fs = num('frame_start'); const fe = num('frame_end');
    if (fs !== null && fe !== null) op.frame = { start: fs, end: fe };
  } else if (kind === 'REPEAT_COPY_CHANGE') {
    put('inside', num('inside')); put('target_copies', num('target_copies'));
  } else if (kind === 'ADD_TAG') {
    op.placement = gFieldValue('placement') || 'INTERNAL';
    if (op.placement === 'INTERNAL') put('at', num('at'));
    put('tag', gFieldValue('tag')); put('linker', gFieldValue('linker'));
    const fs = num('frame_start'); const fe = num('frame_end');
    if (fs !== null && fe !== null) op.frame = { start: fs, end: fe };
  }
  return op;
}

function gAddOp() {
  const roundId = $('g-op-round').value;
  if (!roundId) { setStatus('Add a round first.', 'warn'); return; }
  const next = gClone();
  const round = next.rounds.find((r) => r.id === roundId);
  if (!round) return;
  round.ops.push(gBuildOp());
  gPush(next);
  setStatus(`Added an edit to ${roundId}. Nothing is checked until you build.`, 'info');
}

function gDescribeOp(op) {
  switch (op.kind) {
    case 'POINT_MUTATION': return `${op.at} -> ${op.to}`;
    case 'INSERTION': return `insert ${(op.bases || '').length} bp before ${op.at}`;
    case 'SUBSTITUTION': return `${op.start}-${op.end} -> ${(op.replacement || '').length} bp`;
    case 'DELETION': return `delete ${op.start}-${op.end}`;
    case 'INVERSION': return `invert ${op.start}-${op.end}`;
    case 'DOMAIN_SWAP': return `${op.start}-${op.end} <- ${op.donor.source_id} `
      + `${op.donor.start}-${op.donor.end}`;
    case 'FUSION': return `fuse ${op.donor.source_id} at ${op.at}`;
    case 'REPEAT_COPY_CHANGE': return `array at ${op.inside} -> ${op.target_copies} copies`;
    case 'ADD_TAG': return `${op.placement} tag, ${(op.tag || '').length} bp`;
    default: return op.kind;
  }
}

function gRender() {
  const box = $('g-rounds');
  clear(box);
  $('g-history').textContent = `${G.past.length} undo, ${G.future.length} redo`;

  // Keep the round picker in step with the plan.
  const picker = $('g-op-round');
  const chosen = picker.value;
  clear(picker);
  for (const r of G.plan.rounds) {
    const o = el('option', null, r.id);
    o.value = r.id;
    picker.appendChild(o);
  }
  if (G.plan.rounds.some((r) => r.id === chosen)) picker.value = chosen;

  if (!G.plan.rounds.length) {
    box.appendChild(el('p', 'hint', 'No rounds yet. Add one, then add edits to it.'));
    return;
  }

  for (const round of G.plan.rounds) {
    const card = el('div', 'round-card');
    const head = el('div', 'row');
    head.appendChild(el('strong', 'mono', round.id));

    const tmpl = el('select');
    const sourceOption = el('option', null, 'the source plasmid');
    sourceOption.value = 'SOURCE';
    tmpl.appendChild(sourceOption);
    for (const other of G.plan.rounds) {
      if (other.id === round.id) continue;
      const o = el('option', null, `${other.id}'s product`);
      o.value = other.id;
      tmpl.appendChild(o);
    }
    tmpl.value = round.template;
    tmpl.addEventListener('change', () => {
      const next = gClone();
      next.rounds.find((r) => r.id === round.id).template = tmpl.value;
      gPush(next);
    });
    head.appendChild(el('span', 'hint', 'edits'));
    head.appendChild(tmpl);

    const intent = el('input');
    intent.type = 'text';
    intent.placeholder = 'what this round is for';
    intent.value = round.intent || '';
    intent.addEventListener('change', () => {
      const next = gClone();
      next.rounds.find((r) => r.id === round.id).intent = intent.value;
      gPush(next);
    });
    head.appendChild(intent);

    for (const [label, action] of [
      ['earlier', () => gMove(round.id, -1)],
      ['later', () => gMove(round.id, 1)],
      ['split', () => gSplit(round.id)],
      ['merge up', () => gMerge(round.id)],
      ['branch', () => gBranch(round.id)],
      ['remove', () => gRemoveRound(round.id)],
    ]) {
      const btn = el('button', 'ghost small', label);
      btn.type = 'button';
      btn.addEventListener('click', action);
      head.appendChild(btn);
    }
    card.appendChild(head);

    if (!round.ops.length) {
      card.appendChild(el('p', 'hint', 'No edits yet. A round with no edits is refused.'));
    } else {
      const rows = round.ops.map((op, i) => {
        const td = el('td');
        const btn = el('button', 'ghost small', 'remove');
        btn.type = 'button';
        btn.addEventListener('click', () => {
          const next = gClone();
          next.rounds.find((r) => r.id === round.id).ops.splice(i, 1);
          gPush(next);
        });
        td.appendChild(btn);
        return [{ text: String(i + 1), cls: 'num' }, op.kind, gDescribeOp(op), { node: td }];
      });
      card.appendChild(table(['#', 'Operation', 'As entered', ''], rows));
    }
    box.appendChild(card);
  }
}

function gMove(id, delta) {
  const next = gClone();
  const i = next.rounds.findIndex((r) => r.id === id);
  const j = i + delta;
  if (i < 0 || j < 0 || j >= next.rounds.length) return;
  const tmp = next.rounds[i];
  next.rounds[i] = next.rounds[j];
  next.rounds[j] = tmp;
  // Only the order moves. The lineage links are left exactly as they were, so
  // a move that makes the plan impossible is reported when it is built rather
  // than papered over by relinking.
  gPush(next);
}

function gSplit(id) {
  const next = gClone();
  const i = next.rounds.findIndex((r) => r.id === id);
  if (i < 0 || next.rounds[i].ops.length < 2) {
    setStatus('A round needs at least two edits to split.', 'warn');
    return;
  }
  const at = Math.ceil(next.rounds[i].ops.length / 2);
  const tail = next.rounds[i].ops.splice(at);
  const newId = `${id}b`;
  // Anything that built on the original now builds on the second half, which
  // is where the original's final product ended up.
  for (const r of next.rounds) {
    if (r.template === id) r.template = newId;
  }
  next.rounds.splice(i + 1, 0, {
    id: newId, template: id, ops: tail, intent: `split from ${id}`,
  });
  gPush(next);
}

function gMerge(id) {
  const next = gClone();
  const i = next.rounds.findIndex((r) => r.id === id);
  if (i < 0) return;
  const parentId = next.rounds[i].template;
  if (parentId === 'SOURCE') {
    setStatus(`${id} edits the source, so there is nothing above it to merge into.`, 'warn');
    return;
  }
  const siblings = next.rounds.filter((r) => r.template === parentId);
  if (siblings.length > 1) {
    setStatus(
      `${parentId} has ${siblings.length} rounds building on it, so merging one away `
      + 'would change what the others start from.',
      'warn',
    );
    return;
  }
  const parent = next.rounds.find((r) => r.id === parentId);
  parent.ops = parent.ops.concat(next.rounds[i].ops);
  for (const r of next.rounds) {
    if (r.template === id) r.template = parentId;
  }
  next.rounds.splice(i, 1);
  gPush(next);
}

function gBranch(id) {
  const next = gClone();
  let n = 1;
  let newId = `${id}-b${n}`;
  while (next.rounds.some((r) => r.id === newId)) { n += 1; newId = `${id}-b${n}`; }
  next.rounds.push({ id: newId, template: id, ops: [], intent: `branch from ${id}` });
  gPush(next);
}

function gRemoveRound(id) {
  const next = gClone();
  const i = next.rounds.findIndex((r) => r.id === id);
  if (i < 0) return;
  const parent = next.rounds[i].template;
  next.rounds.splice(i, 1);
  for (const r of next.rounds) {
    if (r.template === id) r.template = parent;
  }
  gPush(next);
}

function gRequest() {
  const request = {
    op: 'guided_plan',
    source: state.sequence,
    topology: state.topology,
    rounds: G.plan.rounds,
    include_sequences: true,
  };
  if (state.features && state.features.length) request.features = state.features;
  const target = $('target-input').value.trim();
  // The target is optional here: if the Compare panel holds one, the plan is
  // checked against it to the base.
  if (target) {
    request.target = target;
    request.target_topology = state.topology;
  }
  return request;
}

function gRun() {
  if (!state.sequence) { setStatus('Load a template first.', 'warn'); return; }
  if (!G.plan.rounds.length) { setStatus('Add a round first.', 'warn'); return; }
  const result = callEngine(gRequest());
  const box = $('g-results');
  clear(box);

  if (!result.ok) {
    setStatus(`${result.error}: ${result.detail}`, 'error');
    box.appendChild(el('p', 'blocked', `${result.error}: ${result.detail}`));
    return;
  }
  if (!result.planned) {
    // A refusal names the round, the operation and what to fix.
    setStatus(`${result.refusal}: ${result.detail}`, 'error');
    const panel = el('div', 'panel blocked');
    panel.appendChild(el('h3', null, result.refusal));
    panel.appendChild(el('p', null, result.detail));
    if (result.round) {
      panel.appendChild(el('p', 'hint',
        `Round ${result.round}, ${result.op_kind} #${(result.op_index || 0) + 1}`));
    }
    box.appendChild(panel);
    return;
  }

  state.guided = result;

  section(box, 'Rounds built');
  box.appendChild(table(
    ['Round', 'Edits', 'Input bp', 'Product bp', 'Net', 'Digest', 'Terminal'],
    result.rounds.map((r) => [
      { text: r.id, cls: 'mono' },
      r.descriptions.join('; '),
      { text: r.input_bp.toLocaleString(), cls: 'num' },
      { text: r.product_bp.toLocaleString(), cls: 'num' },
      { text: (r.net_change_bp > 0 ? '+' : '') + r.net_change_bp, cls: 'num' },
      { text: r.product_sha256.slice(0, 12), cls: 'mono dim' },
      r.terminal ? 'yes' : '',
    ]),
  ));

  const warnings = result.rounds.flatMap((r) => r.warnings.map((w) => [r.id, w]));
  const hits = result.rounds.flatMap((r) => r.protected_hits.map((h) => [r.id, h]));
  if (warnings.length || hits.length) {
    section(box, 'Worth checking');
    box.appendChild(table(['Round', 'Note'], [
      ...hits.map(([id, h]) => [{ text: id, cls: 'mono' }, { text: h, cls: 'warn' }]),
      ...warnings.map(([id, w]) => [{ text: id, cls: 'mono' }, w]),
    ]));
  }

  if (result.checkpoints.length) {
    section(box, `Branches (${result.checkpoints.length})`);
    box.appendChild(table(
      ['Branch', 'Product bp', 'Digest', 'Checkpoint'],
      result.checkpoints.map((c) => [
        { text: c.round_id, cls: 'mono' },
        { text: c.product_bp.toLocaleString(), cls: 'num' },
        { text: c.product_sha256.slice(0, 12), cls: 'mono dim' },
        { text: c.reason, cls: 'warn' },
      ]),
    ));
  }

  if (result.target) {
    section(box, 'Against the target');
    const panel = el('p', result.target.matched ? 'hint' : 'blocked');
    panel.textContent = result.target.detail;
    box.appendChild(panel);
  }

  if (result.single_product) {
    section(box, 'Final molecule');
    const summary = el('div', 'summary');
    summary.appendChild(chip(`${result.final_bp.toLocaleString()} bp`, 'ok'));
    summary.appendChild(chip(result.final_topology, ''));
    box.appendChild(summary);
    const confirm = el('button', 'primary', 'Confirm and use as the target');
    confirm.type = 'button';
    confirm.addEventListener('click', () => {
      // The engine derived this molecule; using it as the target is the
      // researcher confirming it, which is the step the PRD reserves to them.
      $('target-input').value = result.final_product;
      setStatus(
        'Confirmed. It is now the target in the Compare panel, so the three gates '
        + 'will check the design against it.',
        'ok',
      );
    });
    box.appendChild(confirm);
  }

  for (const note of result.notes || []) {
    box.appendChild(el('p', 'hint', note));
  }

  setStatus(
    `Built ${result.rounds.length} round(s). `
    + (result.single_product
      ? 'Confirm the final molecule before designing primers.'
      : `${result.checkpoints.length} branches, so there is no single final molecule.`),
    'ok',
  );
}

// ------------------------------------------------------ strategy ranking ----

// The shelf holds designs the researcher configured, each captured verbatim
// from the form. Nothing is synthesised to fill a comparison: a strategy the
// engine invented would need an enzyme, a cut site or a donor it had no basis
// for, and a comparison against a design nobody could run is worse than no
// comparison.
function shelfAdd() {
  if (!state.sequence) { setStatus('Load a template first.', 'warn'); return; }
  const request = cloningRequest('design_cloning');
  const method = request.method;
  // The id is what every answer refers to, so it has to be readable and
  // unique without the researcher having to name it.
  let n = 1;
  let id = `${method}-${n}`;
  while (state.shelf.some((s) => s.id === id)) { n += 1; id = `${method}-${n}`; }
  const entry = Object.assign({}, request, { id, rounds: 1 });
  delete entry.op;
  state.shelf.push(entry);
  renderShelf();
  setStatus(`Captured ${id}. ${state.shelf.length} design(s) in the comparison.`, 'ok');
}

function shelfClear() {
  state.shelf = [];
  clear($('rank-results'));
  renderShelf();
  setStatus('Comparison cleared.', 'info');
}

function describeShelfEntry(entry) {
  if (entry.method === 'SDM') {
    const e = (entry.edits && entry.edits[0]) || {};
    return `edit ${e.start}, ${e.length} bp -> ${e.replacement || '(deletion)'}, `
      + `${entry.sdm_overlap_bp} bp overlap`;
  }
  if (entry.method === 'INFUSION') {
    const how = entry.vector_linearization === 'RE_DIGEST'
      ? `${entry.enzyme} at ${entry.cut_at}`
      : `inverse PCR removing ${entry.removed_start}-${entry.removed_end}`;
    return `${(entry.inserts || []).length} insert(s), backbone opened by ${how}`;
  }
  return `removes ${entry.removed_start}-${entry.removed_end}`
    + (entry.recircularization ? ', closed by In-Fusion overlap' : ', linear product');
}

// Loads a captured strategy back into the form.
//
// Freezing takes the design the form holds, not the one the ranking liked, and
// that is the right way round: the researcher chooses. But without this the
// ranking would name a winner the researcher then had to reconfigure by hand,
// and a mis-typed re-entry would freeze a design the comparison never measured.
function shelfApply(entry) {
  $('mode').value = 'cloning';
  switchMode();
  $('method').value = entry.method;
  switchMethod();

  if (entry.method === 'SDM') {
    const e = (entry.edits && entry.edits[0]) || {};
    $('edit-start').value = e.start;
    $('edit-length').value = e.length;
    $('edit-replacement').value = e.replacement || '';
    $('sdm-overlap').value = entry.sdm_overlap_bp;
  } else if (entry.method === 'INFUSION') {
    $('linearization').value = entry.vector_linearization;
    switchLinearization();
    if (entry.vector_linearization === 'RE_DIGEST') {
      $('enzyme').value = entry.enzyme;
      $('cut-at').value = entry.cut_at;
    } else {
      $('removed-start').value = entry.removed_start;
      $('removed-end').value = entry.removed_end;
    }
    state.insertCount = (entry.inserts || []).length || 1;
    renderInserts();
    (entry.inserts || []).forEach((ins, i) => {
      $(`ins-src-${i}`).value = ins.source;
      $(`ins-start-${i}`).value = ins.start;
      $(`ins-end-${i}`).value = ins.end;
      $(`ins-dir-${i}`).value = ins.orientation;
    });
  } else {
    $('inv-start').value = entry.removed_start;
    $('inv-end').value = entry.removed_end;
    $('inv-circular').value = entry.want_circular_product ? 'circular' : 'linear';
    $('inv-route').value = entry.recircularization ? 'IN_FUSION_OVERLAP' : 'NONE';
  }
  runCloning();
  setStatus(
    `${entry.id} is loaded into the form. Freezing uses the form, so this is now `
    + 'the design that would be frozen.',
    'ok',
  );
}

function renderShelf() {
  const box = $('shelf');
  clear(box);
  if (!state.shelf.length) {
    box.appendChild(el('p', 'hint', 'Nothing captured yet.'));
    return;
  }
  const rows = state.shelf.map((entry, i) => {
    const td = el('td');
    const use = el('button', 'ghost small', 'load into form');
    use.type = 'button';
    use.addEventListener('click', () => shelfApply(entry));
    td.appendChild(use);
    const btn = el('button', 'ghost small', 'remove');
    btn.type = 'button';
    btn.addEventListener('click', () => {
      state.shelf.splice(i, 1);
      clear($('rank-results'));
      renderShelf();
    });
    td.appendChild(btn);
    return [
      { text: entry.id, cls: 'mono' },
      entry.method,
      describeShelfEntry(entry),
      { node: td },
    ];
  });
  box.appendChild(table(['ID', 'Method', 'As configured', ''], rows));
  box.appendChild(el('p', 'hint',
    'Freezing uses whatever the form holds, not whichever strategy the ranking '
    + 'preferred. Load the one you chose into the form before freezing.'));
}

function priceProfile() {
  const currency = $('price-currency').value.trim();
  // No currency means no prices. A bare number is not money, and the engine
  // would rather rank by a declared proxy than by an unlabelled figure.
  if (!currency) return null;
  return {
    currency,
    per_synthetic_bp: Number($('price-synth').value) || 0,
    per_oligo_base: Number($('price-base').value) || 0,
    per_oligo_fixed: Number($('price-oligo').value) || 0,
    per_pcr_reaction: Number($('price-pcr').value) || 0,
  };
}

function rankRequest() {
  const request = {
    op: 'rank_strategies',
    strategies: state.shelf,
    mode: $('rank-mode').value,
  };
  const objective = $('rank-objective').value;
  if (objective) request.objective = objective;
  const prices = priceProfile();
  if (prices) request.cost_profile = prices;
  return request;
}

const AXIS_SHORT = ['risk', 'PCRs', 'frags', 'longest bp', 'synth bp', 'oligo nt', 'reads', 'steps'];

function runRank() {
  if (state.shelf.length < 1) {
    setStatus('Capture at least one design first.', 'warn');
    return;
  }
  const result = callEngine(rankRequest());
  const box = $('rank-results');
  clear(box);
  if (!result.ok) {
    setStatus(`${result.error}: ${result.detail}`, 'error');
    box.appendChild(el('p', 'blocked', `${result.error}: ${result.detail}`));
    return;
  }
  state.lastRanking = result;

  const feasible = result.feasible || [];
  const excluded = result.excluded || [];
  const front = result.pareto_front || [];

  // Answers first: a Pareto front is not an answer at the bench.
  const recs = result.recommendations || [];
  if (recs.length) {
    section(box, 'Answers');
    box.appendChild(table(
      ['Question', 'Answer', '', 'Tied with', 'Why', 'What it gives up', 'Ranked by'],
      recs.map((r) => [
        r.question,
        { text: r.candidate_id, cls: 'mono' },
        { node: (() => {
          const td = el('td');
          const entry = state.shelf.find((s) => s.id === r.candidate_id);
          if (entry) {
            const btn = el('button', 'ghost small', 'load into form');
            btn.type = 'button';
            btn.addEventListener('click', () => shelfApply(entry));
            td.appendChild(btn);
          }
          return td;
        })() },
        // A tie broken by name is not a preference the measurement expressed.
        r.tied
          ? { text: `${r.tied_with.join(', ')} (name broke the tie)`, cls: 'warn' }
          : { text: 'nothing', cls: 'dim' },
        r.because.join('; '),
        r.tradeoffs.length ? r.tradeoffs.join('; ') : 'nothing on the measured axes',
        { text: r.proxy || 'the thing asked for', cls: r.proxy ? 'warn' : 'dim' },
      ]),
    ));
  }

  if (feasible.length) {
    section(box, `Measured (${feasible.length} feasible)`);
    const headers = ['Strategy', 'Method', 'Status'].concat(AXIS_SHORT, ['grade', 'cost']);
    box.appendChild(table(headers, feasible.map((c) => {
      const onFront = front.includes(c.id);
      const row = [
        { text: c.id, cls: 'mono' },
        c.method,
        { text: onFront ? 'Pareto front' : 'dominated', cls: onFront ? 'ok' : 'dim' },
      ];
      for (const value of c.metrics.axes) row.push({ text: value.toLocaleString(), cls: 'num' });
      row.push(TIER_LABEL[c.tier] || c.tier);
      row.push(c.cost ? `${c.cost.total.toLocaleString()} ${c.cost.currency}` : 'not priced');
      return row;
    })));
    const axisNote = el('p', 'hint');
    axisNote.textContent = 'Axes: ' + (result.axis_names || []).join(', ')
      + '. A strategy on the Pareto front is not beaten on every axis at once; it '
      + 'is not "the best", because the axes trade against each other.';
    box.appendChild(axisNote);
  }

  if (excluded.length) {
    section(box, `Excluded (${excluded.length})`);
    const rows = [];
    for (const c of excluded) {
      for (const reason of c.exclusions) {
        rows.push([{ text: c.id, cls: 'mono' }, c.method, { text: reason, cls: 'warn' }]);
      }
    }
    box.appendChild(table(['Strategy', 'Method', 'Why it cannot be used'], rows));
    box.appendChild(el('p', 'hint',
      'An excluded strategy failed a hard constraint. It was not scored down and '
      + 'left in the running, and nothing above recommends it.'));
  }

  // Each answer has to be arguable, so show the detail behind the candidates.
  if (feasible.length) {
    section(box, 'Detail');
    for (const c of feasible) {
      const d = el('details');
      const summary = el('summary', null, `${c.id} - ${c.product_summary}`);
      d.appendChild(summary);
      for (const [title, items] of [
        ['What changes', c.edits],
        ['Where the primers bind', c.primer_sites],
        ['Build and QC', c.build_and_qc],
        ['Notes', c.notes],
      ]) {
        if (!items || !items.length) continue;
        d.appendChild(el('h4', null, title));
        const ul = el('ul');
        for (const item of items) ul.appendChild(el('li', null, item));
        d.appendChild(ul);
      }
      box.appendChild(d);
    }
  }

  for (const note of result.notes || []) {
    box.appendChild(el('p', 'hint', note));
  }

  const picked = recs.length
    ? ` Best for "${recs[0].question}": ${recs[0].candidate_id}`
      + (recs[0].tied ? ' (tied).' : '.')
    : '';
  setStatus(
    `Ranked ${feasible.length} feasible, ${excluded.length} excluded.${picked}`,
    'ok',
  );
}

function freezeRequest(op) {
  const request = cloningRequest(op);
  Object.assign(request, {
    design_id: $('design-id').value,
    project_id: $('project-id').value,
    revision: Number($('revision').value),
    experiment_date_local: $('exp-date').value,
    subject: $('subject').value,
    owner: $('owner').value,
    reactions: [{
      id: 'PCR-1',
      polymerase: $('polymerase').value,
      sku_confirmed: $('sku-confirmed').value === 'yes',
      amplicon_bp: ampliconLength(),
      cycle_profile: $('method').value === 'SDM' ? 'SDM' : 'GENERAL',
      extension: $('extension').value,
      template_ul: Number($('template-ul').value),
      reactions: Number($('n-reactions').value),
    }],
  });
  // The captured comparison travels with the export, so sheet 12 carries the
  // same measurement that was shown here rather than a second one. The mode,
  // objective and prices have to go with it: sending the strategies alone
  // made the workbook recompute an unpriced ranking and print "not priced"
  // under a comparison the screen had shown in won.
  if (state.shelf.length) {
    request.strategies = state.shelf;
    request.mode = $('rank-mode').value;
    const objective = $('rank-objective').value;
    if (objective) request.objective = objective;
    const prices = priceProfile();
    if (prices) request.cost_profile = prices;
  }
  const primerStock = $('primer-stock').value;
  const templateStock = $('template-stock').value;
  // An empty box means unknown, which the engine reports rather than guesses.
  if (primerStock !== '') request.reactions[0].primer_stock_um = Number(primerStock);
  if (templateStock !== '') request.reactions[0].template_stock_ng_per_ul = Number(templateStock);
  return request;
}

function runFreeze() {
  if (!state.sequence) { setStatus('Load a template first.', 'warn'); return; }
  const result = callEngine(freezeRequest('freeze_design'));
  const box = $('freeze-results');
  clear(box);
  if (!result.ok) { setStatus(`${result.error}: ${result.detail}`, 'error'); return; }

  if (!result.frozen) {
    state.snapshot = null;
    $('add-to-library').disabled = true;
    const card = el('div', 'panel blocked');
    card.appendChild(el('h3', null, `Not frozen: ${result.refusal}`));
    card.appendChild(el('p', null, result.detail));
    for (const f of result.failures || []) card.appendChild(el('p', 'finding hard', f));
    box.appendChild(card);
    setStatus(`Freeze refused: ${result.refusal}`, 'error');
    return;
  }

  const snap = result.snapshot;
  state.snapshot = snap;
  $('add-to-library').disabled = !state.library;

  const head = el('div', 'results-header');
  head.appendChild(el('h2', null, 'Frozen'));
  head.appendChild(chip(snap.status, snap.wet_lab_ready ? 'pass' : 'warn'));
  box.appendChild(head);

  box.appendChild(table(
    ['Field', 'Value'],
    [
      ['Design', `${snap.design_id} rev ${snap.revision}`],
      ['Method', snap.method],
      ['Product', `${Number(snap.product_bp).toLocaleString()} bp ${snap.product_topology}`],
      ['Gate 1', snap.gate1], ['Gate 2', snap.gate2], ['Gate 3', snap.gate3],
      ['Snapshot SHA-256', { text: snap.snapshot_sha256, cls: 'mono seq' }],
    ],
  ));

  section(box, 'Primers to order');
  box.appendChild(table(
    ['ID', 'Sequence 5′→3′', 'nt', 'Core Tm'],
    (snap.primers || []).map((p) => [
      { text: p.id, cls: 'mono' },
      { text: p.sequence_5to3, cls: 'mono seq' },
      { text: p.length, cls: 'num' },
      { text: fmt(p.tm_core, 1), cls: 'num' },
    ]),
  ));

  for (const r of snap.reactions || []) {
    section(box, `Reaction ${r.id} — ${Number(r.total_ul)} µL`);
    box.appendChild(table(
      ['Component', 'µL', 'Stock', 'Final'],
      (r.components || []).map((c) => [
        c.name, { text: c.volume_ul, cls: 'num' },
        c.stock || 'unknown',
        { text: c.final || 'UNKNOWN', cls: c.final ? '' : 'dim' },
      ]),
    ));
    if ((r.thermal || []).length) {
      box.appendChild(table(
        ['Step', '°C', 'Seconds', 'Cycles'],
        r.thermal.map((t) => [
          t.name, { text: t.temperature_c, cls: 'num' },
          { text: t.seconds, cls: 'num' }, { text: t.cycles, cls: 'num' },
        ]),
      ));
    }
    for (const m of r.missing || []) box.appendChild(el('p', 'finding soft', m));
    for (const w of r.warnings || []) box.appendChild(el('p', 'hint', w));
  }

  setStatus(snap.wet_lab_ready
    ? 'Frozen. Primer sequences are fixed; confirm reagents at the bench.'
    : 'Frozen with a protocol hold: oligos are orderable, the protocol is not ready.',
  snap.wet_lab_ready ? 'ok' : 'warn');
}

// Hands the file to the browser's download path. A Blob URL is same-origin
// and never leaves the machine.
function download(bytes, filename, mime) {
  const blob = new Blob([bytes], { type: mime });
  const url = URL.createObjectURL(blob);
  const a = el('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  // Released on the next tick so the click has started the save.
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function runExport() {
  if (!state.sequence) { setStatus('Load a template first.', 'warn'); return; }
  const result = callEngine(freezeRequest('export_workbook'));
  if (!result.ok) { setStatus(`${result.error}: ${result.detail}`, 'error'); return; }
  download(decodeBase64(result.base64), result.filename,
    'application/vnd.openxmlformats-officedocument.spreadsheetml.sheet');
  setStatus(result.kind === 'FROZEN'
    ? `Saved ${result.filename} (${result.bytes.toLocaleString()} bytes). It contains your primer sequences: keep it where the rest of your confidential data lives.`
    : `Saved ${result.filename} as a DRAFT, marked not for order.`,
  result.kind === 'FROZEN' ? 'ok' : 'warn');
}

// --------------------------------------------------------------- library ----

function showLibrary() {
  const box = $('library-summary');
  clear(box);
  if (!state.library) { box.hidden = true; return; }
  box.hidden = false;
  const s = librarySummary(state.library);
  box.appendChild(el('span', null, `${s.designs} design(s)`));
  box.appendChild(el('span', null, `${s.oligos} oligo(s) on record`));
  $('save-library').disabled = false;
  $('lookup-btn').disabled = false;
  $('add-to-library').disabled = !state.snapshot;
}

async function newLibrary() {
  const pass = $('passphrase').value;
  if (pass.length < 8) { setStatus('Choose a passphrase of at least 8 characters.', 'warn'); return; }
  state.library = emptyLibrary();
  state.libraryPassphrase = pass;
  showLibrary();
  setStatus('Empty library created in memory. Nothing is on disk until you save it.', 'ok');
}

async function openLibraryFile(event) {
  const file = event.target.files && event.target.files[0];
  if (!file) return;
  const pass = $('passphrase').value;
  if (!pass) { setStatus('Enter the passphrase before opening the file.', 'warn'); event.target.value = ''; return; }
  try {
    const bytes = new Uint8Array(await file.arrayBuffer());
    state.library = await openLibrary(bytes, pass);
    state.libraryPassphrase = pass;
    showLibrary();
    setStatus(`Opened ${file.name}. Decrypted in this tab only.`, 'ok');
  } catch (err) {
    setStatus(err.message, 'error');
  }
  event.target.value = '';
}

async function saveLibrary() {
  if (!state.library) return;
  try {
    const bytes = await sealLibrary(state.library, state.libraryPassphrase);
    download(bytes, 'primer-library.pdlib', 'application/octet-stream');
    setStatus('Library saved, encrypted. Back it up: the passphrase cannot be recovered.', 'ok');
  } catch (err) {
    setStatus(err.message, 'error');
  }
}

function addFrozenToLibrary() {
  if (!state.library || !state.snapshot) return;
  recordFrozenDesign(state.library, state.snapshot, $('exp-date').value);
  showLibrary();
  setStatus('Added to the library in memory. Press save to write it to disk.', 'ok');
}

function lookupOligo() {
  if (!state.library) return;
  const box = $('library-results');
  clear(box);
  const hit = findOrder(state.library, $('lookup-seq').value);
  if (!hit) {
    box.appendChild(el('p', 'finding info', 'Not in the library: this oligo has not been ordered.'));
    return;
  }
  box.appendChild(el('p', 'finding ok',
    `Already ordered as ${hit.primer_id}, first on ${hit.first_ordered_local || 'an unrecorded date'}.`));
  box.appendChild(table(
    ['Design', 'Revision', 'Used as'],
    hit.used_by.map((u) => [u.design_id, { text: u.revision, cls: 'num' }, u.primer_id]),
  ));
}

// ----------------------------------------------------------------- wiring ---

function switchTab(event) {
  const button = event.target.closest('.tab');
  if (!button) return;
  for (const t of document.querySelectorAll('.tab')) t.classList.toggle('active', t === button);
  for (const p of document.querySelectorAll('section.panel')) {
    if (p.id.startsWith('panel-')) p.hidden = p.id !== button.dataset.panel;
  }
}

function loadFile(event) {
  const file = event.target.files && event.target.files[0];
  if (!file) return;
  const reader = new FileReader();
  reader.onload = () => {
    $('seq-input').value = String(reader.result || '');
    $('topology').value = 'auto';
    readSequence();
  };
  reader.onerror = () => setStatus('Could not read that file.', 'error');
  reader.readAsText(file);
  event.target.value = '';
}

function wire() {
  $('tabs').addEventListener('click', switchTab);
  $('load-btn').addEventListener('click', readSequence);
  $('demo-btn').addEventListener('click', loadDemo);
  $('file-input').addEventListener('change', loadFile);
  $('compare-btn').addEventListener('click', runCompare);
  $('mode').addEventListener('change', switchMode);
  $('method').addEventListener('change', switchMethod);
  $('linearization').addEventListener('change', switchLinearization);
  $('add-insert').addEventListener('click', () => {
    if (state.insertCount < 3) { state.insertCount += 1; renderInserts(); }
    else setStatus('One round takes at most three inserts; split the rest across rounds.', 'warn');
  });
  $('remove-insert').addEventListener('click', () => {
    if (state.insertCount > 1) { state.insertCount -= 1; renderInserts(); }
  });
  $('design-btn').addEventListener('click', runDesign);
  $('clone-btn').addEventListener('click', runCloning);
  $('shelf-add').addEventListener('click', shelfAdd);
  $('shelf-clear').addEventListener('click', shelfClear);
  $('rank-btn').addEventListener('click', runRank);
  $('g-add-round').addEventListener('click', gAddRound);
  $('g-undo').addEventListener('click', gUndo);
  $('g-redo').addEventListener('click', gRedo);
  $('g-add-op').addEventListener('click', gAddOp);
  $('g-op-kind').addEventListener('change', gRenderFields);
  $('g-run').addEventListener('click', gRun);
  $('check-btn').addEventListener('click', checkOwnPrimers);
  $('freeze-btn').addEventListener('click', runFreeze);
  $('export-btn').addEventListener('click', runExport);
  $('new-library').addEventListener('click', newLibrary);
  $('library-file').addEventListener('change', openLibraryFile);
  $('save-library').addEventListener('click', saveLibrary);
  $('add-to-library').addEventListener('click', addFrozenToLibrary);
  $('lookup-btn').addEventListener('click', lookupOligo);
  $('theme-toggle').addEventListener('click', () => {
    const root = document.documentElement;
    const next = root.dataset.theme === 'dark' ? 'light' : 'dark';
    root.dataset.theme = next;
    try { localStorage.setItem('pd-theme', next); } catch (e) { /* private window */ }
  });
}

async function main() {
  try {
    const theme = localStorage.getItem('pd-theme');
    if (theme) document.documentElement.dataset.theme = theme;
  } catch (e) { /* storage unavailable; follow the system theme */ }

  wire();
  renderInserts();
  renderShelf();
  gRenderFields();
  gRender();
  switchMode();
  switchMethod();
  switchLinearization();

  try {
    await loadEngine();
  } catch (err) {
    setStatus(`Engine failed to load: ${err.message}`, 'error');
    return;
  }
  const v = callEngine({ op: 'version' });
  $('engine-version').textContent = `engine ${v.engine_version} · rules ${v.ruleset_version}`;
  setStatus('Offline engine ready. No network capability is present.', 'ok');
}

document.addEventListener('DOMContentLoaded', main);
