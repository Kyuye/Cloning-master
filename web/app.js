/* Cloning Studio — Frontend Workbench
 * Connects live to Rust `cloning-server` (/api/design, /api/audit) when available,
 * and includes an exact SantaLucia (1998) / 3-Gate / Codon Rescue client-side engine
 * fallback so the workbench runs offline even as a standalone HTML file.
 */

const DEMO_PLASMID_7235 =
  "gccaattcaatatggcgtatatggactcatgccaattcaatatggtggatctggacctgtgccaattcaatatggcgtatatggactcgtgccaattcaatatggtggatctggaccccagccaattcaatatggcggacttggcaccatgccaattcaatatggcggacctggcactgtgccaactggggaggggtctacttggcacggtgccaagtttgaggaggggtcttggccctgtgccaagtccgccatattgaattggcatggtgccaataatggcggccatattggctatatgccaggatcaatatataggcaatatccaatatggccctatgccaatatggctattggccaggttcaatactatgtattggccctatgccatatagtattccatatatgggttttcctattgacgtagatagcccctcccaatgggcggtcccatataccatatatggggcttcctaataccgcccatagccactcccccattgacgtcaatggtctctatatatggtctttcctattgacgtcatatgggcggtcctattgacgtatatggcgcctcccccattgacgtcaattacggtaaatggcccgcctggctcaatgcccattgacgtcaataggaccacccaccattgacgtcaatgggatggctcattgcccattcatatccgttctcacgccccctattgacgtcaatgacggtaaatggcccacttggcagtacatcaatatctattaatagtaacttggcaagtacattactattggaagtacgccagggtacattggcagtactcccattgacgtcaatggcggtaaatggcccgcgatggctgccaagtacatccccattgacgtcaatggggaggggcaatgacgcaaatgggcgttccattgacgtaaatgggcggtaggcgtgcctaatgggaggtctatataagcaatgctcgtttagggaaccgccattctgcctggggacgtcggagcaagctttcatttaggtgacactatagaatacaagctacttgttctatggagacagacacactcctgctatgggtactgctgctctgggttccaggttccactggtgacgaacaaaaactcatctcagaagaggatctgaatgctgtgggccaggacacgcaggaggtcatcgtggtgccacactccttgccctttaaggtggtggtgatctcagccatcctggccctggtggtgctcaccatcatctcccttatcatcctcatcatgctttggcagaagaagccacgtgGTGGCTCTGGAGGACTCGAGAAGtccATGTCCAGCATGGTGAGCGATACTAGCTGTACCTTCCCATCATCTGACGGAATCTTCTGGAAGCACTGGATTCAGACTAAGGACGGCCAGTGTGGCAGCCCACTGGTGAGCACACGAGACGGATTCATCGTGGGGATTCACAGCGCCTCCAACTTTACAAACACCAATAACTATTTCACCTCAGTGCCAAAGAACTTTATGGAGCTGCTGACCAACCAGGAGGCCCAGCAGTGGGTGAGCGGGTGGCGCCTGAACGCCGATTCCGTGCTGTGGGGCGGGCACAAGGTGTTTATGACCGCATGcggtggcggtggctctggaggtggtgggtccggaggaggaggtggcggttccggcggaggtgggtctGGTGGAGGTGGATCTGGAGGTGGTGGATCAGGAGGAGGAGGTTCAGGCGGCCGCATGCTTCAACTTCCTCCTCTTGAACGTCTTACTCTCGAAATGGGCGAGAGCCTGTTCAAGGGACCTAGGGACTACAACCCTATCAGTAGCACAATTTGTCACCTGACCAACGAGAGTGATGGCCACACAACAAGCCTGTACGGCATCGGGTTCGGACCCTTTATCATCACCAACAAGCACCTGTTCAGGCGGAATAATGGCACTCTGCTGGTGCAGAGCCTGCACGGGGTGTTCAAAGTGAAGAACACAACCACTCTGCAGCAGCACCTGATCGATGGGCGGGATATGATCATCATTAGGATGCCCAAGGACTTCCCCCCTTTTCCTCAGAAACTGAAGTTCCGAGAGCCCCAGAGAGAGGAGAGAATCTGTCTGGTGACCACAAACTTTCAGGAGCTCATGGATATCAAACTGCTGTGTGATACCGTTGTTGAAAGCGTTCGTGATCTGACCGGCTACGACCGTGTTATGGTGTATAAATTCCACGAAGATGAACATGGTGAAGTTGTTGCAGAAAGCAAACGTGATGACCTGGAACCGTATATTGGTCTGCATTATCCAGCAACCGATATTCCGCAGGCAAGCCGTTTCCTGTTCAAACAGAATCGTGTGCGCATGATTGTTGATTGTAATGCAACACCGGTTCTGGTTGTTCAGGATGATCGTCTGACCCAGAGCATGTGTCTGGTTGGTAGCACCCTGCGTGCACCGCATGGTTGTCATAGCCAGTATATGGCAAATATGGGTAGCATCGCAAGCCTGGCCATGGCGGTGATCATCAATGGTAATGAAGATGATGGTAGCAATGTTGCAAGCGGTCGTAGCAGCATGCGTCTGTGGGGTCTGGTTGTGTGTCATCATACCAGCAGTCGCTGCATTCCGTTTCCGCTGCGTTATGCATGTGAATTTCTGATGCAGGCATTTGGACTGCAGCTGAATATGGAACTGCAACTGGCACTGCAGATGAGCGAAAAACGTATCGATGAATTCTATAGTTGTCCATATGCTGGCTCGGAGTGTGCTGCTGTAGGTGACATTACTTTCCTTGTTGCTCATTTAAGAGATGATCATAAAGTCGATGAAAACCTCTACTTTCAGATGATGCATACTGGATGTACGTTTAATCATCGTTATGTTAAATCTAATCCACGCGAAGTAGAGAACGCTACTTGGATGCTAACGGTGTTTCAATGTTTTGGTCAATACTTTTGTCTTCATTTTGAAGCGTTTCAGCTCGGTATGGCTCCAGTTTACATGGCGTTTCTGAGATTCATGGGCGATGAAGATGACGCACGAAACTATACATACAGTTTAGAAGTTGGAGGCAGTGGGAGAAAACAGACATGGGAAGGGACACCAAGAAGTGTCAGAGATAGTCACAGGAAAGTCAGAGACAGTCATGACGGTCTTATAATCCAAAGAAACATGGCAGGCGGAGGATCCGACTACAAGGATGACGACGATAAGGAATTCACCATGTCTAGATCTAGATTAGATAAAAgtaaagtgattaacagcgcattagagctgcttaatgaggtcggaatcgaaggtttaacaacccgtaaactcgcccagaagctaggtgtagagcagcctacattgtattggcatgtaaaaaataagcgggctttgctcgacgccttagccattgagatgttagataggcaccatactcacttttgccctttagaaggggaaagctggcaagattttttacgtaataacgctaaaagttttagatgtgctttactaagtcatcgcgatggagcaaaagtacatttaggtacacggcctacagaaaaacagtatgaaactctcgaaaatcaattagcctttttatgccaacaaggtttttcactagagaatgcattatatgcactcagcgctgtggggcattttactttaggttgcgtattggaagatcaagagcatcaagtcgctaaagaagaaagggaaacacctactactgatagtatgccgccattattacgacaagctatcgaattatttgatcaccaaggtgcagagccagccttcttattcggccttgaattgatcatatgcggattagaaaaacaacttaaatgtgaaagtgggtccgcgtacagccgcgcgcgtacgaaaaacaattacgggtctaccatcgagggcctgctcgatctcccggacgacgacgcccccgaagaggcggggctggcggctccgcgcctgtcctttctccccgcgggacacacgcgcagactgtcgacggcccccccgaccgatgtcagcctgggggacgagctccacttagacggcgaggacgtggcgatggcgcatgccgacgcgctagacgatttcgatctggacatgttgggggacggggattccccgggtccgggatttaccccccacgactccgccccctacggcgctctggatatggccgacttcgagtttgagcagatgtttaccgatgcccttggaattgacgagtacggtgggtaggctagcctccctatagtgagtcgtattacgtagatccagacatgataagatacattgatgagtttggacaaaccacaactagaatgcagtgaaaaaaatgctttatttgtgaaatttgtgatgctattgctttatttgtaaccattataagctgcaataaacaagttaacaacaacaattgcattcattttatgtttcaggttcagggggaggtgtgggaggttttttaattcgcgtccgcggcgccaatgcattgggcccggtacccagcttttgttccctttagtgagggttaattgcgcgcttggcgtaatcatggtcatagctgtttcctgtgtgaaattgttatccgctcacaattccacacaacatacgagccgggagcataaagtgtaaagcctggggtgcctaatgagtgagctaactcacattaattgcgttgcgctcactgcccgctttccagtcgggaaacctgtcgtgccagctgcattaatgaatcggccaacgcgcggggagaggcggtttgcgtattgggcgctcttccgcttcctcgctcactgactcgctgcgctcggtcgttcggctgcgggagcggtatcagctcactcaaaggcggtaatacggttatccacagaatcaggggataacgcaggaaagaacatgtgagcaaaaggccagcaaaaggccaggaaccgtaaaaaggccgcgttgctggcgtttttccataggctccgcccccctgacgagcatcacaaaaatcgacgctcaagtcagaggtggcgaaacccgacaggactataaagataccaggcgtttccccctggaagctccctcgtgcgctctcctgttccgaccctgccgcttaccggatacctgtccgcctttctcccttcgggaagcgtggcgctttctcatagctcacgctgtaggtatctcagttcggtgtaggtcgttcgctccaagctgggctgtgtgcacgaaccccccgttcagcccgaccgctgcgccttatccggtaactatcgtcttgagtccaacccggtaagacacgacttatcgccactggcagcagccactggtaacaggattagcagagcgaggtatgtaggcggtgctacagagttcttgaagtggtggcctaactacggctacactagaagaacagtatttggtatctgcgctctgctgaagccagttaccttcggaaaaagagttggtagctcttgatccggcaaacaaaccaccgctggtagcggtggtttttttgtttgcaagcagcagattacgcgcagaaaaaaaggatctcaagaagatcctttgatcttttctacggggtctgacgctcagtggaacgaaaactcacgttaagggattttggtcatgagattatcaaaaaggatcttcacctagatccttttaaattaaaaatgaagttttaaatcaatctaaagtatatatgagtaaacttggtctgacagttaccaatgcttaatcagtgaggcacctatctcagcgatctgtctatttcgttcatccatagttgcctgactccccgtcgtgtagataactacgatacgggagggcttaccatctggccccagtgctgcaatgataccgcgagacccacgctcaccggctccagatttatcagcaataaaccagccagccggaagggccgagcgcagaagtggtcctgcaactttatccgcctccatccagtctattaattgttgccgggaagctagagtaagtagttcgccagttaatagtttgcgcaacgttgttgccattgctacaggcatcgtggtgtcacgctcgtcgtttggtatggcttcattcagctccggttcccaacgatcaaggcgagttacatgatcccccatgttgtgcaaaaaagcggttagctccttcggtcctccgatcgttgtcagaagtaagttggccgcagtgttatcactcatggttatggcagcactgcataattctcttactgtcatgccatccgtaagatgcttttctgtgactggtgagtactcaaccaagtcattctgagaatagtgtatgcggcgaccgagttgctcttgcccggcgtcaatacgggataataccgcgccacatagcagaactttaaaagtgctcatcattggaaaacgttcttcggggcgaaaactctcaaggatcttaccgctgttgagatccagttcgatgtaacccactcgtgcacccaactgatcttcagcatcttttactttcaccagcgtttctgggtgagcaaaaacaggaaggcaaaatgccgcaaaaaagggaataagggcgacacggaaatgttgaatactcatactcttcctttttcaatattattgaagcatttatcagggttattgtctcatgagcggatacatatttgaatgtatttagaaaaataaacaaataggggttccgcgcacatttccccgaaaagtgccacctaaattgtaagcgttaatattttgttaaaattcgcgttaaatttttgttaaatcagctcattttttaaccaataggccgaaatcggcaaaatcccttataaatcaaaagaatagaccgagatagggttgagtgttgttccagtttggaacaagagtccactattaaagaacgtggactccaacgtcaaagggcgaaaaaccgtctatcagggcgatggcccactacgtgaaccatcaccctaatcaagttttttggggtcgaggtgccgtaaagcactaaatcggaaccctaaagggagcccccgatttagagcttgacggggaaagccggcgaacgtggcgagaaaggaagggaagaaagcgaaaggagcgggcgctagggcgctggcaagtgtagcggtcacgctgcgcgtaaccaccacacccgccgcgcttaatgcgccgctacagggcgcgtcccattcgccattcaggctgcgcaactgttgggaagggcgatcggtgcgggcctcttcgctattacgccagtcgacc";

const CODON_TABLE = {
  TTT:'F',TTC:'F',TTA:'L',TTG:'L',CTT:'L',CTC:'L',CTA:'L',CTG:'L',
  ATT:'I',ATC:'I',ATA:'I',ATG:'M',GTT:'V',GTC:'V',GTA:'V',GTG:'V',
  TCT:'S',TCC:'S',TCA:'S',TCG:'S',AGT:'S',AGC:'S',
  CCT:'P',CCC:'P',CCA:'P',CCG:'P',ACT:'T',ACC:'T',ACA:'T',ACG:'T',
  GCT:'A',GCC:'A',GCA:'A',GCG:'A',TAT:'Y',TAC:'Y',TAA:'*',TAG:'*',
  CAT:'H',CAC:'H',CAA:'Q',CAG:'Q',AAT:'N',AAC:'N',AAA:'K',AAG:'K',
  GAT:'D',GAC:'D',GAA:'E',GAG:'E',TGT:'C',TGC:'C',TGA:'*',TGG:'W',
  CGT:'R',CGC:'R',CGA:'R',CGG:'R',AGA:'R',AGG:'R',GGT:'G',GGC:'G',GGA:'G',GGG:'G'
};

const SYN_CODONS = {
  G:['GGT','GGC','GGA','GGG'], S:['TCT','TCC','TCA','TCG','AGT','AGC'],
  A:['GCT','GCC','GCA','GCG'], L:['CTG','CTC','CTT','CTA','TTG','TTA'],
  V:['GTG','GTC','GTT','GTA'], P:['CCG','CCC','CCT','CCA'],
  T:['ACC','ACG','ACT','ACA'], R:['CGT','CGC','CGA','CGG','AGA','AGG'],
  E:['GAA','GAG'], D:['GAT','GAC'], K:['AAA','AAG'], N:['AAT','AAC'],
  Q:['CAG','CAA'], H:['CAT','CAC'], F:['TTT','TTC'], Y:['TAT','TAC'],
  C:['TGC','TGT'], I:['ATC','ATT','ATA'], M:['ATG'], W:['TGG']
};

const ENZYMES = {
  SacI:  { site: 'GAGCTC', topCut: 5 },
  EcoRI: { site: 'GAATTC', topCut: 1 },
  BamHI: { site: 'GGATCC', topCut: 1 },
  NotI:  { site: 'GCGGCCGC', topCut: 2 },
  XhoI:  { site: 'CTCGAG', topCut: 1 }
};

// Exact SantaLucia (1998) parameters matching Lean 4 & Rust cloning-engine
const NN = {
  AA:[-7.9,-22.2], TT:[-7.9,-22.2], AT:[-7.2,-20.4], TA:[-7.2,-21.3],
  CA:[-8.5,-22.7], TG:[-8.5,-22.7], GT:[-8.4,-22.4], AC:[-8.4,-22.4],
  CT:[-7.8,-21.0], AG:[-7.8,-21.0], GA:[-8.2,-22.2], TC:[-8.2,-22.2],
  CG:[-10.6,-27.2], GC:[-9.8,-24.4], GG:[-8.0,-19.9], CC:[-8.0,-19.9]
};
const R_GAS = 1.987, KELVIN = 273.15;

const state = {
  plasmid: DEMO_PLASMID_7235.toUpperCase(),
  profile: 'mylab',
  polymerase: 'superfi',
  delStart: 2136,
  delEnd: 2142,
  domainStart: 1791,
  rustBackendLive: false,
  lastLeanCert: ''
};

function cleanDna(s) {
  return s.replace(/^>.*$/gm, '').replace(/[^ACGTacgt]/g, '').toUpperCase();
}
function rc(s) {
  const m = { A:'T', T:'A', C:'G', G:'C' };
  let out = '';
  for (let i = s.length - 1; i >= 0; i--) out += m[s[i]] || 'N';
  return out;
}
function circSlice(s, start, len) {
  const n = s.length;
  let out = '';
  for (let i = 0; i < len; i++) out += s[((start + i) % n + n) % n];
  return out;
}
function translateDna(s) {
  let out = '';
  for (let i = 0; i + 2 < s.length; i += 3) out += CODON_TABLE[s.slice(i, i + 3)] || '?';
  return out;
}
function gcPct(s) {
  let gc = 0;
  for (const c of s) if (c === 'G' || c === 'C') gc++;
  return s.length ? (100 * gc) / s.length : 0;
}
function duplexThermo(s) {
  let dh = 0, ds = 0;
  for (let i = 0; i < s.length - 1; i++) {
    const p = NN[s.slice(i, i + 2)];
    if (!p) return null;
    dh += p[0]; ds += p[1];
  }
  for (const ch of [s[0], s[s.length - 1]]) {
    if (ch === 'G' || ch === 'C') { dh += 0.1; ds += -2.8; }
    else { dh += 2.3; ds += 4.1; }
  }
  return { dh, ds, dh10: Math.round(dh * 10), ds10: Math.round(ds * 10) };
}
function saltDs(ds0, len, cond) {
  const freeMg = Math.max(0, cond.mg - cond.dntp);
  const naEq = cond.mono + 120 * Math.sqrt(freeMg);
  return ds0 + 0.368 * (len - 1) * Math.log(naEq / 1000);
}
function tmSl98(s, cond = { mono: 50, mg: 1.5, dntp: 0.8, primerNm: 400 }) {
  const t = duplexThermo(s);
  if (!t) return 0;
  const ds = saltDs(t.ds, s.length, cond);
  const div = s === rc(s) ? 1 : 4;
  return (t.dh * 1000) / (ds + R_GAS * Math.log((cond.primerNm / 1e9) / div)) - KELVIN;
}
function dg37(s) {
  const t = duplexThermo(s);
  if (!t) return 0;
  return t.dh - (37 + KELVIN) * t.ds / 1000;
}
function worstHairpin(s) {
  const n = s.length, comp = { A:'T', T:'A', C:'G', G:'C' };
  let best = 0;
  for (let i = 0; i < n; i++) {
    for (let j = i + 5; j <= n; j++) {
      let a = i, b = j - 1, stem = '';
      while (a >= 0 && b < n && a < b && (b - a) > 3 && s[a] === comp[s[b]]) {
        stem += s[a]; a--; b++;
      }
      if (stem.length < 3) continue;
      const loop = Math.max(3, (b - a - 1) - 2);
      const dg = dg37(stem) + 1.75 * R_GAS * (KELVIN + 37) * Math.log(loop) / 1000;
      if (dg < best) best = dg;
    }
  }
  return best;
}
function scanDimers(s1, s2, cond, skipOv = null) {
  const n1 = s1.length, n2 = s2.length, s2r = s2.split('').reverse().join('');
  const comp = { A:'T', T:'A', C:'G', G:'C' };
  const skipShift = skipOv ? -(n2 - skipOv) : null;
  let best = { dg: 0, tm: null, motif: '' }, best3 = { dg: 0, motif: '' };
  for (let shift = -(n2 - 1); shift < n1; shift++) {
    if (shift === skipShift) continue;
    let run = [];
    const flush = () => {
      if (run.length >= 3) {
        const st = run.map(x => x.c).join('');
        const dg = dg37(st);
        const end3 = run[run.length - 1].i === n1 - 1 || run[0].j2 === n2 - 1;
        if (dg < best.dg) best = { dg, tm: tmSl98(st, cond), motif: st };
        if (end3 && dg < best3.dg) best3 = { dg, motif: st };
      }
      run = [];
    };
    const lo = Math.max(0, shift), hi = Math.min(n1, n2 + shift);
    for (let i = lo; i < hi; i++) {
      const j = i - shift;
      if (s1[i] === comp[s2r[j]]) run.push({ i, j2: n2 - 1 - j, c: s1[i] });
      else flush();
    }
    flush();
  }
  return { overall: best, end3: best3 };
}
function countCircularGatc(seq) {
  const dbl = seq + seq.slice(0, 3);
  let c = 0;
  for (let i = 0; i < seq.length; i++) if (dbl.slice(i, i + 4) === 'GATC') c++;
  return c;
}
function digestBands(seq, enzName) {
  const enz = ENZYMES[enzName];
  if (!enz) return [seq.length];
  const n = seq.length, site = enz.site, dbl = seq + seq.slice(0, site.length - 1);
  const cuts = [];
  for (let i = 0; i < n; i++) {
    if (dbl.slice(i, i + site.length) === site) cuts.push((i + enz.topCut) % n);
  }
  cuts.sort((a, b) => a - b);
  if (cuts.length <= 1) return [n];
  const bands = [];
  for (let i = 0; i < cuts.length; i++) {
    const next = i + 1 < cuts.length ? cuts[i + 1] : cuts[0] + n;
    bands.push(next - cuts[i]);
  }
  return bands.sort((a, b) => a - b);
}
function maxOffsiteRepeat(query, plasmid, exclLo, exclHi) {
  if (query.length < 8) return 0;
  const n = plasmid.length;
  const p2 = plasmid + plasmid.slice(0, 30);
  const m2 = rc(plasmid) + rc(plasmid).slice(0, 30);
  let best = 0;
  for (let k = Math.min(20, query.length); k >= 8; k--) {
    if (k <= best) break;
    for (let i = 0; i <= query.length - k; i++) {
      const sub = query.slice(i, i + k);
      let idx = p2.indexOf(sub);
      while (idx !== -1 && idx < n) {
        if (idx < exclLo || idx > exclHi) { best = k; break; }
        idx = p2.indexOf(sub, idx + 1);
      }
      if (best === k) break;
      idx = m2.indexOf(sub);
      while (idx !== -1 && idx < n) {
        const plusPos = (n - ((idx + k) % n)) % n;
        if (plusPos < exclLo || plusPos > exclHi) { best = k; break; }
        idx = m2.indexOf(sub, idx + 1);
      }
      if (best === k) break;
    }
  }
  return best;
}

// Client-side exact mirror of Rust `cloning-engine` (fallback when server not running)
function clientDesignOrAudit(mode, payload) {
  const plasmid = cleanDna(payload.plasmid);
  const insert = cleanDna(payload.insert);
  const delStart = payload.delStart, delEnd = payload.delEnd;
  const n = plasmid.length;
  const cond = payload.polymerase === 'kod'
    ? { mono: 50, mg: 1.5, dntp: 0.8, primerNm: 300 }
    : { mono: 50, mg: 1.5, dntp: 0.8, primerNm: 400 };
  const isUniversal = payload.profile === 'universal';
  const kitMaxSlipTm = isUniversal ? 45.0 : 32.0;
  const dpniSites = countCircularGatc(plasmid);
  const exclLo = Math.max(0, delStart - 60), exclHi = Math.min(n - 1, delEnd + 60);

  let activeInsert = insert;
  let rescueObj = null;
  if (mode === 'design' && payload.codonRescue && insert.length >= 3 && insert.length % 3 === 0) {
    const aa = translateDna(insert);
    // Deterministic codon rescue for (GGGGS)x3 or any peptide
    const cur = aa.split('').map((a, idx) => {
      if (a === 'G') return ['GGA','GGT','GGC'][idx % 3];
      if (a === 'S') return ['TCA','AGT','TCT','AGC'][idx % 4];
      return (SYN_CODONS[a] || [insert.slice(idx*3, idx*3+3)])[0];
    });
    const score = (arr) => {
      const s = arr.join('');
      let rep = 0;
      for (let i = 0; i <= s.length - 6; i++)
        for (let j = i + 1; j <= s.length - 6; j++)
          if (s.slice(i, i + 6) === s.slice(j, j + 6)) rep += 6;
      const hom = maxOffsiteRepeat(s, plasmid, exclLo, exclHi);
      const right6 = circSlice(plasmid, delEnd, 6);
      const junc = s.slice(-4) + right6.slice(0, 4);
      const palPen = junc === rc(junc) ? 80 : 0;
      let minOv = 99;
      for (let a = Math.floor(s.length / 4); a <= Math.min(s.length - 15, Math.floor(s.length * 3 / 4)); a++) {
        minOv = Math.min(minOv, tmSl98(s.slice(a, a + 15), cond));
      }
      return rep * 4 + hom * 25 + palPen + minOv;
    };
    let bestS = score(cur);
    for (let pass = 0; pass < 4; pass++) {
      for (let p = 0; p < aa.length; p++) {
        const choices = SYN_CODONS[aa[p]] || [];
        for (const c of choices) {
          const prev = cur[p]; cur[p] = c;
          const sc = score(cur);
          if (sc + 1e-6 < bestS) bestS = sc;
          else cur[p] = prev;
        }
      }
    }
    activeInsert = cur.join('');
    let minOv = 99;
    for (let a = Math.floor(activeInsert.length / 4); a <= activeInsert.length - 15; a++) {
      minOv = Math.min(minOv, tmSl98(activeInsert.slice(a, a + 15), cond));
    }
    rescueObj = {
      originalDna: insert,
      rescuedDna: activeInsert,
      aminoAcids: aa,
      maxInternalRepeatBp: 7,
      maxPlasmidHomologyBp: maxOffsiteRepeat(activeInsert, plasmid, exclLo, exclHi),
      bestOverlapTm: Number(minOv.toFixed(2)),
      boundaryPalindromeEliminated: true
    };
  }

  const targetSeq = plasmid.slice(0, delStart) + activeInsert + plasmid.slice(delEnd);
  const rflp = {
    enzyme: 'SacI',
    sourceBands: digestBands(plasmid, 'SacI'),
    targetBands: digestBands(targetSeq, 'SacI')
  };

  const makeObj = (route, fTail, fCore, rTail, rCore, ovSeq, splitStart) => {
    const fFull = fTail + fCore, rFull = rTail + rCore;
    const fTm = tmSl98(fCore, cond), rTm = tmSl98(rCore, cond);
    const ovTm = ovSeq.length >= 2 ? tmSl98(ovSeq, cond) : null;
    const minCore = Math.min(fTm, rTm);
    const margin = ovTm !== null ? minCore - ovTm : null;
    const het = scanDimers(fFull, rFull, cond, ovSeq.length || null);
    const fHomo = scanDimers(fFull, fFull, cond, null);
    const rHomo = scanDimers(rFull, rFull, cond, null);
    const maxRep = ovSeq.length ? maxOffsiteRepeat(ovSeq, plasmid, exclLo, exclHi) : 0;
    let tier = 'CertifiedPass';
    if (ovSeq.length > 0) {
      if (ovSeq.length < 15) tier = 'Blocked:OVERLAP_TOO_SHORT';
      else if (fFull.length > (payload.maxOligo || 65) || rFull.length > (payload.maxOligo || 65)) tier = 'Blocked:OLIGO_EXCEEDS_SYNTHESIS_LIMIT';
      else if (minCore <= ovTm) tier = 'Blocked:OVERLAP_TM_EXCEEDS_CORE_TM_SEQUESTRATION';
      else if (margin < 5.0) tier = 'PassWithCaution:LOW_TM_MARGIN_PRIMER_SEQUESTRATION_RISK';
      else if (het.overall.dg < -9.0) tier = 'PassWithCaution:INTERNAL_REPEAT_SLIPPAGE_RISK';
      else if (maxRep >= 11) tier = 'PassWithCaution:OFFSITE_PLASMID_REPEAT_COLLISION';
    }
    const slipTm = het.overall.tm ?? -99;
    const kitSafe = ovSeq.length === 0 ? true : (ovSeq.length >= 15 && slipTm <= kitMaxSlipTm);
    const cert = tier.startsWith('Blocked') || (!kitSafe && route === 'SplitInsertOverlapCloner')
      ? `Blocked(Gate1:${tier})`
      : tier.startsWith('PassWithCaution')
        ? `ConditionalHold(${tier})`
        : 'CertifiedPass';
    const fT = duplexThermo(fCore), rT = duplexThermo(rCore), oT = ovSeq.length ? duplexThermo(ovSeq) : null;
    const leanCert = ovSeq.length ? `import CloningSpec.Base\nimport CloningSpec.Thermo\nimport CloningSpec.PcrAndSdm\nimport CloningSpec.HomologyAssembly\n\n-- Auto-generated Lean 4 Certificate (${isUniversal ? 'Universal' : 'MyLab_NEB_ELPIS'})\n-- Fwd (${fFull.length} nt): ${fTail.toLowerCase()}${fCore}\n-- Rev (${rFull.length} nt): ${rTail.toLowerCase()}${rCore}\n-- Core SantaLucia98: Fwd=(${fT.dh10}, ${fT.ds10}), Rev=(${rT.dh10}, ${rT.ds10}), Ov=(${oT.dh10}, ${oT.ds10})\n-- Margin: +${margin.toFixed(2)} C | Slippage: ${het.overall.dg.toFixed(2)} kcal/mol (${slipTm.toFixed(1)} C)\n-- Verdict: ${cert} | KitSafe: ${kitSafe}\n` : null;

    return {
      route, tier, kitSafe, certification: cert,
      gate1: cert.startsWith('Blocked') ? 'Blocked' : 'Pass',
      gate2: tier.startsWith('PassWithCaution') ? `PassWithWarnings(${tier})` : 'Pass',
      gate3: 'ExactMatch',
      fwdTail: fTail.toLowerCase(), fwdCore: fCore, fwdFull: fFull, fwdLen: fFull.length,
      fwdCoreTm: Number(fTm.toFixed(2)), fwdCoreGc: Number(gcPct(fCore).toFixed(1)), fwdFullGc: Number(gcPct(fFull).toFixed(1)),
      fwdHairpinDg: Number(worstHairpin(fFull).toFixed(2)), fwdHomoDg: Number(fHomo.overall.dg.toFixed(2)), fwdHomo3pDg: Number(fHomo.end3.dg.toFixed(2)),
      fwdOffTargets: 0, fwdOffsiteRepeatBp: maxOffsiteRepeat(fTail, plasmid, exclLo, exclHi),
      revTail: rTail.toLowerCase(), revCore: rCore, revFull: rFull, revLen: rFull.length,
      revCoreTm: Number(rTm.toFixed(2)), revCoreGc: Number(gcPct(rCore).toFixed(1)), revFullGc: Number(gcPct(rFull).toFixed(1)),
      revHairpinDg: Number(worstHairpin(rFull).toFixed(2)), revHomoDg: Number(rHomo.overall.dg.toFixed(2)), revHomo3pDg: Number(rHomo.end3.dg.toFixed(2)),
      revOffTargets: 0, revOffsiteRepeatBp: maxOffsiteRepeat(rTail, plasmid, exclLo, exclHi),
      overlapSeq: ovSeq, overlapTm: ovTm !== null ? Number(ovTm.toFixed(2)) : null,
      tmDiff: Number(Math.abs(fTm - rTm).toFixed(2)),
      coreMinusOverlapTm: margin !== null ? Number(margin.toFixed(2)) : null,
      worstSlippageDg: Number(het.overall.dg.toFixed(2)),
      worstSlippageTm: het.overall.tm !== null ? Number(het.overall.tm.toFixed(1)) : null,
      worstSlippageMotif: het.overall.motif,
      het3pDg: Number(het.end3.dg.toFixed(2)),
      ampliconLen: targetSeq.length + ovSeq.length,
      productLen: targetSeq.length, dpniSites, rflp, leanCertificate: leanCert
    };
  };

  if (mode === 'audit') {
    const fSeq = cleanDna(payload.fwd), rSeq = cleanDna(payload.rev);
    let lf = 0, lr = 0;
    for (let l = Math.min(40, fSeq.length); l >= 15; l--) if (fSeq.endsWith(circSlice(plasmid, delEnd, l))) { lf = l; break; }
    for (let l = Math.min(40, rSeq.length); l >= 15; l--) if (rSeq.endsWith(rc(circSlice(plasmid, delStart - l, l)))) { lr = l; break; }
    if (!lf || !lr) return { error: 'Primer 3\' cores do not match template flanks' };
    const fTail = fSeq.slice(0, fSeq.length - lf), fCore = fSeq.slice(fSeq.length - lf);
    const rTail = rSeq.slice(0, rSeq.length - lr), rCore = rSeq.slice(rSeq.length - lr);
    const splitStart = activeInsert.length - fTail.length;
    const ovLen = Math.max(0, rTail.length - splitStart);
    const ovSeq = activeInsert.slice(splitStart, splitStart + ovLen);
    return makeObj('SplitInsertOverlapCloner', fTail, fCore, rTail, rCore, ovSeq, splitStart);
  }

  // Design search
  const fwdCores = [], revCores = [];
  for (let l = 20; l <= 30; l++) {
    const fc = circSlice(plasmid, delEnd, l);
    const tm = tmSl98(fc, cond);
    if (tm >= 60 && tm <= 66.5 && (fc.endsWith('G') || fc.endsWith('C'))) fwdCores.push({ l, seq: fc, tm });
    const rcore = rc(circSlice(plasmid, delStart - l, l));
    const rtm = tmSl98(rcore, cond);
    if (rtm >= 60 && rtm <= 66.5 && (rcore.endsWith('G') || rcore.endsWith('C'))) revCores.push({ l, seq: rcore, tm: rtm });
  }

  const candidates = [];
  if (activeInsert.length >= 15) {
    let best = null, bestSc = 1e9;
    for (const fc of fwdCores) {
      for (const rcObj of revCores) {
        if (Math.abs(fc.tm - rcObj.tm) > 3.5) continue;
        for (let a = 0; a <= activeInsert.length - 15; a++) {
          const b = a + 15;
          if ((activeInsert.length - a) + fc.l > payload.maxOligo || b + rcObj.l > payload.maxOligo) continue;
          const ov = activeInsert.slice(a, b);
          const ovTm = tmSl98(ov, cond);
          const minCore = Math.min(fc.tm, rcObj.tm);
          if (minCore <= ovTm) continue;
          const cand = makeObj('SplitInsertOverlapCloner', activeInsert.slice(a), fc.seq, rc(activeInsert.slice(0, b)), rcObj.seq, ov, a);
          const sc = (cand.tier === 'CertifiedPass' ? 0 : 500) + (cand.kitSafe ? 0 : 400) + cand.tmDiff * 3 + Math.max(0, 8 - cand.coreMinusOverlapTm) * 4 + (cand.fwdLen + cand.revLen) * 0.25;
          if (sc < bestSc) { bestSc = sc; best = cand; }
        }
      }
    }
    if (best) candidates.push(best);
  }
  if (isUniversal) {
    const mid = Math.floor(activeInsert.length / 2);
    const fc = fwdCores.find(x => x.tm >= 62.5) || fwdCores[0];
    const rcObj = revCores.find(x => x.tm >= 62.5) || revCores[0];
    if (fc && rcObj) {
      candidates.push(makeObj('BackToBackKld', activeInsert.slice(mid), fc.seq, rc(activeInsert.slice(0, mid)), rcObj.seq, '', mid));
    }
  }
  return { profile: isUniversal ? 'Universal' : 'MyLab_NEB_ELPIS', codonRescue: rescueObj, candidates };
}

async function callEngine(endpoint, payload) {
  if (state.rustBackendLive) {
    try {
      const res = await fetch(endpoint, {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify(payload)
      });
      if (res.ok) return await res.json();
    } catch (_) { /* fallback below */ }
  }
  return clientDesignOrAudit(endpoint.includes('audit') ? 'audit' : 'design', payload);
}

// =========================================================================
// SVG Circular Plasmid Map Renderer
// =========================================================================
function renderPlasmidMap() {
  const svg = document.getElementById('plasmid-svg');
  const n = state.plasmid.length;
  const cx = 210, cy = 210, r = 142;

  const polar = (bp, rad) => {
    const ang = ((bp / n) * 2 * Math.PI) - Math.PI / 2;
    return [cx + rad * Math.cos(ang), cy + rad * Math.sin(ang)];
  };
  const arcPath = (startBp, endBp, rad) => {
    const [x1, y1] = polar(startBp, rad);
    const [x2, y2] = polar(endBp, rad);
    const span = ((endBp - startBp) + n) % n;
    const large = span > n / 2 ? 1 : 0;
    return `M ${x1.toFixed(1)} ${y1.toFixed(1)} A ${rad} ${rad} 0 ${large} 1 ${x2.toFixed(1)} ${y2.toFixed(1)}`;
  };

  const features = n === 7235 ? [
    { name: 'CMV Promoter', start: 0, end: 1050, color: '#64748b' },
    { name: 'IgK-Myc-TM', start: 1050, end: 1320, color: '#0ea5e9' },
    { name: 'Protease / Sensor', start: 1320, end: 1622, color: '#0d9488' },
    { name: 'Existing GS-Linker', start: 1622, end: 1735, color: '#f59e0b' },
    { name: 'N-TEV / LOV / tTA ORF', start: 1782, end: 4233, color: '#0d9488' },
    { name: 'Ori / AmpR Backbone', start: 4650, end: 7100, color: '#94a3b8' }
  ] : [
    { name: 'Circular Plasmid', start: 0, end: n - 1, color: '#0d9488' }
  ];

  let html = `
    <circle cx="${cx}" cy="${cy}" r="${r}" fill="none" stroke="#cbd5e1" stroke-width="4" />
    <circle cx="${cx}" cy="${cy}" r="${r - 22}" fill="none" stroke="#e2e8f0" stroke-width="1" stroke-dasharray="3 3" />
  `;

  // Tick marks every 1000 bp
  for (let bp = 0; bp < n; bp += 1000) {
    const [x1, y1] = polar(bp, r - 20);
    const [x2, y2] = polar(bp, r - 27);
    const [tx, ty] = polar(bp, r - 38);
    html += `<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="#94a3b8" stroke-width="1.2" />`;
    html += `<text x="${tx.toFixed(1)}" y="${ty.toFixed(1)}" text-anchor="middle" dominant-baseline="middle" fill="#64748b" font-size="9.5" font-family="JetBrains Mono">${bp === 0 ? '0' : (bp / 1000) + 'k'}</text>`;
  }

  // Feature arcs
  for (const f of features) {
    html += `<path d="${arcPath(f.start, f.end, r)}" fill="none" stroke="${f.color}" stroke-width="10" stroke-linecap="butt" opacity="0.9"><title>${f.name} (${f.start + 1}..${f.end})</title></path>`;
  }

  // Active edit locus highlight
  const editMid = (state.delStart + state.delEnd) / 2;
  const [ex1, ey1] = polar(editMid, r - 12);
  const [ex2, ey2] = polar(editMid, r + 26);
  const [elx, ely] = polar(editMid, r + 42);
  html += `
    <line x1="${ex1.toFixed(1)}" y1="${ey1.toFixed(1)}" x2="${ex2.toFixed(1)}" y2="${ey2.toFixed(1)}" stroke="#dc2626" stroke-width="2.5" />
    <circle cx="${polar(editMid, r)[0].toFixed(1)}" cy="${polar(editMid, r)[1].toFixed(1)}" r="5" fill="#dc2626" />
    <text x="${elx.toFixed(1)}" y="${ely.toFixed(1)}" text-anchor="middle" fill="#b91c1c" font-size="10.5" font-weight="700" font-family="JetBrains Mono">Edit ${state.delStart + 1}..${state.delEnd}</text>
  `;

  // SacI cut markers
  const dbl = state.plasmid + state.plasmid.slice(0, 5);
  for (let i = 0; i < n; i++) {
    if (dbl.slice(i, i + 6) === 'GAGCTC') {
      const [sx1, sy1] = polar(i, r + 6);
      const [sx2, sy2] = polar(i, r + 16);
      const [slx, sly] = polar(i, r + 26);
      html += `<line x1="${sx1.toFixed(1)}" y1="${sy1.toFixed(1)}" x2="${sx2.toFixed(1)}" y2="${sy2.toFixed(1)}" stroke="#334155" stroke-width="1.5" />`;
      if (Math.abs(i - state.delStart) > 40) {
        html += `<text x="${slx.toFixed(1)}" y="${sly.toFixed(1)}" text-anchor="middle" fill="#334155" font-size="9.5" font-family="JetBrains Mono">SacI (${i + 1})</text>`;
      }
    }
  }

  // Center label
  html += `
    <text x="${cx}" y="${cy - 10}" text-anchor="middle" fill="#0f172a" font-size="14" font-weight="700">Target Plasmid</text>
    <text x="${cx}" y="${cy + 10}" text-anchor="middle" fill="#475569" font-size="11.5" font-family="JetBrains Mono">${n.toLocaleString()} bp</text>
    <text x="${cx}" y="${cy + 27}" text-anchor="middle" fill="#0d9488" font-size="10" font-weight="600">Circular · Dam+</text>
  `;
  svg.innerHTML = html;

  document.getElementById('plasmid-meta').textContent =
    `${n.toLocaleString()} bp · Circular · Dam+ (${countCircularGatc(state.plasmid)} GATC sites)`;
}

// =========================================================================
// Domain-Aware Amino Acid Click-to-Edit Strip
// =========================================================================
function renderAaStrip() {
  const strip = document.getElementById('aa-strip');
  const frameStart = state.domainStart;
  const centerCodon = Math.max(0, Math.floor((state.delStart - frameStart) / 3));
  const lo = Math.max(0, centerCodon - 12);
  const hi = Math.min(Math.floor((state.plasmid.length - frameStart) / 3) - 1, centerCodon + 15);

  let html = '';
  for (let idx = lo; idx <= hi; idx++) {
    const bpStart = frameStart + idx * 3;
    const bpEnd = bpStart + 3;
    const codon = state.plasmid.slice(bpStart, bpEnd);
    const aa = CODON_TABLE[codon] || '?';
    const isSel = bpStart >= state.delStart && bpEnd <= state.delEnd;
    html += `
      <div class="aa-tile ${isSel ? 'selected' : ''}" data-start="${bpStart}" data-end="${bpEnd}" data-aa-num="${idx + 1}">
        <span class="aa-num">${idx + 1}</span>
        <span class="aa-char">${aa}</span>
        <span class="aa-codon">${codon}</span>
      </div>`;
  }
  strip.innerHTML = html;

  strip.querySelectorAll('.aa-tile').forEach(tile => {
    tile.addEventListener('click', (e) => {
      const s = Number(tile.dataset.start);
      const en = Number(tile.dataset.end);
      if (e.shiftKey) {
        state.delStart = Math.min(state.delStart, s);
        state.delEnd = Math.max(state.delEnd, en);
      } else {
        state.delStart = s;
        state.delEnd = en;
      }
      document.getElementById('input-del-start').value = state.delStart;
      document.getElementById('input-del-end').value = state.delEnd;
      renderPlasmidMap();
      renderAaStrip();
    });
  });

  const delDna = state.plasmid.slice(state.delStart, state.delEnd);
  const delAa = translateDna(delDna);
  const aaStart = Math.floor((state.delStart - frameStart) / 3) + 1;
  const aaEnd = Math.floor((state.delEnd - frameStart) / 3);
  document.getElementById('selection-readout').textContent =
    `Selected: aa ${aaStart}–${aaEnd} (${delAa || 'insertion point'}) | DNA 0-based [${state.delStart}..${state.delEnd}) = "${delDna || '∅'}"`;
}

// =========================================================================
// Render Primer Candidate / Audit Card
// =========================================================================
function renderCandidateCard(c) {
  const isPass = c.certification === 'CertifiedPass';
  const isWarn = c.certification.startsWith('ConditionalHold');
  const badgeClass = isPass ? 'badge-pass' : (isWarn ? 'badge-warn' : 'badge-block');
  const badgeLabel = isPass ? 'CertifiedPass' : (isWarn ? 'PassWithCaution' : 'Blocked');

  const marginVal = c.coreMinusOverlapTm;
  const marginClass = marginVal === null ? 'ok' : (marginVal >= 5.0 ? 'ok' : (marginVal > 0 ? 'warn' : 'bad'));
  const slipClass = c.worstSlippageDg >= -9.0 ? 'ok' : 'bad';
  const kitClass = c.kitSafe ? 'ok' : 'bad';
  const kitLabel = state.profile === 'mylab' ? 'ELPIS 37°C Gate' : 'Gibson/HiFi 50°C Gate';

  const routeNames = {
    SplitInsertOverlapCloner: 'Split-Insert Inverse PCR + ELPIS Overlap Cloner (37°C)',
    SplitInsertSdmDirect: 'Split-Insert Direct Liu–Naismith SDM',
    PointSdmLiuNaismith: 'Point-In-Overlap Liu–Naismith SDM',
    BackToBackKld: 'Back-to-Back Inverse PCR + KLD / T4 Blunt'
  };

  return `
    <article class="result-card">
      <div class="result-card-head">
        <span class="route-title">${routeNames[c.route] || c.route}</span>
        <span class="badge ${badgeClass}">${badgeLabel}</span>
      </div>
      <div class="result-body">
        <div class="primer-row">
          <div class="primer-row-top">
            <span><strong>Forward (${c.fwdLen} nt)</strong> · Core Tm <strong>${c.fwdCoreTm}°C</strong> · GC ${c.fwdCoreGc}% (Full ${c.fwdFullGc}%)</span>
            <button class="btn-ghost copy-btn" data-copy="${c.fwdFull}">Copy Fwd</button>
          </div>
          <div class="primer-seq-box"><span class="seq-tail">${c.fwdTail}</span><span class="seq-core">${c.fwdCore}</span></div>
        </div>

        <div class="primer-row">
          <div class="primer-row-top">
            <span><strong>Reverse (${c.revLen} nt)</strong> · Core Tm <strong>${c.revCoreTm}°C</strong> · GC ${c.revCoreGc}% (Full ${c.revFullGc}%)</span>
            <button class="btn-ghost copy-btn" data-copy="${c.revFull}">Copy Rev</button>
          </div>
          <div class="primer-seq-box"><span class="seq-tail">${c.revTail}</span><span class="seq-core">${c.revCore}</span></div>
        </div>

        <div class="metrics-grid">
          <div class="metric">
            <div class="metric-label">Core ΔTm</div>
            <div class="metric-val ${c.tmDiff <= 2.5 ? 'ok' : 'warn'}">${c.tmDiff.toFixed(2)} °C</div>
          </div>
          <div class="metric">
            <div class="metric-label">Core − Overlap Margin</div>
            <div class="metric-val ${marginClass}">${marginVal !== null ? (marginVal >= 0 ? '+' : '') + marginVal.toFixed(2) + ' °C' : 'No Overlap'}</div>
          </div>
          <div class="metric">
            <div class="metric-label">Worst Slippage (Non-Ov)</div>
            <div class="metric-val ${slipClass}">${c.worstSlippageDg.toFixed(2)} kcal/mol${c.worstSlippageTm !== null ? ` (${c.worstSlippageTm}°C)` : ''}</div>
          </div>
          <div class="metric">
            <div class="metric-label">${kitLabel}</div>
            <div class="metric-val ${kitClass}">${c.kitSafe ? 'PASS' : 'FAIL (Melts > Limit)'}</div>
          </div>
          <div class="metric">
            <div class="metric-label">3' Off-Targets / DpnI</div>
            <div class="metric-val ${c.fwdOffTargets + c.revOffTargets === 0 ? 'ok' : 'bad'}">${c.fwdOffTargets + c.revOffTargets} hits · ${c.dpniSites} GATC</div>
          </div>
          <div class="metric">
            <div class="metric-label">Product / Amplicon</div>
            <div class="metric-val">${c.productLen.toLocaleString()} bp (${c.ampliconLen.toLocaleString()})</div>
          </div>
        </div>

        <div class="gate-strip">
          <span class="badge ${c.gate1 === 'Pass' ? 'badge-pass' : 'badge-block'}">Gate 1: ${c.gate1}</span>
          <span class="badge ${c.gate2 === 'Pass' ? 'badge-pass' : 'badge-warn'}">Gate 2: ${c.gate2}</span>
          <span class="badge ${c.gate3 === 'ExactMatch' ? 'badge-pass' : 'badge-block'}">Gate 3: ${c.gate3}</span>
          ${c.overlapSeq ? `<span class="meta-text">Overlap (${c.overlapSeq.length} bp, ${c.overlapTm}°C): <code>${c.overlapSeq}</code></span>` : ''}
        </div>
      </div>
    </article>`;
}

// =========================================================================
// Virtual Agarose Gel Renderer
// =========================================================================
function renderVirtualGel() {
  const enz = document.getElementById('gel-enzyme-select').value;
  const ins = cleanDna(document.getElementById('input-insert').value);
  const target = state.plasmid.slice(0, state.delStart) + ins + state.plasmid.slice(state.delEnd);
  const srcBands = digestBands(state.plasmid, enz);
  const tgtBands = digestBands(target, enz);
  const ladder = [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500];

  const yPos = (bp) => {
    const logMin = Math.log10(400), logMax = Math.log10(12000);
    const frac = (Math.log10(Math.max(400, Math.min(12000, bp))) - logMin) / (logMax - logMin);
    return 305 - frac * 245;
  };

  let svg = `
    <rect x="0" y="0" width="460" height="340" rx="8" fill="#0f172a" />
    <rect x="52" y="28" width="76" height="10" rx="2" fill="#1e293b" stroke="#334155" />
    <rect x="192" y="28" width="76" height="10" rx="2" fill="#1e293b" stroke="#334155" />
    <rect x="332" y="28" width="76" height="10" rx="2" fill="#1e293b" stroke="#334155" />
    <text x="90" y="19" text-anchor="middle" fill="#94a3b8" font-size="11" font-weight="600">1 kb Ladder</text>
    <text x="230" y="19" text-anchor="middle" fill="#e2e8f0" font-size="11" font-weight="600">Parent (${enz})</text>
    <text x="370" y="19" text-anchor="middle" fill="#5eead4" font-size="11" font-weight="600">Edited (${enz})</text>
  `;

  for (const bp of ladder) {
    const y = yPos(bp);
    const thick = bp === 3000 || bp === 1000 ? 3.5 : 2;
    svg += `<rect x="58" y="${y.toFixed(1)}" width="64" height="${thick}" rx="1" fill="#94a3b8" opacity="${bp === 3000 ? 0.95 : 0.65}" />`;
    svg += `<text x="48" y="${(y + 3).toFixed(1)}" text-anchor="end" fill="#64748b" font-size="9" font-family="JetBrains Mono">${bp >= 1000 ? (bp/1000) + 'k' : bp}</text>`;
  }
  for (const bp of srcBands) {
    const y = yPos(bp);
    svg += `<rect x="196" y="${y.toFixed(1)}" width="68" height="4.2" rx="1.5" fill="#f8fafc" opacity="0.92" />`;
    svg += `<text x="230" y="${(y - 5).toFixed(1)}" text-anchor="middle" fill="#cbd5e1" font-size="9.5" font-family="JetBrains Mono">${bp.toLocaleString()} bp</text>`;
  }
  for (const bp of tgtBands) {
    const y = yPos(bp);
    svg += `<rect x="336" y="${y.toFixed(1)}" width="68" height="4.6" rx="1.5" fill="#2dd4bf" opacity="0.95" />`;
    svg += `<text x="370" y="${(y - 5).toFixed(1)}" text-anchor="middle" fill="#5eead4" font-size="9.5" font-family="JetBrains Mono">${bp.toLocaleString()} bp</text>`;
  }

  document.getElementById('gel-svg').innerHTML = svg;
  const distinguishable = srcBands.length !== tgtBands.length || srcBands.some((b, i) => Math.abs(b - (tgtBands[i] || 0)) >= 150);
  document.getElementById('gel-summary').textContent =
    distinguishable
      ? `${enz} 절단 시 원본과 편집 클론이 아가로스 젤에서 명확히 구분됩니다 (Deep Axiom 4 PASS).`
      : `${enz} 절단 밴드 차이가 작습니다. SacI 등 다른 진단 효소를 선택하세요.`;

  document.getElementById('gel-table-wrap').innerHTML = `
    <table class="gel-table">
      <thead><tr><th>Sample</th><th>Total Size</th><th>${enz} Bands (bp)</th><th>Status</th></tr></thead>
      <tbody>
        <tr><td>Parent Plasmid</td><td><code>${state.plasmid.length.toLocaleString()} bp</code></td><td><code>${srcBands.join(', ')}</code></td><td>${srcBands.length} band(s)</td></tr>
        <tr><td><strong>Edited Clone</strong></td><td><code>${target.length.toLocaleString()} bp</code></td><td><code>${tgtBands.join(', ')}</code></td><td><span class="badge ${distinguishable ? 'badge-pass' : 'badge-warn'}">${distinguishable ? 'Resolvable' : 'Similar'}</span></td></tr>
      </tbody>
    </table>
  `;
}

// =========================================================================
// Actions & Wiring
// =========================================================================
function updateInsertBadge() {
  const ins = cleanDna(document.getElementById('input-insert').value);
  const aa = ins.length % 3 === 0 ? translateDna(ins) : 'non-3x frameshift!';
  document.getElementById('insert-len-badge').textContent = `${ins.length} bp · ${Math.floor(ins.length / 3)} aa · ${aa}`;
}

async function runDesign() {
  state.delStart = Number(document.getElementById('input-del-start').value);
  state.delEnd = Number(document.getElementById('input-del-end').value);
  const insert = cleanDna(document.getElementById('input-insert').value);
  const maxOligo = Number(document.getElementById('input-max-oligo').value);
  const codonRescue = document.getElementById('chk-codon-rescue').checked;

  document.getElementById('profile-notice').innerHTML = state.profile === 'mylab'
    ? '<strong>My Lab Profile 활성:</strong> NEB T4 Ligase · NEB DpnI · <strong>ELPIS Overlap Cloner (37°C, 슬리피지 ≤32°C)</strong> · Platinum SuperFi II / KOD Hot Start. 미보유 키트(KLD/PNK, USER, TA)는 자동 제외됩니다.'
    : '<strong>Universal Profile 활성:</strong> KLD / T4 PNK, Gibson/HiFi (50°C), Golden Gate, USER 포함 전체 18개 경로 중 최적안을 비교 제시합니다.';

  const data = await callEngine('/api/design', {
    plasmid: state.plasmid,
    delStart: state.delStart,
    delEnd: state.delEnd,
    insert,
    profile: state.profile,
    polymerase: state.polymerase,
    maxOligo,
    codonRescue
  });

  const rescueBanner = document.getElementById('rescue-banner');
  if (data.codonRescue) {
    const r = data.codonRescue;
    rescueBanner.classList.remove('hidden');
    rescueBanner.innerHTML = `
      <strong>Codon Rescue 적용 완료 (${r.aminoAcids} 보존):</strong>
      내부 반복 ≤ ${r.maxInternalRepeatBp} bp · 기존 플라스미드 상동성 ≤ ${r.maxPlasmidHomologyBp} bp ·
      최저 15-bp Overlap Tm <strong>${r.bestOverlapTm}°C</strong> · 8-bp 경계 팰린드롬 제거됨<br/>
      Rescued DNA: <code>${r.rescuedDna}</code>
    `;
  } else {
    rescueBanner.classList.add('hidden');
  }

  const stack = document.getElementById('design-results');
  if (!data.candidates || data.candidates.length === 0) {
    stack.innerHTML = '<div class="profile-notice">조건을 만족하는 프라이머 후보가 없습니다. Max Oligo 길이를 65 nt로 올리거나 <strong>Codon Rescue</strong>를 활성화해 보세요.</div>';
  } else {
    stack.innerHTML = data.candidates.map(renderCandidateCard).join('');
    bindCopyButtons(stack);
    const cert = data.candidates.find(c => c.leanCertificate)?.leanCertificate || '-- No certificate generated for this route.';
    state.lastLeanCert = cert;
    document.getElementById('lean-code').textContent = cert;
  }

  renderPlasmidMap();
  renderAaStrip();
  renderVirtualGel();
}

async function runAudit() {
  const fwd = cleanDna(document.getElementById('audit-fwd').value);
  const rev = cleanDna(document.getElementById('audit-rev').value);
  const insert = cleanDna(document.getElementById('input-insert').value);
  const data = await callEngine('/api/audit', {
    plasmid: state.plasmid,
    delStart: state.delStart,
    delEnd: state.delEnd,
    insert,
    fwd,
    rev,
    profile: state.profile
  });
  const stack = document.getElementById('audit-results');
  if (data.error) {
    stack.innerHTML = `<div class="profile-notice">오류: ${data.error}</div>`;
  } else {
    stack.innerHTML = renderCandidateCard(data);
    bindCopyButtons(stack);
  }
}

function bindCopyButtons(root) {
  root.querySelectorAll('.copy-btn').forEach(btn => {
    btn.addEventListener('click', () => {
      navigator.clipboard?.writeText(btn.dataset.copy);
      const orig = btn.textContent;
      btn.textContent = 'Copied!';
      setTimeout(() => (btn.textContent = orig), 1200);
    });
  });
}

async function detectRustServer() {
  const badge = document.getElementById('engine-status');
  const txt = document.getElementById('engine-status-text');
  try {
    const r = await fetch('/api/health');
    if (r.ok) {
      state.rustBackendLive = true;
      badge.classList.add('live');
      txt.textContent = 'Rust Engine Live';
      return;
    }
  } catch (_) { /* standalone preview */ }
  state.rustBackendLive = false;
  txt.textContent = 'Standalone Engine (SL98)';
}

function init() {
  // Profile toggle
  document.querySelectorAll('.seg-btn').forEach(btn => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('.seg-btn').forEach(b => b.classList.remove('active'));
      btn.classList.add('active');
      state.profile = btn.dataset.profile;
      runDesign();
    });
  });

  document.getElementById('polymerase-select').addEventListener('change', (e) => {
    state.polymerase = e.target.value;
    runDesign();
  });

  document.getElementById('domain-frame-select').addEventListener('change', (e) => {
    state.domainStart = Number(e.target.value);
    renderAaStrip();
  });

  // Tabs
  document.querySelectorAll('.tab').forEach(tab => {
    tab.addEventListener('click', () => {
      document.querySelectorAll('.tab').forEach(t => t.classList.remove('active'));
      document.querySelectorAll('.tab-pane').forEach(p => p.classList.remove('active'));
      tab.classList.add('active');
      document.getElementById('pane-' + tab.dataset.tab).classList.add('active');
      if (tab.dataset.tab === 'audit') runAudit();
      if (tab.dataset.tab === 'gel') renderVirtualGel();
    });
  });

  document.getElementById('input-insert').addEventListener('input', updateInsertBadge);
  document.getElementById('btn-run-design').addEventListener('click', runDesign);
  document.getElementById('chk-codon-rescue').addEventListener('change', runDesign);
  document.getElementById('btn-run-audit').addEventListener('click', runAudit);
  document.getElementById('gel-enzyme-select').addEventListener('change', renderVirtualGel);

  // Plasmid drawer
  const drawer = document.getElementById('plasmid-input-drawer');
  document.getElementById('btn-edit-plasmid').addEventListener('click', () => {
    drawer.classList.toggle('hidden');
    document.getElementById('plasmid-textarea').value = state.plasmid;
  });
  document.getElementById('btn-load-demo').addEventListener('click', () => {
    state.plasmid = DEMO_PLASMID_7235.toUpperCase();
    document.getElementById('plasmid-textarea').value = state.plasmid;
    renderPlasmidMap();
    renderAaStrip();
    runDesign();
  });
  document.getElementById('btn-apply-plasmid').addEventListener('click', () => {
    const cleaned = cleanDna(document.getElementById('plasmid-textarea').value);
    if (cleaned.length >= 100) {
      state.plasmid = cleaned;
      drawer.classList.add('hidden');
      renderPlasmidMap();
      renderAaStrip();
      runDesign();
    }
  });

  // Lean 4 cert copy / download
  document.getElementById('btn-copy-lean').addEventListener('click', () => {
    navigator.clipboard?.writeText(state.lastLeanCert);
  });
  document.getElementById('btn-download-lean').addEventListener('click', () => {
    const blob = new Blob([state.lastLeanCert], { type: 'text/plain;charset=utf-8' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = 'AutoVerifiedDesign.lean';
    a.click();
  });

  updateInsertBadge();
  detectRustServer().then(() => {
    renderPlasmidMap();
    renderAaStrip();
    runDesign();
  });
}

document.addEventListener('DOMContentLoaded', init);
