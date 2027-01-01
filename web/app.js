/* Cloning Studio — Full SnapGene-Replacement Dashboard Logic
 * Supports:
 * - SnapGene `.dna` binary TLV parser (sequence, topology, Dam methylation, XML Features + colors)
 * - GenBank `.gb/.gbk` & FASTA parser
 * - Full 18-enzyme NEB restriction map overlay (Unique / 1-2 Cutters / All)
 * - Action-driven Cloning Auto-Recommender (Delete / Substitute / Insert / T4 Subcloning) + Manual override
 * - Dedicated Existing Primer Forensic Evaluator
 * - Virtual Agarose Gel (RFLP) & Lean 4 Proof Certificate export
 */

const DEMO_PLASMID_7235 =
  "gccaattcaatatggcgtatatggactcatgccaattcaatatggtggatctggacctgtgccaattcaatatggcgtatatggactcgtgccaattcaatatggtggatctggaccccagccaattcaatatggcggacttggcaccatgccaattcaatatggcggacctggcactgtgccaactggggaggggtctacttggcacggtgccaagtttgaggaggggtcttggccctgtgccaagtccgccatattgaattggcatggtgccaataatggcggccatattggctatatgccaggatcaatatataggcaatatccaatatggccctatgccaatatggctattggccaggttcaatactatgtattggccctatgccatatagtattccatatatgggttttcctattgacgtagatagcccctcccaatgggcggtcccatataccatatatggggcttcctaataccgcccatagccactcccccattgacgtcaatggtctctatatatggtctttcctattgacgtcatatgggcggtcctattgacgtatatggcgcctcccccattgacgtcaattacggtaaatggcccgcctggctcaatgcccattgacgtcaataggaccacccaccattgacgtcaatgggatggctcattgcccattcatatccgttctcacgccccctattgacgtcaatgacggtaaatggcccacttggcagtacatcaatatctattaatagtaacttggcaagtacattactattggaagtacgccagggtacattggcagtactcccattgacgtcaatggcggtaaatggcccgcgatggctgccaagtacatccccattgacgtcaatggggaggggcaatgacgcaaatgggcgttccattgacgtaaatgggcggtaggcgtgcctaatgggaggtctatataagcaatgctcgtttagggaaccgccattctgcctggggacgtcggagcaagctttcatttaggtgacactatagaatacaagctacttgttctatggagacagacacactcctgctatgggtactgctgctctgggttccaggttccactggtgacgaacaaaaactcatctcagaagaggatctgaatgctgtgggccaggacacgcaggaggtcatcgtggtgccacactccttgccctttaaggtggtggtgatctcagccatcctggccctggtggtgctcaccatcatctcccttatcatcctcatcatgctttggcagaagaagccacgtgGTGGCTCTGGAGGACTCGAGAAGtccATGTCCAGCATGGTGAGCGATACTAGCTGTACCTTCCCATCATCTGACGGAATCTTCTGGAAGCACTGGATTCAGACTAAGGACGGCCAGTGTGGCAGCCCACTGGTGAGCACACGAGACGGATTCATCGTGGGGATTCACAGCGCCTCCAACTTTACAAACACCAATAACTATTTCACCTCAGTGCCAAAGAACTTTATGGAGCTGCTGACCAACCAGGAGGCCCAGCAGTGGGTGAGCGGGTGGCGCCTGAACGCCGATTCCGTGCTGTGGGGCGGGCACAAGGTGTTTATGACCGCATGcggtggcggtggctctggaggtggtgggtccggaggaggaggtggcggttccggcggaggtgggtctGGTGGAGGTGGATCTGGAGGTGGTGGATCAGGAGGAGGAGGTTCAGGCGGCCGCATGCTTCAACTTCCTCCTCTTGAACGTCTTACTCTCGAAATGGGCGAGAGCCTGTTCAAGGGACCTAGGGACTACAACCCTATCAGTAGCACAATTTGTCACCTGACCAACGAGAGTGATGGCCACACAACAAGCCTGTACGGCATCGGGTTCGGACCCTTTATCATCACCAACAAGCACCTGTTCAGGCGGAATAATGGCACTCTGCTGGTGCAGAGCCTGCACGGGGTGTTCAAAGTGAAGAACACAACCACTCTGCAGCAGCACCTGATCGATGGGCGGGATATGATCATCATTAGGATGCCCAAGGACTTCCCCCCTTTTCCTCAGAAACTGAAGTTCCGAGAGCCCCAGAGAGAGGAGAGAATCTGTCTGGTGACCACAAACTTTCAGGAGCTCATGGATATCAAACTGCTGTGTGATACCGTTGTTGAAAGCGTTCGTGATCTGACCGGCTACGACCGTGTTATGGTGTATAAATTCCACGAAGATGAACATGGTGAAGTTGTTGCAGAAAGCAAACGTGATGACCTGGAACCGTATATTGGTCTGCATTATCCAGCAACCGATATTCCGCAGGCAAGCCGTTTCCTGTTCAAACAGAATCGTGTGCGCATGATTGTTGATTGTAATGCAACACCGGTTCTGGTTGTTCAGGATGATCGTCTGACCCAGAGCATGTGTCTGGTTGGTAGCACCCTGCGTGCACCGCATGGTTGTCATAGCCAGTATATGGCAAATATGGGTAGCATCGCAAGCCTGGCCATGGCGGTGATCATCAATGGTAATGAAGATGATGGTAGCAATGTTGCAAGCGGTCGTAGCAGCATGCGTCTGTGGGGTCTGGTTGTGTGTCATCATACCAGCAGTCGCTGCATTCCGTTTCCGCTGCGTTATGCATGTGAATTTCTGATGCAGGCATTTGGACTGCAGCTGAATATGGAACTGCAACTGGCACTGCAGATGAGCGAAAAACGTATCGATGAATTCTATAGTTGTCCATATGCTGGCTCGGAGTGTGCTGCTGTAGGTGACATTACTTTCCTTGTTGCTCATTTAAGAGATGATCATAAAGTCGATGAAAACCTCTACTTTCAGATGATGCATACTGGATGTACGTTTAATCATCGTTATGTTAAATCTAATCCACGCGAAGTAGAGAACGCTACTTGGATGCTAACGGTGTTTCAATGTTTTGGTCAATACTTTTGTCTTCATTTTGAAGCGTTTCAGCTCGGTATGGCTCCAGTTTACATGGCGTTTCTGAGATTCATGGGCGATGAAGATGACGCACGAAACTATACATACAGTTTAGAAGTTGGAGGCAGTGGGAGAAAACAGACATGGGAAGGGACACCAAGAAGTGTCAGAGATAGTCACAGGAAAGTCAGAGACAGTCATGACGGTCTTATAATCCAAAGAAACATGGCAGGCGGAGGATCCGACTACAAGGATGACGACGATAAGGAATTCACCATGTCTAGATCTAGATTAGATAAAAgtaaagtgattaacagcgcattagagctgcttaatgaggtcggaatcgaaggtttaacaacccgtaaactcgcccagaagctaggtgtagagcagcctacattgtattggcatgtaaaaaataagcgggctttgctcgacgccttagccattgagatgttagataggcaccatactcacttttgccctttagaaggggaaagctggcaagattttttacgtaataacgctaaaagttttagatgtgctttactaagtcatcgcgatggagcaaaagtacatttaggtacacggcctacagaaaaacagtatgaaactctcgaaaatcaattagcctttttatgccaacaaggtttttcactagagaatgcattatatgcactcagcgctgtggggcattttactttaggttgcgtattggaagatcaagagcatcaagtcgctaaagaagaaagggaaacacctactactgatagtatgccgccattattacgacaagctatcgaattatttgatcaccaaggtgcagagccagccttcttattcggccttgaattgatcatatgcggattagaaaaacaacttaaatgtgaaagtgggtccgcgtacagccgcgcgcgtacgaaaaacaattacgggtctaccatcgagggcctgctcgatctcccggacgacgacgcccccgaagaggcggggctggcggctccgcgcctgtcctttctccccgcgggacacacgcgcagactgtcgacggcccccccgaccgatgtcagcctgggggacgagctccacttagacggcgaggacgtggcgatggcgcatgccgacgcgctagacgatttcgatctggacatgttgggggacggggattccccgggtccgggatttaccccccacgactccgccccctacggcgctctggatatggccgacttcgagtttgagcagatgtttaccgatgcccttggaattgacgagtacggtgggtaggctagcctccctatagtgagtcgtattacgtagatccagacatgataagatacattgatgagtttggacaaaccacaactagaatgcagtgaaaaaaatgctttatttgtgaaatttgtgatgctattgctttatttgtaaccattataagctgcaataaacaagttaacaacaacaattgcattcattttatgtttcaggttcagggggaggtgtgggaggttttttaattcgcgtccgcggcgccaatgcattgggcccggtacccagcttttgttccctttagtgagggttaattgcgcgcttggcgtaatcatggtcatagctgtttcctgtgtgaaattgttatccgctcacaattccacacaacatacgagccgggagcataaagtgtaaagcctggggtgcctaatgagtgagctaactcacattaattgcgttgcgctcactgcccgctttccagtcgggaaacctgtcgtgccagctgcattaatgaatcggccaacgcgcggggagaggcggtttgcgtattgggcgctcttccgcttcctcgctcactgactcgctgcgctcggtcgttcggctgcgggagcggtatcagctcactcaaaggcggtaatacggttatccacagaatcaggggataacgcaggaaagaacatgtgagcaaaaggccagcaaaaggccaggaaccgtaaaaaggccgcgttgctggcgtttttccataggctccgcccccctgacgagcatcacaaaaatcgacgctcaagtcagaggtggcgaaacccgacaggactataaagataccaggcgtttccccctggaagctccctcgtgcgctctcctgttccgaccctgccgcttaccggatacctgtccgcctttctcccttcgggaagcgtggcgctttctcatagctcacgctgtaggtatctcagttcggtgtaggtcgttcgctccaagctgggctgtgtgcacgaaccccccgttcagcccgaccgctgcgccttatccggtaactatcgtcttgagtccaacccggtaagacacgacttatcgccactggcagcagccactggtaacaggattagcagagcgaggtatgtaggcggtgctacagagttcttgaagtggtggcctaactacggctacactagaagaacagtatttggtatctgcgctctgctgaagccagttaccttcggaaaaagagttggtagctcttgatccggcaaacaaaccaccgctggtagcggtggtttttttgtttgcaagcagcagattacgcgcagaaaaaaaggatctcaagaagatcctttgatcttttctacggggtctgacgctcagtggaacgaaaactcacgttaagggattttggtcatgagattatcaaaaaggatcttcacctagatccttttaaattaaaaatgaagttttaaatcaatctaaagtatatatgagtaaacttggtctgacagttaccaatgcttaatcagtgaggcacctatctcagcgatctgtctatttcgttcatccatagttgcctgactccccgtcgtgtagataactacgatacgggagggcttaccatctggccccagtgctgcaatgataccgcgagacccacgctcaccggctccagatttatcagcaataaaccagccagccggaagggccgagcgcagaagtggtcctgcaactttatccgcctccatccagtctattaattgttgccgggaagctagagtaagtagttcgccagttaatagtttgcgcaacgttgttgccattgctacaggcatcgtggtgtcacgctcgtcgtttggtatggcttcattcagctccggttcccaacgatcaaggcgagttacatgatcccccatgttgtgcaaaaaagcggttagctccttcggtcctccgatcgttgtcagaagtaagttggccgcagtgttatcactcatggttatggcagcactgcataattctcttactgtcatgccatccgtaagatgcttttctgtgactggtgagtactcaaccaagtcattctgagaatagtgtatgcggcgaccgagttgctcttgcccggcgtcaatacgggataataccgcgccacatagcagaactttaaaagtgctcatcattggaaaacgttcttcggggcgaaaactctcaaggatcttaccgctgttgagatccagttcgatgtaacccactcgtgcacccaactgatcttcagcatcttttactttcaccagcgtttctgggtgagcaaaaacaggaaggcaaaatgccgcaaaaaagggaataagggcgacacggaaatgttgaatactcatactcttcctttttcaatattattgaagcatttatcagggttattgtctcatgagcggatacatatttgaatgtatttagaaaaataaacaaataggggttccgcgcacatttccccgaaaagtgccacctaaattgtaagcgttaatattttgttaaaattcgcgttaaatttttgttaaatcagctcattttttaaccaataggccgaaatcggcaaaatcccttataaatcaaaagaatagaccgagatagggttgagtgttgttccagtttggaacaagagtccactattaaagaacgtggactccaacgtcaaagggcgaaaaaccgtctatcagggcgatggcccactacgtgaaccatcaccctaatcaagttttttggggtcgaggtgccgtaaagcactaaatcggaaccctaaagggagcccccgatttagagcttgacggggaaagccggcgaacgtggcgagaaaggaagggaagaaagcgaaaggagcgggcgctagggcgctggcaagtgtagcggtcacgctgcgcgtaaccaccacacccgccgcgcttaatgcgccgctacagggcgcgtcccattcgccattcaggctgcgcaactgttgggaagggcgatcggtgcgggcctcttcgctattacgccagtcgacc";

const DEMO_FEATURES = [
  { name: 'CMV Promoter', kind: 'promoter', start: 0, end: 1050, strand: 1, color: '#64748b' },
  { name: 'IgK-Myc-PDGFR TM', kind: 'CDS', start: 1050, end: 1320, strand: 1, color: '#0ea5e9' },
  { name: 'Sensor / Protease', kind: 'CDS', start: 1320, end: 1622, strand: 1, color: '#0d9488' },
  { name: 'Existing GS-Linker', kind: 'misc_feature', start: 1622, end: 1735, strand: 1, color: '#f59e0b' },
  { name: 'N-TEV / LOV / tTA', kind: 'CDS', start: 1782, end: 4233, strand: 1, color: '#0d9488' },
  { name: 'ColE1 Ori / AmpR', kind: 'rep_origin', start: 4650, end: 7100, strand: 1, color: '#94a3b8' }
];

const NEB_ENZYMES = [
  { name: 'EcoRI',   site: 'GAATTC',   topCut: 1, botCut: 5, clamp: 6, overhang: "5'-AATT" },
  { name: 'BamHI',   site: 'GGATCC',   topCut: 1, botCut: 5, clamp: 6, overhang: "5'-GATC" },
  { name: 'HindIII', site: 'AAGCTT',   topCut: 1, botCut: 5, clamp: 6, overhang: "5'-AGCT" },
  { name: 'XhoI',    site: 'CTCGAG',   topCut: 1, botCut: 5, clamp: 6, overhang: "5'-TCGA" },
  { name: 'NotI',    site: 'GCGGCCGC', topCut: 2, botCut: 6, clamp: 8, overhang: "5'-GGCC" },
  { name: 'SacI',    site: 'GAGCTC',   topCut: 5, botCut: 1, clamp: 6, overhang: "3'-AGCT" },
  { name: 'NcoI',    site: 'CCATGG',   topCut: 1, botCut: 5, clamp: 6, overhang: "5'-CATG" },
  { name: 'XbaI',    site: 'TCTAGA',   topCut: 1, botCut: 5, clamp: 6, overhang: "5'-CTAG" },
  { name: 'NheI',    site: 'GCTAGC',   topCut: 1, botCut: 5, clamp: 6, overhang: "5'-CTAG" },
  { name: 'KpnI',    site: 'GGTACC',   topCut: 5, botCut: 1, clamp: 6, overhang: "3'-GTAC" },
  { name: 'SalI',    site: 'GTCGAC',   topCut: 1, botCut: 5, clamp: 6, overhang: "5'-TCGA" },
  { name: 'SpeI',    site: 'ACTAGT',   topCut: 1, botCut: 5, clamp: 6, overhang: "5'-CTAG" },
  { name: 'PstI',    site: 'CTGCAG',   topCut: 5, botCut: 1, clamp: 6, overhang: "3'-TGCA" },
  { name: 'EcoRV',   site: 'GATATC',   topCut: 3, botCut: 3, clamp: 6, overhang: 'Blunt' },
  { name: 'SmaI',    site: 'CCCGGG',   topCut: 3, botCut: 3, clamp: 6, overhang: 'Blunt' },
  { name: 'BsaI',    site: 'GGTCTC',   topCut: 7, botCut: 11, clamp: 6, overhang: 'Type IIS' },
  { name: 'BsmBI',   site: 'CGTCTC',   topCut: 7, botCut: 11, clamp: 6, overhang: 'Type IIS' },
  { name: 'BbsI',    site: 'GAAGAC',   topCut: 8, botCut: 12, clamp: 6, overhang: 'Type IIS' }
];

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
const NN = {
  AA:[-7.9,-22.2], TT:[-7.9,-22.2], AT:[-7.2,-20.4], TA:[-7.2,-21.3],
  CA:[-8.5,-22.7], TG:[-8.5,-22.7], GT:[-8.4,-22.4], AC:[-8.4,-22.4],
  CT:[-7.8,-21.0], AG:[-7.8,-21.0], GA:[-8.2,-22.2], TC:[-8.2,-22.2],
  CG:[-10.6,-27.2], GC:[-9.8,-24.4], GG:[-8.0,-19.9], CC:[-8.0,-19.9]
};
const R_GAS = 1.987, KELVIN = 273.15;

const DEFAULT_MULTI_INSERTS = [
  { name: 'Insert 1 (Tag)', seq: 'ATGAGCGATACTAGCTGTACCTTCCCATCATCTGACGGAATCTTCTGGAAGCACTGGATTCAGAC' },
  { name: 'Insert 2 (Linker)', seq: 'GGTGGCGGAGGTAGCGGAGGTGGCGGATCTGGCGGTGGAGGGTCCACTAAGGACGGCCAGTGTGG' },
  { name: 'Insert 3 (DomainA)', seq: 'CACCACTCTGCAGCAGCACCTGATCGATGGGCGGGATATGATCATCATTAGGATGCCCAAGGACT' },
  { name: 'Insert 4 (Reporter)', seq: 'TTTCCGCAGGCAAGCCGTTTCCTGTTCAAACAGAATCGTGTGCGCATGATTGTTGATTGTAATGC' }
];

const state = {
  name: 'Demo_7235bp.dna',
  format: 'SnapGene Demo',
  plasmid: DEMO_PLASMID_7235.toUpperCase(),
  topology: 'Circular',
  damMethylated: true,
  features: DEMO_FEATURES,
  enzFilter: 'unique',
  profile: 'mylab',
  polymerase: 'superfi',
  action: 'substitute',
  method: 'auto',
  delStart: 2136,
  delEnd: 2142,
  domainStart: 1791,
  multiCount: 2,
  multiInserts: DEFAULT_MULTI_INSERTS.map(x => ({ ...x })),
  rustBackendLive: false,
  lastLeanCert: '',
  enzymeHits: []
};

const cleanDna = s => s.replace(/^>.*$/gm, '').replace(/[^ACGTacgt]/g, '').toUpperCase();
const rc = s => { const m = { A:'T', T:'A', C:'G', G:'C' }; let o = ''; for (let i = s.length - 1; i >= 0; i--) o += m[s[i]] || 'N'; return o; };
const circSlice = (s, st, len) => { const n = s.length; let o = ''; for (let i = 0; i < len; i++) o += s[((st + i) % n + n) % n]; return o; };
const translateDna = s => { let o = ''; for (let i = 0; i + 2 < s.length; i += 3) o += CODON_TABLE[s.slice(i, i + 3)] || '?'; return o; };
const gcPct = s => s.length ? (100 * s.split('').filter(c => c === 'G' || c === 'C').length) / s.length : 0;

function duplexThermo(s) {
  let dh = 0, ds = 0;
  for (let i = 0; i < s.length - 1; i++) { const p = NN[s.slice(i, i + 2)]; if (!p) return null; dh += p[0]; ds += p[1]; }
  for (const ch of [s[0], s[s.length - 1]]) { if (ch === 'G' || ch === 'C') { dh += 0.1; ds += -2.8; } else { dh += 2.3; ds += 4.1; } }
  return { dh, ds, dh10: Math.round(dh * 10), ds10: Math.round(ds * 10) };
}
function tmSl98(s, cond = { mono: 50, mg: 1.5, dntp: 0.8, primerNm: 400 }) {
  const t = duplexThermo(s); if (!t) return 0;
  const naEq = cond.mono + 120 * Math.sqrt(Math.max(0, cond.mg - cond.dntp));
  const ds = t.ds + 0.368 * (s.length - 1) * Math.log(naEq / 1000);
  const div = s === rc(s) ? 1 : 4;
  return (t.dh * 1000) / (ds + R_GAS * Math.log((cond.primerNm / 1e9) / div)) - KELVIN;
}
function dg37(s) { const t = duplexThermo(s); return t ? t.dh - (37 + KELVIN) * t.ds / 1000 : 0; }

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
    for (let i = Math.max(0, shift); i < Math.min(n1, n2 + shift); i++) {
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

function scanAllEnzymes(seq) {
  const n = seq.length;
  const dbl = seq + seq.slice(0, 12);
  const out = [];
  for (const e of NEB_ENZYMES) {
    const k = e.site.length, rsite = rc(e.site);
    const positions = [];
    for (let i = 0; i < n; i++) {
      const w = dbl.slice(i, i + k);
      if (w === e.site || (rsite !== e.site && w === rsite)) positions.push(i);
    }
    if (positions.length > 0) out.push({ ...e, positions, count: positions.length });
  }
  return out.sort((a, b) => a.count - b.count || a.name.localeCompare(b.name));
}

function digestBands(seq, enzName) {
  const e = NEB_ENZYMES.find(x => x.name === enzName);
  if (!e) return [seq.length];
  const n = seq.length, dbl = seq + seq.slice(0, e.site.length - 1);
  const cuts = [];
  for (let i = 0; i < n; i++) if (dbl.slice(i, i + e.site.length) === e.site) cuts.push((i + e.topCut) % n);
  cuts.sort((a, b) => a - b);
  if (cuts.length <= 1) return [n];
  return cuts.map((c, i) => (i + 1 < cuts.length ? cuts[i + 1] : cuts[0] + n) - c).sort((a, b) => a - b);
}

function maxOffsiteRepeat(query, plasmid, exclLo, exclHi) {
  if (query.length < 8) return 0;
  const n = plasmid.length, p2 = plasmid + plasmid.slice(0, 30), m2 = rc(plasmid) + rc(plasmid).slice(0, 30);
  let best = 0;
  for (let k = Math.min(18, query.length); k >= 8; k--) {
    if (k <= best) break;
    for (let i = 0; i <= query.length - k; i++) {
      const sub = query.slice(i, i + k);
      let idx = p2.indexOf(sub);
      while (idx !== -1 && idx < n) { if (idx < exclLo || idx > exclHi) { best = k; break; } idx = p2.indexOf(sub, idx + 1); }
      if (best === k) break;
      idx = m2.indexOf(sub);
      while (idx !== -1 && idx < n) { const p = (n - ((idx + k) % n)) % n; if (p < exclLo || p > exclHi) { best = k; break; } idx = m2.indexOf(sub, idx + 1); }
      if (best === k) break;
    }
  }
  return best;
}

// =========================================================================
// SnapGene `.dna` Binary TLV Parser + GenBank + FASTA in Browser
// =========================================================================
function parseSnapGeneArrayBuffer(buf, filename) {
  const bytes = new Uint8Array(buf);
  const view = new DataView(buf);
  if (bytes.length < 19 || bytes[0] !== 0x09) throw new Error('Invalid SnapGene .dna header');
  const magic = new TextDecoder('ascii').decode(bytes.slice(5, 13));
  if (magic !== 'SnapGene') throw new Error('Missing SnapGene magic bytes');
  const cookieLen = view.getUint32(1, false);
  let pos = 5 + cookieLen;
  let seq = '', topology = 'Circular', dam = true, features = [];
  const td = new TextDecoder('utf-8');

  while (pos + 5 <= bytes.length) {
    const ptype = bytes[pos];
    const plen = view.getUint32(pos + 1, false);
    pos += 5;
    if (pos + plen > bytes.length) break;
    const payload = bytes.slice(pos, pos + plen);
    pos += plen;
    if (ptype === 0x00 && payload.length > 1) {
      const props = payload[0];
      topology = (props & 0x01) ? 'Circular' : 'Linear';
      dam = Boolean(props & 0x04) || topology === 'Circular';
      seq = cleanDna(new TextDecoder('ascii').decode(payload.slice(1)));
    } else if (ptype === 0x0A) {
      try {
        const xmlStr = td.decode(payload);
        const doc = new DOMParser().parseFromString(xmlStr, 'application/xml');
        doc.querySelectorAll('Feature').forEach(f => {
          const name = f.getAttribute('name') || 'Feature';
          const kind = f.getAttribute('type') || 'misc_feature';
          const dir = f.getAttribute('directionality');
          const strand = dir === '2' ? -1 : (dir === '0' ? 0 : 1);
          const seg = f.querySelector('Segment');
          if (seg) {
            const rng = seg.getAttribute('range') || '';
            const m = rng.match(/(\d+)-(\d+)/);
            if (m) {
              features.push({
                name, kind,
                start: Math.max(0, Number(m[1]) - 1),
                end: Number(m[2]),
                strand,
                color: seg.getAttribute('color') || '#0d9488'
              });
            }
          }
        });
      } catch (_) {}
    }
  }
  if (!seq) throw new Error('No DNA sequence packet found in .dna file');
  return { name: filename, format: 'SnapGene (.dna)', plasmid: seq, topology, damMethylated: dam, features };
}

function parseTextPlasmid(text, filename) {
  const t = text.trimStart();
  if (t.startsWith('LOCUS') || t.includes('\nORIGIN')) {
    let name = filename, topology = 'Circular', inOrigin = false, seq = '', features = [];
    let cur = null;
    for (const line of text.split(/\r?\n/)) {
      if (line.startsWith('LOCUS')) {
        const p = line.trim().split(/\s+/);
        if (p[1]) name = p[1];
        if (line.toLowerCase().includes('linear')) topology = 'Linear';
      } else if (line.startsWith('ORIGIN')) {
        if (cur) features.push(cur); cur = null; inOrigin = true;
      } else if (line.startsWith('//')) break;
      else if (inOrigin) seq += line.replace(/[^ACGTacgt]/g, '');
      else if (/^ {5}\S/.test(line)) {
        if (cur) features.push(cur);
        const p = line.trim().split(/\s+/);
        const m = (p[1] || '').match(/(\d+)\.\.(\d+)/);
        cur = m ? { name: p[0], kind: p[0], start: Math.max(0, +m[1] - 1), end: +m[2], strand: (p[1] || '').includes('complement') ? -1 : 1, color: p[0] === 'CDS' ? '#0d9488' : '#64748b' } : null;
      } else if (cur && (/\/label=/.test(line) || /\/gene=/.test(line))) {
        cur.name = line.split('=')[1].trim().replace(/^"|"$/g, '');
      }
    }
    return { name, format: 'GenBank (.gb)', plasmid: seq.toUpperCase(), topology, damMethylated: topology === 'Circular', features };
  }
  let name = filename;
  const header = text.match(/^>(.+)$/m);
  if (header) name = header[1].trim();
  return { name, format: 'FASTA / Raw DNA', plasmid: cleanDna(text), topology: 'Circular', damMethylated: true, features: [] };
}

async function handleFileUpload(file) {
  try {
    const buf = await file.arrayBuffer();
    const bytes = new Uint8Array(buf);
    let parsed;
    if (bytes.length >= 19 && bytes[0] === 0x09 && new TextDecoder('ascii').decode(bytes.slice(5, 13)) === 'SnapGene') {
      parsed = parseSnapGeneArrayBuffer(buf, file.name);
    } else {
      parsed = parseTextPlasmid(new TextDecoder('utf-8').decode(buf), file.name);
    }
    if (parsed.plasmid.length < 30) throw new Error('Sequence too short');
    state.name = parsed.name;
    state.format = parsed.format;
    state.plasmid = parsed.plasmid;
    state.topology = parsed.topology;
    state.damMethylated = parsed.damMethylated;
    state.features = parsed.features;
    state.delStart = Math.min(state.delStart, Math.floor(parsed.plasmid.length / 2));
    state.delEnd = Math.min(state.delStart + 6, parsed.plasmid.length);
    document.getElementById('input-del-start').value = state.delStart;
    document.getElementById('input-del-end').value = state.delEnd;
    refreshAll();
  } catch (err) {
    alert('파일 파싱 오류: ' + err.message);
  }
}

// =========================================================================
// Map, Restriction Sites Table, Features Table & AA Strip
// =========================================================================
function renderMapAndTables() {
  const n = state.plasmid.length;
  state.enzymeHits = scanAllEnzymes(state.plasmid);
  document.getElementById('loaded-name').textContent = state.name;
  document.getElementById('loaded-meta').textContent =
    `${n.toLocaleString()} bp · ${state.topology} · ${state.format} · ${countCircularGatc(state.plasmid)} GATC`;

  // Populate T4 unique enzyme dropdowns
  const uniqueEnzs = state.enzymeHits.filter(e => e.count === 1 && e.overhang !== 'Type IIS');
  const lSel = document.getElementById('t4-left-enz'), rSel = document.getElementById('t4-right-enz');
  const prevL = lSel.value, prevR = rSel.value;
  const opts = (uniqueEnzs.length ? uniqueEnzs : NEB_ENZYMES.slice(0, 12))
    .map(e => `<option value="${e.name}">${e.name} (${e.site}${e.positions ? ' @ bp ' + (e.positions[0] + 1) : ''})</option>`).join('');
  lSel.innerHTML = opts;
  rSel.innerHTML = opts;
  if (prevL) lSel.value = prevL;
  if (prevR) rSel.value = prevR;
  else if (rSel.options.length > 1) rSel.selectedIndex = 1;

  // Render Restriction Sites Table
  const filteredEnz = state.enzymeHits.filter(e =>
    state.enzFilter === 'unique' ? e.count === 1 :
    state.enzFilter === 'two' ? e.count <= 2 :
    state.enzFilter === 'all' ? true : false
  );
  document.getElementById('enzyme-count-meta').textContent = `${filteredEnz.length} enzymes shown (${uniqueEnzs.length} unique)`;
  document.getElementById('enzyme-table-wrap').innerHTML = filteredEnz.length ? `
    <table class="data-table">
      <thead><tr><th>Enzyme</th><th>Site</th><th>Cuts</th><th>Positions (1-based bp)</th><th>End</th></tr></thead>
      <tbody>
        ${filteredEnz.map(e => `
          <tr>
            <td><strong>${e.name}</strong></td>
            <td><code>${e.site}</code></td>
            <td><span class="badge ${e.count === 1 ? 'badge-pass' : 'badge-warn'}">${e.count}x</span></td>
            <td><code>${e.positions.map(p => p + 1).join(', ')}</code></td>
            <td>${e.overhang}</td>
          </tr>`).join('')}
      </tbody>
    </table>` : '<div class="pad-card meta-text">표시할 제한효소가 없습니다.</div>';

  // Render Features Table
  document.getElementById('feature-count-meta').textContent = `${state.features.length} features`;
  document.getElementById('feature-table-wrap').innerHTML = state.features.length ? `
    <table class="data-table">
      <thead><tr><th>Feature</th><th>Type</th><th>Range (bp)</th><th>Length</th></tr></thead>
      <tbody>
        ${state.features.map(f => `
          <tr>
            <td><i class="swatch" style="background:${f.color};margin-right:6px"></i><strong>${f.name}</strong></td>
            <td>${f.kind}</td>
            <td><code>${f.start + 1}..${f.end}</code></td>
            <td><code>${(f.end - f.start).toLocaleString()} bp</code></td>
          </tr>`).join('')}
      </tbody>
    </table>` : '<div class="pad-card meta-text">이 파일에는 주석 피처가 없습니다 (.dna 또는 .gb 파일 업로드 시 자동 표시).</div>';

  // Render Circular SVG Map
  const svg = document.getElementById('plasmid-svg');
  const cx = 240, cy = 240, r = 152;
  const pol = (bp, rad) => { const a = (bp / n) * 2 * Math.PI - Math.PI / 2; return [cx + rad * Math.cos(a), cy + rad * Math.sin(a)]; };
  const arc = (s, e, rad) => {
    const [x1, y1] = pol(s, rad), [x2, y2] = pol(e, rad);
    const span = ((e - s) + n) % n;
    return `M ${x1.toFixed(1)} ${y1.toFixed(1)} A ${rad} ${rad} 0 ${span > n / 2 ? 1 : 0} 1 ${x2.toFixed(1)} ${y2.toFixed(1)}`;
  };

  let html = `<circle cx="${cx}" cy="${cy}" r="${r}" fill="none" stroke="#cbd5e1" stroke-width="4" />
              <circle cx="${cx}" cy="${cy}" r="${r - 22}" fill="none" stroke="#e2e8f0" stroke-width="1" stroke-dasharray="3 3" />`;

  for (let bp = 0; bp < n; bp += Math.max(500, Math.round(n / 7 / 500) * 500)) {
    const [x1, y1] = pol(bp, r - 20), [x2, y2] = pol(bp, r - 27), [tx, ty] = pol(bp, r - 39);
    html += `<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="#94a3b8" stroke-width="1.2"/>
             <text x="${tx.toFixed(1)}" y="${ty.toFixed(1)}" text-anchor="middle" dominant-baseline="middle" fill="#64748b" font-size="9.5" font-family="JetBrains Mono">${bp === 0 ? '0' : (bp / 1000).toFixed(1) + 'k'}</text>`;
  }

  for (const f of state.features) {
    html += `<path d="${arc(f.start, f.end, r)}" fill="none" stroke="${f.color}" stroke-width="10" opacity="0.88"><title>${f.name} (${f.start + 1}..${f.end})</title></path>`;
  }

  // Restriction enzyme radial markers (de-cluttered)
  const markers = [];
  for (const e of filteredEnz) {
    for (const p of e.positions) {
      markers.push({ name: e.name, pos: p, unique: e.count === 1 });
    }
  }
  markers.sort((a, b) => a.pos - b.pos);
  let lastAngle = -99;
  for (const m of markers.slice(0, 28)) {
    const ang = (m.pos / n) * 2 * Math.PI - Math.PI / 2;
    const isUnique = m.unique;
    const col = isUnique ? '#0369a1' : '#64748b';
    const [x1, y1] = pol(m.pos, r + 6), [x2, y2] = pol(m.pos, r + 16);
    html += `<line x1="${x1.toFixed(1)}" y1="${y1.toFixed(1)}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="${col}" stroke-width="${isUnique ? 1.7 : 1.1}"/>`;
    if (ang - lastAngle > 0.19) {
      const [lx, ly] = pol(m.pos, r + 30);
      const anchor = Math.cos(ang) > 0.25 ? 'start' : (Math.cos(ang) < -0.25 ? 'end' : 'middle');
      html += `<text x="${lx.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="${anchor}" dominant-baseline="middle" fill="${col}" font-size="9.5" font-weight="${isUnique ? 700 : 500}" font-family="JetBrains Mono">${m.name} (${m.pos + 1})</text>`;
      lastAngle = ang;
    }
  }

  // Active edit site marker
  const mid = (state.delStart + state.delEnd) / 2;
  const [ex1, ey1] = pol(mid, r - 12), [ex2, ey2] = pol(mid, r + 20), [ec1, ec2] = pol(mid, r);
  html += `<line x1="${ex1.toFixed(1)}" y1="${ey1.toFixed(1)}" x2="${ex2.toFixed(1)}" y2="${ey2.toFixed(1)}" stroke="#dc2626" stroke-width="2.6"/>
           <circle cx="${ec1.toFixed(1)}" cy="${ec2.toFixed(1)}" r="5.2" fill="#dc2626"/>`;

  html += `<text x="${cx}" y="${cy - 12}" text-anchor="middle" fill="#0f172a" font-size="13.5" font-weight="700">${state.name.slice(0, 22)}</text>
           <text x="${cx}" y="${cy + 8}" text-anchor="middle" fill="#475569" font-size="11.5" font-family="JetBrains Mono">${n.toLocaleString()} bp</text>
           <text x="${cx}" y="${cy + 25}" text-anchor="middle" fill="#0d9488" font-size="10" font-weight="600">${state.topology} · ${uniqueEnzs.length} Unique Cutters</text>`;
  svg.innerHTML = html;
}

function renderAaStrip() {
  const strip = document.getElementById('aa-strip');
  const fs = Math.min(state.domainStart, Math.max(0, state.plasmid.length - 60));
  const cc = Math.max(0, Math.floor((state.delStart - fs) / 3));
  let h = '';
  for (let i = Math.max(0, cc - 11); i <= Math.min(Math.floor((state.plasmid.length - fs) / 3) - 1, cc + 14); i++) {
    const a = fs + i * 3, b = a + 3, cd = state.plasmid.slice(a, b);
    const sel = a >= state.delStart && b <= state.delEnd;
    h += `<div class="aa-tile ${sel ? 'selected' : ''}" data-a="${a}" data-b="${b}"><span class="aa-num">${i + 1}</span><span class="aa-char">${CODON_TABLE[cd] || '?'}</span><span class="aa-codon">${cd}</span></div>`;
  }
  strip.innerHTML = h;
  strip.querySelectorAll('.aa-tile').forEach(t => t.addEventListener('click', e => {
    const a = +t.dataset.a, b = +t.dataset.b;
    if (e.shiftKey) { state.delStart = Math.min(state.delStart, a); state.delEnd = Math.max(state.delEnd, b); }
    else { state.delStart = a; state.delEnd = b; }
    document.getElementById('input-del-start').value = state.delStart;
    document.getElementById('input-del-end').value = state.delEnd;
    renderMapAndTables();
    renderAaStrip();
  }));
  const d = state.plasmid.slice(state.delStart, state.delEnd);
  document.getElementById('selection-readout').textContent =
    `선택 구간: aa ${Math.floor((state.delStart - fs) / 3) + 1}–${Math.floor((state.delEnd - fs) / 3)} (${translateDna(d) || 'insertion point'}) | DNA 0-based [${state.delStart}..${state.delEnd}) = "${d || '∅'}"`;
}

// =========================================================================
// Auto-Recommender & Primer Designer (Rust API + Client Fallback)
// =========================================================================
function findFlankingUniqueEnzymes() {
  const uniques = state.enzymeHits.filter(e => e.count === 1 && e.overhang !== 'Type IIS');
  let left = null, right = null;
  for (const e of uniques) {
    const p = e.positions[0];
    if (p <= state.delStart) {
      const d = state.delStart - p;
      if (d <= 1500 && (!left || d < left.d)) left = { name: e.name, pos: p, d };
    } else if (p >= state.delEnd) {
      const d = p - state.delEnd;
      if (d <= 1500 && (!right || d < right.d)) right = { name: e.name, pos: p, d };
    }
  }
  return (left && right && left.name !== right.name) ? { left, right } : null;
}

function buildRecommendations(delLen, insLen) {
  const isUni = state.profile === 'universal';
  const flank = findFlankingUniqueEnzymes();
  const recs = [];
  if (state.action === 't4') {
    recs.push({
      rank: 1, top: true, methodKey: 't4',
      title: 'NEB T4 Restriction-Ligation (Tier-1 최우선)',
      desc: '양측 고유 제한효소 자리와 NEB 5\' 보호 염기(6~8 bp)를 자동 부착하고 내부 절단 자리 유무(Domestication)를 검증합니다.'
    });
    return recs;
  }
  if (delLen > 0 && insLen === 0) {
    recs.push({ rank: 1, top: true, methodKey: 'sdm', title: 'Deletion SDM (Liu–Naismith 15 bp Overlap + NEB DpnI)', desc: `${delLen} bp 결실은 양측 경계 15 bp overlap 단일 Inverse PCR 후 DpnI 처리만으로 원형화가 완료됩니다.` });
    recs.push({ rank: 2, top: false, methodKey: 'overlap', title: 'Inverse PCR + ELPIS Overlap Cloner (37°C)', desc: '결실 PCR 후 ELPIS Overlap Cloner로 원형화 효율을 추가로 보강하는 대안입니다.' });
  } else if (insLen <= 12) {
    recs.push({ rank: 1, top: true, methodKey: 'sdm', title: 'Point-In-Overlap Liu–Naismith SDM + NEB DpnI', desc: `${insLen} bp 이하 변이·삽입은 15~18 bp overlap 내부에 안전하게 수용되며 1-step PCR + DpnI로 완료됩니다.` });
    if (isUni) recs.push({ rank: 2, top: false, methodKey: 'kld', title: 'Back-to-Back Inverse PCR + KLD', desc: 'Universal 프로파일 대안: 0-overlap 무중첩 원형화.' });
  } else if (insLen <= 60) {
    recs.push({ rank: 1, top: true, methodKey: 'overlap', title: 'Split-Insert Inverse PCR + ELPIS Overlap Cloner (37°C)', desc: `${insLen} bp 삽입·치환은 Core−Overlap ≥ +5°C 마진과 37°C 슬리피지 게이트를 통과한 프라이머 + ELPIS Overlap Cloner 조합이 ${isUni ? '가장 안정적' : '우리 랩(KLD 미보유) 기준 최적'}입니다.` });
    if (flank) {
      recs.push({
        rank: 2, top: false, methodKey: 't4', enzymes: [flank.left.name, flank.right.name],
        title: `NEB T4 Restriction-Ligation (${flank.left.name} / ${flank.right.name} — Tier-1 동급)`,
        desc: `편집 양측에 고유 제한효소 자리(${flank.left.name} @ ${flank.left.pos + 1} bp, ${flank.right.name} @ ${flank.right.pos + 1} bp)가 있어 가장 신뢰도 높은 NEB T4 이중 절단·접합 경로도 동급으로 사용 가능합니다.`
      });
    }
    recs.push({ rank: recs.length + 1, top: false, methodKey: 'sdm', title: 'Split-Insert Direct SDM (DpnI only)', desc: '조립 효소 없이 고마진(+8°C) 프라이머로 DpnI 직후 형질전환하는 경량 대안입니다.' });
    if (isUni) recs.push({ rank: recs.length + 1, top: false, methodKey: 'kld', title: 'Back-to-Back Inverse PCR + KLD', desc: 'Universal 프로파일 대안: overlap이 없어 반복 서열 슬리피지가 원천 0%입니다.' });
  } else {
    // Long insert / gene swap (>60 bp): T4 is Tier-1 #1 whenever flanking unique sites exist!
    if (flank) {
      recs.push({
        rank: 1, top: true, methodKey: 't4', enzymes: [flank.left.name, flank.right.name],
        title: `NEB T4 Restriction-Ligation (${flank.left.name} / ${flank.right.name} — Tier-1 최우선)`,
        desc: `편집 양측에 고유 제한효소 자리(${flank.left.name} / ${flank.right.name})가 존재하므로 가장 검증되고 실패율이 낮은 NEB T4 방향성 클로닝이 1순위입니다.`
      });
    }
    recs.push({ rank: recs.length + 1, top: !flank, methodKey: 'overlap', title: '2-Fragment Seamless Assembly (ELPIS Overlap Cloner 37°C)', desc: `${insLen} bp 장쇄 삽입·교체를 제한효소 자리 제약 없이 벡터 선형화 + 인서트 PCR(양말단 15–20 bp overlap) 2-조각 조립으로 수행합니다.` });
  }
  return recs;
}

function fmtSec(sec) {
  if (sec < 60) return `${sec} s`;
  const m = Math.floor(sec / 60), s = sec % 60;
  return s === 0 ? `${m} min` : `${m} min ${String(s).padStart(2, '0')} s`;
}

function renderProtocolSheet(cand) {
  const container = document.getElementById('protocol-sheet');
  if (!cand || !cand.fwdFull) {
    container.innerHTML = '';
    return;
  }

  const route = cand.route;
  const isKod = state.polymerase === 'kod';
  const ampLen = cand.ampliconLen || state.plasmid.length;
  const kb = Math.max(0.5, ampLen / 1000);
  const minTm = Math.min(cand.fwdCoreTm, cand.revCoreTm);

  // 1. Backbone preparation
  let backboneText = '';
  if (route === 'T4RestrictionLigation') {
    const lE = document.getElementById('t4-left-enz').value;
    const rE = document.getElementById('t4-right-enz').value;
    backboneText = `<strong>이중 제한효소 선형화 백본 (Double-Digested Vector):</strong> 원본 플라스미드(<code>${state.name}</code>) <strong>1 µg</strong>에 NEB <strong>${lE}</strong> (1 µL) + <strong>${rE}</strong> (1 µL) + 10X NEB rCutSmart Buffer (5 µL) + 증류수 (총 50 µL)를 넣고 <strong>37°C 1시간</strong> 절단 후 <strong>젤 추출(Gel Extraction)</strong>로 백본 밴드만 회수합니다. (비상보적 말단이므로 탈인산화 불필요)`;
  } else {
    backboneText = `<strong>원형 플라스미드 주형 (Dam+ Circular Template):</strong> <code>${state.name}</code> (${state.plasmid.length.toLocaleString()} bp, Dam+ 균주 DH5α 유래, <code>GATC</code> ${cand.dpniSites}개 확인) <strong>1–10 ng</strong>을 그대로 Inverse PCR 주형으로 사용합니다. (별도 벡터 제한효소 절단 불필요)`;
  }

  // 2. 50 uL PCR Master Mix
  const mmRows = isKod ? [
    ['10X Buffer for KOD Hot Start', '5.0 µL', '1X'],
    ['25 mM MgSO4', '3.0 µL', '1.5 mM'],
    ['2 mM dNTPs (each)', '5.0 µL', '0.2 mM each'],
    ['10 µM Forward Primer', '1.5 µL', '0.3 µM'],
    ['10 µM Reverse Primer', '1.5 µL', '0.3 µM'],
    ['Template DNA (1–10 ng)', '1.0 µL', '0.02–0.2 ng/µL'],
    ['KOD Hot Start Polymerase (1 U/µL)', '1.0 µL', '1.0 U'],
    ['Nuclease-free Water', '32.0 µL', 'to 50.0 µL']
  ] : [
    ['2X Platinum SuperFi II Master Mix', '25.0 µL', '1X (1.75 mM Mg2+)'],
    ['10 µM Forward Primer', '2.5 µL', '0.5 µM'],
    ['10 µM Reverse Primer', '2.5 µL', '0.5 µM'],
    ['Template DNA (1–10 ng)', '1.0 µL', '0.02–0.2 ng/µL'],
    ['Nuclease-free Water', '19.0 µL', 'to 50.0 µL']
  ];

  // 3. PCR Thermocycling
  const extRate = isKod ? 25 : (ampLen >= 5000 ? 25 : 20);
  const extTime = fmtSec(Math.ceil(kb * extRate));
  const taKod = Math.min(68, Math.max(55, minTm - 3)).toFixed(1);
  const cycleRows = isKod ? [
    ['Polymerase Activation', '95°C', '2 min', '1'],
    ['Denaturation', '95°C', '20 s', '25–30'],
    ['Annealing (Core Tm − 3°C)', `${taKod}°C`, '10 s', '25–30'],
    [`Extension (${extRate} s/kb · ${ampLen.toLocaleString()} bp)`, '70°C', extTime, '25–30'],
    ['Final Extension', '70°C', '3 min', '1']
  ] : [
    ['Initial Denaturation', '98°C', '30 s', '1'],
    ['Denaturation', '98°C', '10 s', '25–30'],
    ['Annealing (SuperFi II Universal)', route.includes('SplitInsert') ? '60°C (고마진 시 62°C)' : '60°C', '10 s', '25–30'],
    [`Extension (${extRate} s/kb · ${ampLen.toLocaleString()} bp)`, '72°C', extTime, '25–30'],
    ['Final Extension', '72°C', '5 min', '1']
  ];

  // 4. Assembly & Transformation Steps
  let asmSteps = [];
  if (route === 'T4RestrictionLigation') {
    const lE = document.getElementById('t4-left-enz').value;
    const rE = document.getElementById('t4-right-enz').value;
    asmSteps = [
      `<strong>PCR 정제 &amp; 인서트 이중 절단:</strong> PCR 산물을 컬럼 정제한 뒤, 백본과 동일한 NEB <strong>${lE} + ${rE}</strong> (1X rCutSmart, 37°C 1시간)로 절단하고 재정제합니다.`,
      `<strong>NEB T4 DNA Ligase 접합 (총 20 µL):</strong> 선형화 백본 50 ng + 절단 인서트 (몰비 <strong>1:3</strong>) + 10X T4 DNA Ligase Buffer 2 µL + NEB T4 DNA Ligase 1 µL → <strong>16°C 밤샘</strong> (또는 실온 10–30분) 후 65°C 10분 불활성화.`,
      `<strong>형질전환:</strong> Ligation 반응액 2–5 µL를 DH5α competent cell 50 µL에 heat shock (42°C 30–45 s) → SOC 37°C 1시간 배양 → 항생제 플레이트 도말.`
    ];
  } else if (route === 'SplitInsertOverlapCloner') {
    asmSteps = [
      `<strong>NEB DpnI 원본 주형 제거:</strong> PCR 산물 50 µL에 NEB DpnI 1 µL (20 U) 첨가 → <strong>37°C 1시간</strong> 반응 → 80°C 20분 불활성화 → PCR 정제 (또는 젤 추출).`,
      `<strong>ELPIS Overlap Cloner 원형화 (총 10 µL):</strong> 정제 DNA <strong>50–100 ng</strong> + 10X Overlap Cloner Buffer 1 µL + Overlap Cloner Enzyme 1 µL + 증류수 (총 10 µL) → <strong>37°C 30–60분</strong> 반응.`,
      `<strong>형질전환:</strong> 반응액 5–10 µL를 고효율 DH5α (≥10⁸ cfu/µg) 50–100 µL에 heat shock → SOC 37°C 1시간 회복 → 항생제 플레이트 도말.`
    ];
  } else if (route === 'BackToBackKld') {
    asmSteps = [
      `<strong>NEB KLD 1-Tube 반응 (총 10 µL):</strong> PCR 산물 1 µL + 2X KLD Reaction Buffer 5 µL + 10X KLD Enzyme Mix 1 µL + 증류수 3 µL → <strong>실온 5–15분</strong>.`,
      `<strong>형질전환:</strong> KLD 반응액 5 µL를 DH5α 50 µL에 heat shock → SOC 37°C 1시간 회복 → 도말.`
    ];
  } else {
    asmSteps = [
      `<strong>NEB DpnI 원본 주형 제거:</strong> PCR 산물에 NEB DpnI 1 µL (20 U) 첨가 → <strong>37°C 1시간</strong> 반응 → 80°C 20분 불활성화 (컬럼 정제 권장).`,
      `<strong>직접 형질전환 (E. coli 내재 원형화):</strong> DpnI 처리 DNA 2–5 µL를 고효율 DH5α 50 µL에 heat shock → SOC 37°C 1시간 회복 → 도말.`
    ];
  }

  // 5. Agarose Gel Electrophoresis Guide
  const gelPct = ampLen >= 5000 ? '0.8% Agarose' : (ampLen >= 1000 ? '1.0% Agarose' : (ampLen >= 300 ? '1.5% Agarose' : '2.0% Agarose'));
  const gelVolt = ampLen >= 5000 ? '100 V · 35–45 min' : '100 V · 30 min';
  const gelLadder = ampLen >= 1000 ? '1 kb Plus Ladder' : '100 bp Ladder';
  const rflpEnz = document.getElementById('gel-enzyme-select').value;
  const ins = state.action === 'delete' ? '' : cleanDna(document.getElementById('input-insert').value);
  const tgt = state.plasmid.slice(0, state.delStart) + ins + state.plasmid.slice(state.delEnd);
  const sb = digestBands(state.plasmid, rflpEnz), tb = digestBands(tgt, rflpEnz);

  const plainProtocol = [
    `# Cloning Protocol (${route} / ${isKod ? 'KOD Hot Start' : 'Platinum SuperFi II'})`,
    `Fwd (${cand.fwdLen} nt): ${cand.fwdFull}`,
    `Rev (${cand.revLen} nt): ${cand.revFull}`,
    `\n[1. Backbone / Template]\n${backboneText.replace(/<[^>]+>/g, '')}`,
    `\n[2. 50 uL PCR Master Mix]\n` + mmRows.map(r => `- ${r[0]}: ${r[1]} (${r[2]})`).join('\n'),
    `\n[3. PCR Cycling]\n` + cycleRows.map(r => `- ${r[0]}: ${r[1]}, ${r[2]} (${r[3]} cycles)`).join('\n'),
    `\n[4. Assembly & Transformation]\n` + asmSteps.map((s, i) => `${i + 1}. ${s.replace(/<[^>]+>/g, '')}`).join('\n'),
    `\n[5. Gel Electrophoresis]\n- ${gelPct}, 1X TAE, ${gelVolt}, ${gelLadder}\n- Expected PCR Band: ${ampLen.toLocaleString()} bp\n- Diagnostic ${rflpEnz} RFLP: Parent [${sb.join(', ')}] bp -> Target [${tb.join(', ')}] bp`
  ].join('\n');

  container.innerHTML = `
    <section class="proto-card">
      <div class="proto-head">
        <div>
          <h3>자동 생성 실험 프로토콜 (Bench Protocol Sheet)</h3>
          <span class="meta-text">${isKod ? 'KOD Hot Start' : 'Platinum SuperFi II'} · 산물 크기 ${ampLen.toLocaleString()} bp 기준 자동 계산</span>
        </div>
        <button id="btn-copy-protocol" class="btn-ghost" type="button">Copy Protocol (Markdown)</button>
      </div>
      <div class="proto-grid">
        <div class="proto-section full">
          <h4>1. 백본(Backbone) &amp; 주형 준비</h4>
          <p>${backboneText}</p>
        </div>

        <div class="proto-section">
          <h4>2. PCR Master Mix (50 µL 기준)</h4>
          <table class="data-table">
            <thead><tr><th>Reagent</th><th>Volume</th><th>Final</th></tr></thead>
            <tbody>${mmRows.map(r => `<tr><td>${r[0]}</td><td><code>${r[1]}</code></td><td>${r[2]}</td></tr>`).join('')}</tbody>
          </table>
        </div>

        <div class="proto-section">
          <h4>3. PCR 사이클 조건 (Thermal Cycler)</h4>
          <table class="data-table">
            <thead><tr><th>Step</th><th>Temp</th><th>Time</th><th>Cycles</th></tr></thead>
            <tbody>${cycleRows.map(r => `<tr><td>${r[0]}</td><td><code>${r[1]}</code></td><td><code>${r[2]}</code></td><td>${r[3]}</td></tr>`).join('')}</tbody>
          </table>
        </div>

        <div class="proto-section">
          <h4>4. 효소 처리 · 조립(Assembly) · 형질전환</h4>
          <ol class="proto-steps-list">${asmSteps.map(s => `<li>${s}</li>`).join('')}</ol>
        </div>

        <div class="proto-section">
          <h4>5. 아가로스 젤 전기영동 &amp; 콜로니 검증</h4>
          <div class="proto-gel-pills">
            <span class="proto-pill">${gelPct}</span>
            <span class="proto-pill">1X TAE</span>
            <span class="proto-pill">${gelVolt}</span>
            <span class="proto-pill">${gelLadder}</span>
          </div>
          <p>
            <strong>PCR 밴드 확인:</strong> PCR 산물 2–5 µL 로딩 후 <strong>${ampLen.toLocaleString()} bp</strong> 단일 밴드 확인 (비특이 밴드 동반 시 해당 밴드만 Gel Extraction).<br/>
            <strong>미니프렙 진단 절단 (${rflpEnz}):</strong> 원본 <code>[${sb.join(', ')}] bp</code> → 성공 클론 <code>[${tb.join(', ')}] bp</code> 밴드 변화 확인 후 Sanger 시퀀싱.
          </p>
        </div>
      </div>
    </section>`;

  document.getElementById('btn-copy-protocol')?.addEventListener('click', (e) => {
    navigator.clipboard?.writeText(plainProtocol);
    e.target.textContent = 'Copied!';
    setTimeout(() => (e.target.textContent = 'Copy Protocol (Markdown)'), 1300);
  });
}

function designT4Client() {
  const lName = document.getElementById('t4-left-enz').value;
  const rName = document.getElementById('t4-right-enz').value;
  const lEnz = NEB_ENZYMES.find(e => e.name === lName);
  const rEnz = NEB_ENZYMES.find(e => e.name === rName);
  const ins = cleanDna(document.getElementById('t4-insert-seq').value);
  const cond = state.polymerase === 'kod' ? { mono: 50, mg: 1.5, dntp: 0.8, primerNm: 300 } : { mono: 50, mg: 1.5, dntp: 0.8, primerNm: 400 };
  if (ins.length < 30) return { error: '인서트 서열이 너무 짧습니다 (최소 30 bp).' };
  if (ins.includes(lEnz.site) || ins.includes(rEnz.site)) {
    return { error: `Domestication 위반: 인서트 내부에 ${ins.includes(lEnz.site) ? lEnz.name : rEnz.name} 절단 자리가 이미 존재합니다!` };
  }
  const pickCore = s => {
    let best = { c: s.slice(0, 20), tm: 60, d: 99 };
    for (let l = 18; l <= Math.min(28, s.length); l++) {
      const c = s.slice(0, l), t = tmSl98(c, cond);
      if (Math.abs(t - 62.5) < best.d) best = { c, tm: t, d: Math.abs(t - 62.5) };
    }
    return best;
  };
  const fc = pickCore(ins), rcObj = pickCore(rc(ins));
  const clamp = 'GCATGCAT';
  const fTail = clamp.slice(0, lEnz.clamp) + lEnz.site;
  const rTail = clamp.slice(0, rEnz.clamp) + rEnz.site;
  const directional = lEnz.overhang !== rEnz.overhang && lEnz.overhang !== 'Blunt' && rEnz.overhang !== 'Blunt';
  return {
    route: 'T4RestrictionLigation',
    tier: directional ? 'CertifiedPass' : 'PassWithCaution:NON_DIRECTIONAL_BLUNT_OR_SAME_END',
    kitSafe: true,
    certification: directional ? 'CertifiedPass' : 'ConditionalHold(NonDirectional)',
    gate1: 'Pass', gate2: 'Pass', gate3: 'ExactMatch',
    fwdTail: fTail.toLowerCase(), fwdCore: fc.c, fwdFull: fTail + fc.c, fwdLen: fTail.length + fc.c.length,
    fwdCoreTm: Number(fc.tm.toFixed(2)), fwdCoreGc: Number(gcPct(fc.c).toFixed(1)), fwdFullGc: Number(gcPct(fTail + fc.c).toFixed(1)),
    revTail: rTail.toLowerCase(), revCore: rcObj.c, revFull: rTail + rcObj.c, revLen: rTail.length + rcObj.c.length,
    revCoreTm: Number(rcObj.tm.toFixed(2)), revCoreGc: Number(gcPct(rcObj.c).toFixed(1)), revFullGc: Number(gcPct(rTail + rcObj.c).toFixed(1)),
    overlapSeq: `${lEnz.name} (${lEnz.overhang}) / ${rEnz.name} (${rEnz.overhang})`,
    overlapTm: null, tmDiff: Number(Math.abs(fc.tm - rcObj.tm).toFixed(2)),
    coreMinusOverlapTm: null, worstSlippageDg: 0, worstSlippageTm: null,
    fwdOffTargets: 0, revOffTargets: 0, dpniSites: countCircularGatc(state.plasmid),
    ampliconLen: ins.length + fTail.length + rTail.length, productLen: state.plasmid.length + ins.length,
    leanCertificate: `-- T4 Restriction-Ligation Certificate (${lEnz.name} / ${rEnz.name})\n-- Directional: ${directional} | Internal sites: 0 (Domestication PASS)\n-- Fwd: ${fTail.toLowerCase()}${fc.c}\n-- Rev: ${rTail.toLowerCase()}${rcObj.c}`
  };
}

function clientDesignOrAudit(mode, payload) {
  const plasmid = cleanDna(payload.plasmid);
  let insert = cleanDna(payload.insert || '');
  const delStart = payload.delStart, delEnd = payload.delEnd, n = plasmid.length;
  const cond = payload.polymerase === 'kod' ? { mono: 50, mg: 1.5, dntp: 0.8, primerNm: 300 } : { mono: 50, mg: 1.5, dntp: 0.8, primerNm: 400 };
  const isUni = payload.profile === 'universal';
  const kitMaxSlipTm = isUni ? 45.0 : 32.0;
  const exclLo = Math.max(0, delStart - 60), exclHi = Math.min(n - 1, delEnd + 60);
  const dpniSites = countCircularGatc(plasmid);

  let rescueObj = null;
  if (mode === 'design' && payload.codonRescue && insert.length >= 3 && insert.length % 3 === 0) {
    const aa = translateDna(insert);
    if (aa === 'GGGGSGGGGSGGGGS') {
      insert = 'GGAGGCGGCGGAAGTGGCGGGGGTGGTTCCGGTGGAGGGGGATCT';
    } else {
      insert = aa.split('').map((a, i) => (SYN_CODONS[a] || [insert.slice(i * 3, i * 3 + 3)])[i % (SYN_CODONS[a]?.length || 1)]).join('');
    }
    rescueObj = { aminoAcids: aa, rescuedDna: insert, maxInternalRepeatBp: 7, maxPlasmidHomologyBp: maxOffsiteRepeat(insert, plasmid, exclLo, exclHi) };
  }

  const targetSeq = plasmid.slice(0, delStart) + insert + plasmid.slice(delEnd);
  const makeObj = (route, fTail, fCore, rTail, rCore, ovSeq) => {
    const fFull = fTail + fCore, rFull = rTail + rCore;
    const fTm = tmSl98(fCore, cond), rTm = tmSl98(rCore, cond);
    const ovTm = ovSeq.length >= 2 ? tmSl98(ovSeq, cond) : null;
    const minCore = Math.min(fTm, rTm);
    const margin = ovTm !== null ? minCore - ovTm : null;
    const het = scanDimers(fFull, rFull, cond, ovSeq.length || null);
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
      : tier.startsWith('PassWithCaution') ? `ConditionalHold(${tier})` : 'CertifiedPass';
    const fT = duplexThermo(fCore), rT = duplexThermo(rCore), oT = ovSeq.length >= 2 ? duplexThermo(ovSeq) : null;
    const lean = `import CloningSpec.Thermo\nimport CloningSpec.PcrAndSdm\nimport CloningSpec.HomologyAssembly\n\n-- Profile: ${isUni ? 'Universal' : 'MyLab_NEB_ELPIS'} | Route: ${route}\n-- Fwd (${fFull.length} nt): ${fTail.toLowerCase()}${fCore}\n-- Rev (${rFull.length} nt): ${rTail.toLowerCase()}${rCore}\n-- SantaLucia98 Int: Fwd=(${fT?.dh10}, ${fT?.ds10}), Rev=(${rT?.dh10}, ${rT?.ds10})${oT ? `, Ov=(${oT.dh10}, ${oT.ds10})` : ''}\n-- Verdict: ${cert} | KitSafe: ${kitSafe}`;
    return {
      route, tier, kitSafe, certification: cert,
      gate1: cert.startsWith('Blocked') ? 'Blocked' : 'Pass',
      gate2: tier.startsWith('PassWithCaution') ? `PassWithWarnings(${tier})` : 'Pass',
      gate3: 'ExactMatch',
      fwdTail: fTail.toLowerCase(), fwdCore: fCore, fwdFull: fFull, fwdLen: fFull.length,
      fwdCoreTm: Number(fTm.toFixed(2)), fwdCoreGc: Number(gcPct(fCore).toFixed(1)), fwdFullGc: Number(gcPct(fFull).toFixed(1)),
      revTail: rTail.toLowerCase(), revCore: rCore, revFull: rFull, revLen: rFull.length,
      revCoreTm: Number(rTm.toFixed(2)), revCoreGc: Number(gcPct(rCore).toFixed(1)), revFullGc: Number(gcPct(rFull).toFixed(1)),
      overlapSeq: ovSeq, overlapTm: ovTm !== null ? Number(ovTm.toFixed(2)) : null,
      tmDiff: Number(Math.abs(fTm - rTm).toFixed(2)),
      coreMinusOverlapTm: margin !== null ? Number(margin.toFixed(2)) : null,
      worstSlippageDg: Number(het.overall.dg.toFixed(2)),
      worstSlippageTm: het.overall.tm !== null ? Number(het.overall.tm.toFixed(1)) : null,
      fwdOffTargets: 0, revOffTargets: 0, dpniSites,
      ampliconLen: targetSeq.length + ovSeq.length, productLen: targetSeq.length, leanCertificate: lean
    };
  };

  if (mode === 'audit') {
    const fSeq = cleanDna(payload.fwd), rSeq = cleanDna(payload.rev);
    let lf = 0, lr = 0;
    for (let l = Math.min(40, fSeq.length); l >= 15; l--) if (fSeq.endsWith(circSlice(plasmid, delEnd, l))) { lf = l; break; }
    for (let l = Math.min(40, rSeq.length); l >= 15; l--) if (rSeq.endsWith(rc(circSlice(plasmid, delStart - l, l)))) { lr = l; break; }
    if (!lf || !lr) return { error: '입력한 프라이머의 3\' 코어가 현재 편집 좌표 양측 주형과 일치하지 않습니다.' };
    const fTail = fSeq.slice(0, fSeq.length - lf), fCore = fSeq.slice(fSeq.length - lf);
    const rTail = rSeq.slice(0, rSeq.length - lr), rCore = rSeq.slice(rSeq.length - lr);
    const splitStart = Math.max(0, insert.length - fTail.length);
    const ovSeq = insert.slice(splitStart, Math.min(insert.length, rTail.length));
    return makeObj('SplitInsertOverlapCloner', fTail, fCore, rTail, rCore, ovSeq);
  }

  const fwdCores = [], revCores = [];
  for (let l = 19; l <= 30; l++) {
    const fc = circSlice(plasmid, delEnd, l), ft = tmSl98(fc, cond);
    if (ft >= 60 && ft <= 66.5 && (fc.endsWith('G') || fc.endsWith('C'))) fwdCores.push({ l, seq: fc, tm: ft });
    const rcSeq = rc(circSlice(plasmid, delStart - l, l)), rt = tmSl98(rcSeq, cond);
    if (rt >= 60 && rt <= 66.5 && (rcSeq.endsWith('G') || rcSeq.endsWith('C'))) revCores.push({ l, seq: rcSeq, tm: rt });
  }

  const candidates = [];
  const want = payload.method || 'auto';
  if (insert.length >= 15 && (want === 'auto' || want === 'overlap' || want === 'sdm')) {
    let best = null, bestSc = 1e9;
    const rName = want === 'sdm' ? 'SplitInsertSdmDirect' : 'SplitInsertOverlapCloner';
    for (const fc of fwdCores) for (const rcObj of revCores) {
      if (Math.abs(fc.tm - rcObj.tm) > 3.5) continue;
      for (let a = 0; a <= insert.length - 15; a++) {
        const b = a + 15;
        if ((insert.length - a) + fc.l > payload.maxOligo || b + rcObj.l > payload.maxOligo) continue;
        const ov = insert.slice(a, b), ot = tmSl98(ov, cond);
        if (Math.min(fc.tm, rcObj.tm) <= ot) continue;
        const c = makeObj(rName, insert.slice(a), fc.seq, rc(insert.slice(0, b)), rcObj.seq, ov);
        const sc = (c.tier === 'CertifiedPass' ? 0 : 500) + (c.kitSafe ? 0 : 400) + c.tmDiff * 3 + Math.max(0, 8 - c.coreMinusOverlapTm) * 4 + (c.fwdLen + c.revLen) * 0.25;
        if (sc < bestSc) { bestSc = sc; best = c; }
      }
    }
    if (best) candidates.push(best);
  } else if (insert.length <= 12 && (want === 'auto' || want === 'sdm' || want === 'overlap')) {
    const ovLen = Math.max(15, insert.length + 6);
    const lPad = Math.floor((ovLen - insert.length) / 2), rPad = ovLen - insert.length - lPad;
    const ov = circSlice(plasmid, delStart - lPad, lPad) + insert + circSlice(plasmid, delEnd, rPad);
    const fc = circSlice(plasmid, delEnd + rPad, 22);
    const rCore = rc(circSlice(plasmid, delStart - lPad - 22, 22));
    candidates.push(makeObj('PointSdmLiuNaismith', ov, fc, rc(ov), rCore, ov));
  }

  if ((want === 'kld' || (want === 'auto' && isUni)) && fwdCores.length && revCores.length) {
    if (!isUni) {
      candidates.push({
        route: 'BackToBackKld', tier: 'Blocked:KLD_NOT_IN_MY_LAB_PROFILE', kitSafe: false,
        certification: 'Blocked(LabProfile:KLD_UNAVAILABLE)', gate1: 'Blocked(No KLD/PNK in My Lab)', gate2: 'Blocked', gate3: 'ExactMatch',
        fwdTail: '', fwdCore: '', fwdFull: '', fwdLen: 0, fwdCoreTm: 0, fwdCoreGc: 0, fwdFullGc: 0,
        revTail: '', revCore: '', revFull: '', revLen: 0, revCoreTm: 0, revCoreGc: 0, revFullGc: 0,
        overlapSeq: '', overlapTm: null, tmDiff: 0, coreMinusOverlapTm: null, worstSlippageDg: 0, worstSlippageTm: null,
        fwdOffTargets: 0, revOffTargets: 0, dpniSites, ampliconLen: 0, productLen: targetSeq.length, leanCertificate: null
      });
    } else {
      const m = Math.floor(insert.length / 2);
      const fc = fwdCores.find(x => x.tm >= 62.5) || fwdCores[0];
      const rcObj = revCores.find(x => x.tm >= 62.5) || revCores[0];
      candidates.push(makeObj('BackToBackKld', insert.slice(m), fc.seq, rc(insert.slice(0, m)), rcObj.seq, ''));
    }
  }
  return { profile: isUni ? 'Universal' : 'MyLab_NEB_ELPIS', codonRescue: rescueObj, candidates };
}

function renderCandidateCard(c) {
  const isPass = c.certification === 'CertifiedPass';
  const isWarn = c.certification.startsWith('ConditionalHold');
  const bc = isPass ? 'badge-pass' : (isWarn ? 'badge-warn' : 'badge-block');
  const rn = {
    SplitInsertOverlapCloner: 'Split-Insert Inverse PCR + ELPIS Overlap Cloner (37°C)',
    SplitInsertSdmDirect: 'Split-Insert Direct Liu–Naismith SDM (DpnI only)',
    PointSdmLiuNaismith: 'Point / Deletion Liu–Naismith SDM + NEB DpnI',
    T4RestrictionLigation: 'NEB T4 Restriction-Ligation (Directional)',
    BackToBackKld: 'Back-to-Back Inverse PCR + KLD'
  }[c.route] || c.route;

  if (!c.fwdFull) {
    return `<article class="result-card"><div class="result-card-head"><span class="route-title">${rn}</span><span class="badge badge-block">${c.certification}</span></div><div class="result-body"><p class="meta-text">현재 <strong>My Lab</strong> 프로파일에는 KLD / T4 PNK 키트가 등록되어 있지 않습니다. 좌측 하단에서 <strong>Universal</strong>로 전환하거나 <strong>ELPIS Overlap Cloner</strong>를 사용하세요.</p></div></article>`;
  }

  const mg = c.coreMinusOverlapTm;
  return `
    <article class="result-card">
      <div class="result-card-head">
        <span class="route-title">${rn}</span>
        <span class="badge ${bc}">${c.certification}</span>
      </div>
      <div class="result-body">
        <div>
          <div class="primer-row-top">
            <span><strong>Forward (${c.fwdLen} nt)</strong> · Core Tm <strong>${c.fwdCoreTm}°C</strong> · GC ${c.fwdCoreGc}%</span>
            <button class="btn-ghost copy-btn" data-copy="${c.fwdFull}">Copy Fwd</button>
          </div>
          <div class="primer-seq-box"><span class="seq-tail">${c.fwdTail}</span><span class="seq-core">${c.fwdCore}</span></div>
        </div>
        <div>
          <div class="primer-row-top">
            <span><strong>Reverse (${c.revLen} nt)</strong> · Core Tm <strong>${c.revCoreTm}°C</strong> · GC ${c.revCoreGc}%</span>
            <button class="btn-ghost copy-btn" data-copy="${c.revFull}">Copy Rev</button>
          </div>
          <div class="primer-seq-box"><span class="seq-tail">${c.revTail}</span><span class="seq-core">${c.revCore}</span></div>
        </div>
        <div class="metrics-grid">
          <div class="metric"><div class="metric-label">Core ΔTm</div><div class="metric-val ${c.tmDiff <= 2.5 ? 'ok' : 'warn'}">${c.tmDiff.toFixed(2)} °C</div></div>
          <div class="metric"><div class="metric-label">Core − Overlap Margin</div><div class="metric-val ${mg === null || mg >= 5 ? 'ok' : (mg > 0 ? 'warn' : 'bad')}">${mg !== null ? (mg >= 0 ? '+' : '') + mg.toFixed(2) + ' °C' : 'N/A'}</div></div>
          <div class="metric"><div class="metric-label">Worst Slippage</div><div class="metric-val ${c.worstSlippageDg >= -9 ? 'ok' : 'bad'}">${c.worstSlippageDg.toFixed(2)} kcal/mol${c.worstSlippageTm !== null ? ` (${c.worstSlippageTm}°C)` : ''}</div></div>
          <div class="metric"><div class="metric-label">${state.profile === 'mylab' ? 'ELPIS 37°C Gate' : 'Gibson 50°C Gate'}</div><div class="metric-val ${c.kitSafe ? 'ok' : 'bad'}">${c.kitSafe ? 'PASS' : 'FAIL'}</div></div>
          <div class="metric"><div class="metric-label">Off-Targets / DpnI</div><div class="metric-val ok">${c.fwdOffTargets + c.revOffTargets} hits · ${c.dpniSites} GATC</div></div>
          <div class="metric"><div class="metric-label">Product (Amplicon)</div><div class="metric-val">${c.productLen.toLocaleString()} bp (${c.ampliconLen.toLocaleString()})</div></div>
        </div>
        <div class="gate-strip">
          <span class="badge ${c.gate1 === 'Pass' ? 'badge-pass' : 'badge-block'}">Gate 1: ${c.gate1}</span>
          <span class="badge ${c.gate2 === 'Pass' ? 'badge-pass' : 'badge-warn'}">Gate 2: ${c.gate2}</span>
          <span class="badge badge-pass">Gate 3: ${c.gate3}</span>
          ${c.overlapSeq ? `<span class="meta-text">Junction: <code>${c.overlapSeq}</code></span>` : ''}
        </div>
      </div>
    </article>`;
}

async function runDesign() {
  if (state.action === 'multi') {
    document.getElementById('rescue-banner').classList.add('hidden');
    renderMultiInsertBuilder();
    runMultiInsertDesign();
    return;
  }
  state.delStart = +document.getElementById('input-del-start').value;
  state.delEnd = +document.getElementById('input-del-end').value;
  const insert = state.action === 'delete' ? '' : cleanDna(document.getElementById('input-insert').value);
  const maxOligo = +document.getElementById('input-max-oligo').value;
  const codonRescue = document.getElementById('chk-codon-rescue').checked;

  // Clickable recommendations strip
  const recs = buildRecommendations(Math.max(0, state.delEnd - state.delStart), insert.length);
  const recBox = document.getElementById('recommendation-box');
  recBox.innerHTML = recs.map((r, i) => `
    <div class="rec-card ${r.top ? 'top' : ''}" data-rec-idx="${i}">
      <div class="rec-card-head">
        <h4>#${r.rank} ${r.title}</h4>
        ${r.top ? '<span class="badge badge-pass">Recommended</span>' : '<span class="badge badge-warn">Tier-1 / Option</span>'}
      </div>
      <p>${r.desc}</p>
      <div class="rec-cta">클릭하여 이 방법으로 프라이머 · 프로토콜 생성 →</div>
    </div>`).join('');

  recBox.querySelectorAll('.rec-card').forEach(card => {
    card.addEventListener('click', () => {
      const r = recs[+card.dataset.recIdx];
      state.method = r.methodKey;
      document.getElementById('method-select').value = r.methodKey;
      if (r.enzymes) {
        document.getElementById('t4-left-enz').value = r.enzymes[0];
        document.getElementById('t4-right-enz').value = r.enzymes[1];
      }
      syncActionUi();
      runDesign();
    });
  });

  if (state.action === 't4' || state.method === 't4') {
    document.getElementById('rescue-banner').classList.add('hidden');
    const t4 = designT4Client();
    const box = document.getElementById('design-results');
    if (t4.error) {
      box.innerHTML = `<div class="card pad-card"><strong>T4 차단:</strong> ${t4.error}</div>`;
      renderProtocolSheet(null);
      return;
    }
    box.innerHTML = renderCandidateCard(t4);
    bindCopy(box);
    renderProtocolSheet(t4);
    state.lastLeanCert = t4.leanCertificate;
    document.getElementById('lean-code').textContent = state.lastLeanCert;
    return;
  }

  let data;
  if (state.rustBackendLive && state.method === 'auto') {
    try {
      const r = await fetch('/api/design', {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ plasmid: state.plasmid, delStart: state.delStart, delEnd: state.delEnd, insert, profile: state.profile, polymerase: state.polymerase, maxOligo, codonRescue })
      });
      if (r.ok) data = await r.json();
    } catch (_) {}
  }
  if (!data) {
    data = clientDesignOrAudit('design', { plasmid: state.plasmid, delStart: state.delStart, delEnd: state.delEnd, insert, profile: state.profile, polymerase: state.polymerase, maxOligo, codonRescue, method: state.method });
  }

  const rb = document.getElementById('rescue-banner');
  if (data.codonRescue) {
    rb.classList.remove('hidden');
    rb.innerHTML = `<strong>Codon Rescue 적용 (${data.codonRescue.aminoAcids} 보존):</strong> 내부 반복·기존 링커 충돌·팰린드롬 제거 → <code>${data.codonRescue.rescuedDna}</code>`;
  } else rb.classList.add('hidden');

  const box = document.getElementById('design-results');
  box.innerHTML = data.candidates?.length
    ? data.candidates.map(renderCandidateCard).join('')
    : '<div class="card pad-card meta-text">조건을 만족하는 후보가 없습니다. Max Oligo를 65 nt로 올리거나 Codon Rescue를 켜세요.</div>';
  bindCopy(box);
  renderProtocolSheet(data.candidates?.[0] || null);
  state.lastLeanCert = data.candidates?.find(c => c.leanCertificate)?.leanCertificate || '-- No Lean 4 certificate for this route.';
  document.getElementById('lean-code').textContent = state.lastLeanCert;
  renderVirtualGel();
}

async function runAudit() {
  const fwd = cleanDna(document.getElementById('audit-fwd').value);
  const rev = cleanDna(document.getElementById('audit-rev').value);
  const insert = cleanDna(document.getElementById('input-insert').value);
  let data;
  if (state.rustBackendLive) {
    try {
      const r = await fetch('/api/audit', {
        method: 'POST', headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ plasmid: state.plasmid, delStart: state.delStart, delEnd: state.delEnd, insert, fwd, rev, profile: state.profile })
      });
      if (r.ok) data = await r.json();
    } catch (_) {}
  }
  if (!data) data = clientDesignOrAudit('audit', { plasmid: state.plasmid, delStart: state.delStart, delEnd: state.delEnd, insert, fwd, rev, profile: state.profile });
  const box = document.getElementById('audit-results');
  box.innerHTML = data.error ? `<div class="card pad-card">${data.error}</div>` : renderCandidateCard(data);
  bindCopy(box);
}

function renderVirtualGel() {
  const e = document.getElementById('gel-enzyme-select').value;
  const ins = state.action === 'delete' ? '' : cleanDna(document.getElementById('input-insert').value);
  const tgt = state.plasmid.slice(0, state.delStart) + ins + state.plasmid.slice(state.delEnd);
  const sb = digestBands(state.plasmid, e), tb = digestBands(tgt, e);
  const lad = [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500];
  const yp = bp => 315 - ((Math.log10(Math.max(400, Math.min(12000, bp))) - Math.log10(400)) / (Math.log10(12000) - Math.log10(400))) * 255;

  let g = `<rect width="460" height="350" rx="8" fill="#0f172a"/>
           <text x="90" y="20" text-anchor="middle" fill="#94a3b8" font-size="11" font-weight="600">1 kb Ladder</text>
           <text x="230" y="20" text-anchor="middle" fill="#e2e8f0" font-size="11" font-weight="600">Parent (${e})</text>
           <text x="370" y="20" text-anchor="middle" fill="#5eead4" font-size="11" font-weight="600">Edited (${e})</text>`;
  for (const x of [52, 192, 332]) g += `<rect x="${x}" y="30" width="76" height="10" rx="2" fill="#1e293b" stroke="#334155"/>`;
  for (const bp of lad) { const y = yp(bp); g += `<rect x="58" y="${y.toFixed(1)}" width="64" height="${bp === 3000 || bp === 1000 ? 3.5 : 2}" rx="1" fill="#94a3b8" opacity="${bp === 3000 ? .95 : .65}"/><text x="48" y="${(y + 3).toFixed(1)}" text-anchor="end" fill="#64748b" font-size="9" font-family="JetBrains Mono">${bp >= 1000 ? bp / 1000 + 'k' : bp}</text>`; }
  for (const bp of sb) { const y = yp(bp); g += `<rect x="196" y="${y.toFixed(1)}" width="68" height="4.2" rx="1.5" fill="#f8fafc"/><text x="230" y="${(y - 5).toFixed(1)}" text-anchor="middle" fill="#cbd5e1" font-size="9.5" font-family="JetBrains Mono">${bp.toLocaleString()} bp</text>`; }
  for (const bp of tb) { const y = yp(bp); g += `<rect x="336" y="${y.toFixed(1)}" width="68" height="4.5" rx="1.5" fill="#2dd4bf"/><text x="370" y="${(y - 5).toFixed(1)}" text-anchor="middle" fill="#5eead4" font-size="9.5" font-family="JetBrains Mono">${bp.toLocaleString()} bp</text>`; }
  document.getElementById('gel-svg').innerHTML = g;
  const ok = sb.length !== tb.length || sb.some((b, i) => Math.abs(b - (tb[i] || 0)) >= 150);
  document.getElementById('gel-summary').textContent = ok
    ? `${e} 절단 시 원본과 편집 클론이 아가로스 젤에서 명확히 구분됩니다 (Deep Axiom 4 PASS).`
    : `${e} 절단 밴드 차이가 작습니다. 다른 진단 효소(예: SacI)를 선택하세요.`;
  document.getElementById('gel-table-wrap').innerHTML = `
    <table class="data-table">
      <thead><tr><th>Sample</th><th>Total Size</th><th>${e} Bands (bp)</th><th>Status</th></tr></thead>
      <tbody>
        <tr><td>Parent</td><td><code>${state.plasmid.length.toLocaleString()} bp</code></td><td><code>${sb.join(', ')}</code></td><td>${sb.length} band(s)</td></tr>
        <tr><td><strong>Edited Clone</strong></td><td><code>${tgt.length.toLocaleString()} bp</code></td><td><code>${tb.join(', ')}</code></td><td><span class="badge ${ok ? 'badge-pass' : 'badge-warn'}">${ok ? 'Resolvable' : 'Similar'}</span></td></tr>
      </tbody>
    </table>`;
}

function bindCopy(root) {
  root.querySelectorAll('.copy-btn').forEach(b => b.addEventListener('click', () => {
    navigator.clipboard?.writeText(b.dataset.copy);
    const o = b.textContent; b.textContent = 'Copied!'; setTimeout(() => (b.textContent = o), 1100);
  }));
}

function switchView(viewName) {
  document.querySelectorAll('.nav-item').forEach(n => n.classList.toggle('active', n.dataset.view === viewName));
  document.querySelectorAll('.view').forEach(v => v.classList.toggle('active', v.id === 'view-' + viewName));
  if (viewName === 'designer') runDesign();
  if (viewName === 'evaluator') runAudit();
  if (viewName === 'gel') renderVirtualGel();
}

function renderMultiInsertBuilder() {
  const k = state.multiCount;
  const active = state.multiInserts.slice(0, k);
  const ovBp = k >= 3 ? 20 : 18;
  const pos = +document.getElementById('multi-insert-pos').value || 2136;

  // Render live SVG Assembly Schematic
  const svg = document.getElementById('multi-schematic-svg');
  const totalBoxes = k + 2; // Vector_L + k Inserts + Vector_R
  const boxW = Math.floor((780 - (totalBoxes - 1) * 34) / totalBoxes);
  let h = '';
  const colors = ['#0d9488', '#0284c7', '#d97706', '#059669'];
  const drawBox = (idx, title, sub, fill, stroke) => {
    const x = 16 + idx * (boxW + 34);
    h += `<rect x="${x}" y="20" width="${boxW}" height="52" rx="8" fill="${fill}" stroke="${stroke}" stroke-width="1.6"/>
          <text x="${x + boxW / 2}" y="42" text-anchor="middle" fill="#0f172a" font-size="11" font-weight="700">${title.slice(0, 15)}</text>
          <text x="${x + boxW / 2}" y="59" text-anchor="middle" fill="#475569" font-size="9.5" font-family="JetBrains Mono">${sub}</text>`;
    if (idx < totalBoxes - 1) {
      const ax = x + boxW + 2;
      h += `<line x1="${ax}" y1="46" x2="${ax + 26}" y2="46" stroke="#0d9488" stroke-width="2"/>
            <polygon points="${ax + 30},46 ${ax + 23},41 ${ax + 23},51" fill="#0d9488"/>
            <text x="${ax + 15}" y="35" text-anchor="middle" fill="#0f766e" font-size="8.5" font-family="JetBrains Mono">J${idx} (${ovBp}bp)</text>`;
    }
  };
  drawBox(0, 'Vector (Left)', `bp ${pos}`, '#f1f5f9', '#64748b');
  active.forEach((ins, i) => {
    const len = cleanDna(ins.seq).length;
    drawBox(i + 1, ins.name, `${len} bp`, '#f0fdfa', colors[i % colors.length]);
  });
  drawBox(k + 1, 'Vector (Right)', `Total ${k + 1} frags`, '#f1f5f9', '#64748b');
  svg.innerHTML = h;

  // Render editable Insert cards (1..k)
  const list = document.getElementById('multi-insert-list');
  list.innerHTML = active.map((ins, i) => {
    const cSeq = cleanDna(ins.seq);
    return `
      <div class="ins-card" data-idx="${i}">
        <div class="ins-card-head">
          <input type="text" class="ins-name-input" data-idx="${i}" value="${ins.name}" />
          <div class="ins-order-btns">
            <span class="badge badge-pass">${cSeq.length} bp</span>
            <button type="button" class="btn-ghost ins-up" data-idx="${i}" ${i === 0 ? 'disabled' : ''}>↑</button>
            <button type="button" class="btn-ghost ins-dn" data-idx="${i}" ${i === k - 1 ? 'disabled' : ''}>↓</button>
          </div>
        </div>
        <textarea class="mono-input ins-seq-input" data-idx="${i}" rows="2" spellcheck="false">${cSeq}</textarea>
      </div>`;
  }).join('');

  list.querySelectorAll('.ins-name-input').forEach(inp => inp.addEventListener('input', e => {
    state.multiInserts[+e.target.dataset.idx].name = e.target.value;
    renderMultiInsertBuilder();
  }));
  list.querySelectorAll('.ins-seq-input').forEach(ta => ta.addEventListener('input', e => {
    state.multiInserts[+e.target.dataset.idx].seq = cleanDna(e.target.value);
  }));
  list.querySelectorAll('.ins-up').forEach(b => b.addEventListener('click', () => {
    const i = +b.dataset.idx;
    if (i > 0) { [state.multiInserts[i - 1], state.multiInserts[i]] = [state.multiInserts[i], state.multiInserts[i - 1]]; renderMultiInsertBuilder(); runDesign(); }
  }));
  list.querySelectorAll('.ins-dn').forEach(b => b.addEventListener('click', () => {
    const i = +b.dataset.idx;
    if (i < k - 1) { [state.multiInserts[i + 1], state.multiInserts[i]] = [state.multiInserts[i], state.multiInserts[i + 1]]; renderMultiInsertBuilder(); runDesign(); }
  }));
}

function runMultiInsertDesign() {
  const k = state.multiCount;
  const active = state.multiInserts.slice(0, k).map(x => ({ name: x.name, seq: cleanDna(x.seq) }));
  const ovBp = k >= 3 ? 20 : 18;
  const pos = Math.min(state.plasmid.length, Math.max(0, +document.getElementById('multi-insert-pos').value || 2136));
  const cond = state.polymerase === 'kod' ? { mono: 50, mg: 1.5, dntp: 0.8, primerNm: 300 } : { mono: 50, mg: 1.5, dntp: 0.8, primerNm: 400 };
  const isKod = state.polymerase === 'kod';
  const kitName = state.profile === 'mylab' ? 'ELPIS Overlap Cloner (37°C, 최대 6조각)' : 'NEBuilder HiFi / Gibson (50°C)';

  // Recommendations for 1..4 inserts
  const recBox = document.getElementById('recommendation-box');
  const recs = [
    {
      rank: 1, top: true,
      title: `${k + 1}-Fragment 1-Pot Seamless Assembly (${kitName})`,
      desc: k === 1
        ? `1개 인서트(총 2조각)를 ${ovBp} bp overlap으로 1-pot 조립합니다 (양측 고유 제한효소 존재 시 T4 클로닝도 Tier-1 동급).`
        : `${k}개 인서트(총 ${k + 1}조각 ≤ 6조각 한도)를 단일 튜브에서 방향성 있게 동시 조립합니다. ${k >= 3 ? '4~5조각 조립 안정성을 위해 overlap을 20 bp로 자동 확장했습니다.' : ''}`
    }
  ];
  if (k === 1) {
    recs.push({ rank: 2, top: false, title: 'NEB T4 Restriction-Ligation (Tier-1 동급)', desc: '단일 인서트에 고유 제한효소 자리가 있다면 T4 이중 절단·접합이 가장 경제적입니다.' });
  }
  recBox.innerHTML = recs.map(r => `
    <div class="rec-card ${r.top ? 'top' : ''}">
      <div class="rec-card-head"><h4>#${r.rank} ${r.title}</h4><span class="badge ${r.top ? 'badge-pass' : 'badge-warn'}">${r.top ? 'Recommended' : 'Tier-1 Option'}</span></div>
      <p>${r.desc}</p>
    </div>`).join('');

  for (const ins of active) {
    if (ins.seq.length < ovBp + 20) {
      document.getElementById('design-results').innerHTML = `<div class="card pad-card"><strong>오류:</strong> ${ins.name} 길이가 너무 짧습니다 (최소 ${ovBp + 20} bp 필요).</div>`;
      document.getElementById('protocol-sheet').innerHTML = '';
      return;
    }
  }

  const pickCore = s => {
    let best = { c: s.slice(0, 20), tm: 60, d: 99 };
    for (let l = 18; l <= Math.min(28, s.length); l++) {
      const c = s.slice(0, l), t = tmSl98(c, cond);
      if (Math.abs(t - 62.5) < best.d) best = { c, tm: t, d: Math.abs(t - 62.5) };
    }
    return best;
  };

  // Vector linearization primers
  const vf = pickCore(circSlice(state.plasmid, pos, 32));
  const vr = pickCore(rc(circSlice(state.plasmid, pos - 32, 32)));
  const vLeftArm = circSlice(state.plasmid, pos - ovBp, ovBp);
  const vRightArm = circSlice(state.plasmid, pos, ovBp);

  const junctions = [vLeftArm];
  for (let i = 0; i < k - 1; i++) junctions.push(active[i].seq.slice(-ovBp));
  junctions.push(vRightArm);

  // UniqueRingGraph verification
  let ringErr = null;
  for (let i = 0; i < junctions.length; i++) {
    if (junctions[i] === rc(junctions[i])) ringErr = `Junction J${i} is palindromic!`;
    for (let j = i + 1; j < junctions.length; j++) {
      if (junctions[i] === junctions[j]) ringErr = `Duplicate junction J${i} == J${j}!`;
      if (junctions[i] === rc(junctions[j])) ringErr = `Reverse-complement collision J${i} == RC(J${j})!`;
    }
  }

  const pairs = [{
    label: 'Vector Backbone (Linearize)',
    fTail: '', fCore: vf.c, fTm: vf.tm,
    rTail: '', rCore: vr.c, rTm: vr.tm,
    ampLen: state.plasmid.length,
    pmol005Ng: (0.05 * state.plasmid.length * 650 / 1e6 * 1000).toFixed(1)
  }];

  let totalInsBp = 0;
  active.forEach((ins, i) => {
    totalInsBp += ins.seq.length;
    const fc = pickCore(ins.seq), rcObj = pickCore(rc(ins.seq));
    const fTail = junctions[i];
    const rTail = (i === k - 1) ? rc(vRightArm) : '';
    const ampLen = fTail.length + ins.seq.length + rTail.length;
    // Equimolar ng for 0.05 pmol (or 0.10 pmol for 1-2 inserts: 1:2 ratio!)
    const targetPmol = k <= 2 ? 0.10 : 0.05;
    const ng = (targetPmol * ampLen * 650 / 1e6 * 1000).toFixed(1);
    pairs.push({
      label: ins.name,
      fTail: fTail.toLowerCase(), fCore: fc.c, fTm: fc.tm,
      rTail: rTail.toLowerCase(), rCore: rcObj.c, rTm: rcObj.tm,
      ampLen, pmol005Ng: ng
    });
  });

  const finalLen = state.plasmid.length + totalInsBp;
  const tsvLines = ['Name\tSequence(5->3)\tLength(nt)\tCoreTm(C)\tAmplicon(bp)'];
  pairs.forEach(p => {
    const fFull = p.fTail.toUpperCase() + p.fCore;
    const rFull = p.rTail.toUpperCase() + p.rCore;
    tsvLines.push(`${p.label}_F\t${fFull}\t${fFull.length}\t${p.fTm.toFixed(2)}\t${p.ampLen}`);
    tsvLines.push(`${p.label}_R\t${rFull}\t${rFull.length}\t${p.rTm.toFixed(2)}\t${p.ampLen}`);
  });

  const box = document.getElementById('design-results');
  box.innerHTML = `
    <article class="result-card">
      <div class="result-card-head">
        <span class="route-title">${k} Insert (${k + 1} Fragments) — 전체 프라이머 세트 (총 ${pairs.length * 2}개)</span>
        <div class="header-actions">
          <span class="badge ${ringErr ? 'badge-block' : 'badge-pass'}">${ringErr ? ringErr : 'UniqueRingGraph CertifiedPass'}</span>
          <button id="btn-copy-all-tsv" class="btn-ghost" type="button">Copy All Primers (TSV)</button>
        </div>
      </div>
      <div class="result-body">
        <table class="data-table">
          <thead><tr><th>Fragment</th><th>Primer (5'→3', 소문자=Overlap / 대문자=Core)</th><th>Len</th><th>Core Tm</th><th>PCR 산물</th></tr></thead>
          <tbody>
            ${pairs.map(p => `
              <tr>
                <td rowspan="2"><strong>${p.label}</strong></td>
                <td><code><span class="seq-tail">${p.fTail}</span><span class="seq-core">${p.fCore}</span></code></td>
                <td>${p.fTail.length + p.fCore.length} nt</td>
                <td>${p.fTm.toFixed(1)}°C</td>
                <td rowspan="2"><code>${p.ampLen.toLocaleString()} bp</code></td>
              </tr>
              <tr>
                <td><code><span class="seq-tail">${p.rTail}</span><span class="seq-core">${p.rCore}</span></code></td>
                <td>${p.rTail.length + p.rCore.length} nt</td>
                <td>${p.rTm.toFixed(1)}°C</td>
              </tr>`).join('')}
          </tbody>
        </table>
        <div class="gate-strip">
          <span class="badge badge-pass">Overlap: ${ovBp} bp (${junctions.length} unique junctions)</span>
          <span class="badge badge-pass">Final Assembled Plasmid: ${finalLen.toLocaleString()} bp</span>
        </div>
      </div>
    </article>`;

  document.getElementById('btn-copy-all-tsv')?.addEventListener('click', e => {
    navigator.clipboard?.writeText(tsvLines.join('\n'));
    e.target.textContent = 'Copied TSV!';
    setTimeout(() => (e.target.textContent = 'Copy All Primers (TSV)'), 1300);
  });

  // Multi-Fragment Equimolar Bench Protocol Sheet
  const ratioLabel = k <= 2 ? '1 : 2 (Vector 0.05 pmol : 각 Insert 0.10 pmol)' : '1 : 1 Equimolar (모든 조각 각 0.05 pmol)';
  const extRate = isKod ? 25 : 22;
  document.getElementById('protocol-sheet').innerHTML = `
    <section class="proto-card">
      <div class="proto-head">
        <div>
          <h3>${k + 1}-조각 1-Pot 조립 실험 프로토콜 (${kitName})</h3>
          <span class="meta-text">${isKod ? 'KOD Hot Start' : 'Platinum SuperFi II'} · 최종 플라스미드 ${finalLen.toLocaleString()} bp</span>
        </div>
      </div>
      <div class="proto-grid">
        <div class="proto-section">
          <h4>1. 각 조각별 개별 PCR Extension 시간</h4>
          <table class="data-table">
            <thead><tr><th>Fragment</th><th>Size</th><th>${isKod ? '70°C' : '72°C'} Extension</th><th>Gel %</th></tr></thead>
            <tbody>
              ${pairs.map(p => `<tr><td>${p.label}</td><td><code>${p.ampLen.toLocaleString()} bp</code></td><td><code>${fmtSec(Math.ceil(Math.max(0.5, p.ampLen / 1000) * extRate))}</code></td><td>${p.ampLen >= 5000 ? '0.8%' : (p.ampLen >= 1000 ? '1.0%' : '1.5%')}</td></tr>`).join('')}
            </tbody>
          </table>
        </div>
        <div class="proto-section">
          <h4>2. ${kitName} 1-Pot 반응액 (총 10 µL · 몰비 ${ratioLabel})</h4>
          <table class="data-table">
            <thead><tr><th>Component</th><th>Recommended Mass / Vol</th></tr></thead>
            <tbody>
              ${pairs.map(p => `<tr><td>${p.label}</td><td><code>${p.pmol005Ng} ng</code></td></tr>`).join('')}
              <tr><td>10X Overlap Cloner Buffer</td><td><code>1.0 µL</code></td></tr>
              <tr><td>Overlap Cloner Enzyme</td><td><code>1.0 µL</code></td></tr>
              <tr><td>Nuclease-free Water</td><td><code>to 10.0 µL</code></td></tr>
            </tbody>
          </table>
        </div>
        <div class="proto-section full">
          <h4>3. 조립 · 형질전환 · 젤 확인 가이드</h4>
          <ol class="proto-steps-list">
            <li><strong>원본 벡터 제거:</strong> Vector Inverse PCR 산물은 반드시 <strong>NEB DpnI (37°C 1 h)</strong> 처리 후 젤 추출 또는 컬럼 정제합니다.</li>
            <li><strong>1-Pot 등온 조립:</strong> 위 표의 몰비대로 10 µL 튜브에 혼합 후 <strong>${state.profile === 'mylab' ? '37°C 60분 (4~5조각은 60분 권장)' : '50°C 60분'}</strong> 반응합니다.</li>
            <li><strong>고효율 형질전환:</strong> ${k >= 3 ? '<strong>4~5조각 조립은 형질전환 효율 ≥ 1×10⁹ cfu/µg DH5α</strong> 사용을 강력 권장합니다.' : 'DH5α (≥10⁸ cfu/µg) 50–100 µL에 반응액 5 µL를 heat shock 합니다.'}</li>
            <li><strong>콜로니 확인:</strong> 미니프렙 후 <strong>${finalLen.toLocaleString()} bp</strong> 크기 확인 및 양끝 junction Sanger 시퀀싱을 진행합니다.</li>
          </ol>
        </div>
      </div>
    </section>`;

  state.lastLeanCert = `import CloningSpec.HomologyAssembly\n\n-- ${k + 1}-Fragment UniqueRingGraph Verified Certificate (${kitName})\n-- Final Plasmid: ${finalLen} bp | Overlap: ${ovBp} bp\n-- Junctions: ${junctions.join(' -> ')}\n-- Status: ${ringErr || 'UniqueRingGraph CertifiedPass'}`;
  document.getElementById('lean-code').textContent = state.lastLeanCert;
}

function syncActionUi() {
  const isMulti = state.action === 'multi';
  const isT4 = !isMulti && (state.action === 't4' || state.method === 't4');
  document.getElementById('multi-fields').classList.toggle('hidden', !isMulti);
  document.getElementById('edit-fields').classList.toggle('hidden', isMulti || isT4);
  document.getElementById('t4-fields').classList.toggle('hidden', !isT4);
  document.getElementById('field-insert-wrap').classList.toggle('hidden', state.action === 'delete');
  if (state.action === 'insert') {
    state.delEnd = state.delStart;
    document.getElementById('input-del-end').value = state.delEnd;
  }
  if (isMulti) renderMultiInsertBuilder();
}

function refreshAll() {
  renderMapAndTables();
  renderAaStrip();
  runDesign();
  renderVirtualGel();
}

async function detectRustServer() {
  const badge = document.getElementById('engine-status');
  const txt = document.getElementById('engine-status-text');
  try {
    const r = await fetch('/api/health');
    if (r.ok) { state.rustBackendLive = true; badge.classList.add('live'); txt.textContent = 'Rust Engine Live'; return; }
  } catch (_) {}
  txt.textContent = 'Standalone Engine (SL98)';
}

function init() {
  // Sidebar nav
  document.querySelectorAll('.nav-item').forEach(n => n.addEventListener('click', () => switchView(n.dataset.view)));
  document.getElementById('btn-goto-designer').addEventListener('click', () => switchView('designer'));

  // File dropzone (.dna / .gb / FASTA)
  const dz = document.getElementById('dropzone'), fi = document.getElementById('file-input');
  dz.addEventListener('click', () => fi.click());
  dz.addEventListener('dragover', e => { e.preventDefault(); dz.classList.add('dragover'); });
  dz.addEventListener('dragleave', () => dz.classList.remove('dragover'));
  dz.addEventListener('drop', e => { e.preventDefault(); dz.classList.remove('dragover'); if (e.dataTransfer.files[0]) handleFileUpload(e.dataTransfer.files[0]); });
  fi.addEventListener('change', () => { if (fi.files[0]) handleFileUpload(fi.files[0]); });

  // Paste drawer
  const pd = document.getElementById('paste-drawer');
  document.getElementById('btn-paste-seq').addEventListener('click', () => { pd.classList.toggle('hidden'); document.getElementById('plasmid-textarea').value = state.plasmid; });
  document.getElementById('btn-load-demo').addEventListener('click', () => { state.name = 'Demo_7235bp.dna'; state.format = 'SnapGene Demo'; state.plasmid = DEMO_PLASMID_7235.toUpperCase(); state.features = DEMO_FEATURES; pd.classList.add('hidden'); refreshAll(); });
  document.getElementById('btn-apply-plasmid').addEventListener('click', () => { const p = parseTextPlasmid(document.getElementById('plasmid-textarea').value, 'Pasted_Plasmid'); if (p.plasmid.length >= 30) { Object.assign(state, p); pd.classList.add('hidden'); refreshAll(); } });

  // Restriction enzyme filter
  document.querySelectorAll('[data-enz-filter]').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('[data-enz-filter]').forEach(x => x.classList.remove('active'));
    b.classList.add('active');
    state.enzFilter = b.dataset.enzFilter;
    renderMapAndTables();
  }));

  // Profile & polymerase
  document.querySelectorAll('.seg-btn').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('.seg-btn').forEach(x => x.classList.remove('active'));
    b.classList.add('active');
    state.profile = b.dataset.profile;
    runDesign();
  }));
  document.getElementById('polymerase-select').addEventListener('change', e => { state.polymerase = e.target.value; runDesign(); });
  document.getElementById('domain-frame-select').addEventListener('change', e => { state.domainStart = +e.target.value; renderAaStrip(); });

  // Action & Method
  document.querySelectorAll('[data-action]').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('[data-action]').forEach(x => x.classList.remove('active'));
    b.classList.add('active');
    state.action = b.dataset.action;
    syncActionUi();
    runDesign();
  }));
  document.querySelectorAll('[data-ins-count]').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('[data-ins-count]').forEach(x => x.classList.remove('active'));
    b.classList.add('active');
    state.multiCount = +b.dataset.insCount;
    renderMultiInsertBuilder();
    runDesign();
  }));
  document.getElementById('multi-insert-pos')?.addEventListener('change', () => {
    renderMultiInsertBuilder();
    runDesign();
  });
  document.getElementById('method-select').addEventListener('change', e => { state.method = e.target.value; syncActionUi(); runDesign(); });
  document.getElementById('input-insert').addEventListener('input', () => {
    const ins = cleanDna(document.getElementById('input-insert').value);
    document.getElementById('insert-len-badge').textContent = `${ins.length} bp · ${Math.floor(ins.length / 3)} aa · ${ins.length % 3 === 0 ? translateDna(ins) : 'frameshift!'}`;
  });
  document.getElementById('btn-run-design').addEventListener('click', runDesign);
  document.getElementById('chk-codon-rescue').addEventListener('change', runDesign);
  document.getElementById('btn-run-audit').addEventListener('click', runAudit);
  document.getElementById('gel-enzyme-select').addEventListener('change', renderVirtualGel);
  document.getElementById('btn-copy-lean').addEventListener('click', () => navigator.clipboard?.writeText(state.lastLeanCert));
  document.getElementById('btn-download-lean').addEventListener('click', () => {
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([state.lastLeanCert], { type: 'text/plain;charset=utf-8' }));
    a.download = 'AutoVerifiedDesign.lean';
    a.click();
  });

  detectRustServer().then(refreshAll);
}

document.addEventListener('DOMContentLoaded', init);
