// The encrypted local library.
//
// A single file the researcher chooses the location of. The header is
// plaintext (salt, iteration count, version) because a reader needs it to
// derive the key; everything else is AES-GCM ciphertext.
//
// Crypto is WebCrypto, never hand-written. A hand-rolled AES in WASM would
// have timing side channels that a browser's native implementation does not,
// and WebCrypto is a local primitive with no network involvement. The Rust
// engine does the biology; this does the key handling.
//
// Nothing here saves on its own. Every write is a button press, because a
// design persisted without being asked for is exactly the exposure the rest of
// the tool avoids.

'use strict';

const LIBRARY_MAGIC = 'PDLIB1';
// 600,000 PBKDF2-SHA256 iterations, the OWASP floor at time of writing. The
// count is stored in the header so an older file still opens after it is
// raised.
const KDF_ITERATIONS = 600000;

const te = new TextEncoder();
const td = new TextDecoder();

function randomBytes(n) {
  const b = new Uint8Array(n);
  crypto.getRandomValues(b);
  return b;
}

function toBase64(bytes) {
  let s = '';
  for (let i = 0; i < bytes.length; i += 1) s += String.fromCharCode(bytes[i]);
  return btoa(s);
}

function fromBase64(text) {
  const raw = atob(text);
  const out = new Uint8Array(raw.length);
  for (let i = 0; i < raw.length; i += 1) out[i] = raw.charCodeAt(i);
  return out;
}

async function deriveKey(passphrase, salt, iterations) {
  const material = await crypto.subtle.importKey(
    'raw',
    te.encode(passphrase),
    'PBKDF2',
    false,
    ['deriveKey'],
  );
  return crypto.subtle.deriveKey(
    { name: 'PBKDF2', salt, iterations, hash: 'SHA-256' },
    material,
    { name: 'AES-GCM', length: 256 },
    false,
    ['encrypt', 'decrypt'],
  );
}

// An empty library. `records` holds what the user chose to keep: order
// history, reagent profiles, outcomes, donor sequences, and a reference to the
// frozen design each order came from.
function emptyLibrary() {
  return {
    version: 1,
    created_local: '',
    designs: [],
    orders: [],
    reagents: [],
    outcomes: [],
    sequences: [],
  };
}

// Serialises and encrypts. The returned bytes are what gets written to disk.
async function sealLibrary(library, passphrase) {
  if (!passphrase || passphrase.length < 8) {
    throw new Error('the passphrase must be at least 8 characters');
  }
  const salt = randomBytes(16);
  const iv = randomBytes(12);
  const key = await deriveKey(passphrase, salt, KDF_ITERATIONS);
  const plaintext = te.encode(JSON.stringify(library));
  const ciphertext = new Uint8Array(
    await crypto.subtle.encrypt({ name: 'AES-GCM', iv }, key, plaintext),
  );
  // The header is JSON on one line so the file can be inspected without being
  // decrypted, which makes it obvious what the format is.
  const header = JSON.stringify({
    magic: LIBRARY_MAGIC,
    kdf: 'PBKDF2-SHA256',
    iterations: KDF_ITERATIONS,
    cipher: 'AES-GCM-256',
    salt: toBase64(salt),
    iv: toBase64(iv),
  });
  return te.encode(`${header}\n${toBase64(ciphertext)}\n`);
}

// Decrypts. A wrong passphrase fails authentication inside AES-GCM, so it is
// reported as such rather than producing garbage.
async function openLibrary(bytes, passphrase) {
  const text = td.decode(bytes);
  const newline = text.indexOf('\n');
  if (newline < 0) throw new Error('this file is not a primer library');
  let header;
  try {
    header = JSON.parse(text.slice(0, newline));
  } catch (e) {
    throw new Error('this file is not a primer library');
  }
  if (header.magic !== LIBRARY_MAGIC) {
    throw new Error('this file is not a primer library');
  }
  const key = await deriveKey(
    passphrase,
    fromBase64(header.salt),
    header.iterations || KDF_ITERATIONS,
  );
  let plaintext;
  try {
    plaintext = await crypto.subtle.decrypt(
      { name: 'AES-GCM', iv: fromBase64(header.iv) },
      key,
      fromBase64(text.slice(newline + 1).trim()),
    );
  } catch (e) {
    throw new Error('wrong passphrase, or the file has been altered');
  }
  const library = JSON.parse(td.decode(plaintext));
  for (const field of ['designs', 'orders', 'reagents', 'outcomes', 'sequences']) {
    if (!Array.isArray(library[field])) library[field] = [];
  }
  return library;
}

// Adds a frozen design's orderable primers to the library.
//
// The design itself is stored by reference -- id, revision and snapshot digest
// -- so an order row can always be traced back, without the library becoming a
// second copy of every design.
function recordFrozenDesign(library, snapshot, dateLocal) {
  const reference = {
    design_id: snapshot.design_id,
    revision: snapshot.revision,
    snapshot_sha256: snapshot.snapshot_sha256,
    method: snapshot.method,
    subject: snapshot.subject,
    product_bp: snapshot.product_bp,
    date_local: dateLocal || snapshot.experiment_date_local,
  };
  const existing = library.designs.findIndex(
    (d) => d.design_id === reference.design_id && d.revision === reference.revision,
  );
  if (existing >= 0) library.designs[existing] = reference;
  else library.designs.push(reference);

  for (const p of snapshot.primers || []) {
    // Dedupe on sequence: the same oligo ordered for a second design is one
    // tube, and this is what makes "have I ordered this before?" answerable.
    const already = library.orders.find((o) => o.sequence_5to3 === p.sequence_5to3);
    if (already) {
      if (!already.used_by.some((u) => u.design_id === reference.design_id
        && u.revision === reference.revision)) {
        already.used_by.push({
          design_id: reference.design_id,
          revision: reference.revision,
          primer_id: p.id,
        });
      }
      continue;
    }
    library.orders.push({
      primer_id: p.id,
      sequence_5to3: p.sequence_5to3,
      length: p.length,
      tm_core: p.tm_core,
      first_ordered_local: reference.date_local,
      used_by: [
        { design_id: reference.design_id, revision: reference.revision, primer_id: p.id },
      ],
    });
  }
  return library;
}

// Has this oligo been ordered before? The question the library exists for.
function findOrder(library, sequence) {
  const wanted = String(sequence || '').toUpperCase().replace(/\s+/g, '');
  return library.orders.find((o) => o.sequence_5to3.toUpperCase() === wanted) || null;
}

function librarySummary(library) {
  return {
    designs: library.designs.length,
    oligos: library.orders.length,
    reagents: library.reagents.length,
    outcomes: library.outcomes.length,
    sequences: library.sequences.length,
  };
}
