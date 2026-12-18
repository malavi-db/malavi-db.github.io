/* =============================================================================
 * sequence-check.mjs
 * -----------------------------------------------------------------------------
 * The submit page's browser-side sequence checker.
 *
 * WHAT THIS IS FOR
 *   A submitter pastes one cytochrome b sequence and wants to know, before they
 *   write to a curator: is this already a named MalAvi lineage, or is it new?
 *
 * THE ONE ERROR IT MUST NOT MAKE
 *   Telling someone their sequence is new when it is already in MalAvi. That
 *   sends a duplicate name into a paper and into GenBank, where it is very hard
 *   to undo. Everything below is arranged around not doing that:
 *
 *   - It compares against EVERY lineage in the release, never a sample.
 *   - It is exact and deterministic: seed-and-extend over a k-mer index, then a
 *     full ungapped comparison. No heuristic scoring, no cutoffs that could
 *     silently drop a true match.
 *   - IUPAC ambiguity codes compare by base set, so a query with an N or an R
 *     at a position still matches a reference that has a concrete base there --
 *     and so does the reverse, a reference with an N against a submitter's clean
 *     read. An ambiguous site is not a difference, which is also what the
 *     submission guidance tells people. Ambiguous positions are handled the same
 *     way at every stage: in the comparison, in the exact scan, and in seeding.
 *   - When it cannot find a match it says so plainly and points at BLAST,
 *     rather than guessing at a nearest neighbour. And when it could not
 *     properly look -- a read so ambiguous that no stretch of it is definite
 *     enough to search with -- it says THAT, instead of reporting no match.
 *
 * It is a helper, not a verdict. A curator confirms every new lineage. The page
 * copy says so, and this module should never be made to sound more certain.
 *
 * Pure functions with no DOM access, so the whole thing runs under Node against
 * the real release. See tests/test_sequence_check.mjs.
 * ============================================================================= */

/* The MalAvi barcode window. Every reference is stored in the 479-column FRAME
   (cytochrome b positions 235-713); the WINDOW is the frame columns that count:
   compared, counted toward the minimum for a new lineage, and shown to people.
   Through the 2026-09-15 release the window is the whole frame; from the next
   edition it is frame columns 2-479, shown as positions 1-478. Which one is in
   force, and the minimums, come from the index payload through
   barcode-window.mjs (the twin of curation's barcode_window.py) rather than
   being written here, so the stated rule and the applied rule cannot drift
   apart. A payload without `window_first` is window 1, so the 2026-09-15
   payload gives exactly the answers it always gave
   (tests/test_window_identity.mjs). Placement, the reading frame and the site
   profile stay in frame columns; only counts, comparisons and the positions
   shown are confined to the window. */
import { windowFromPayload, DEFAULT_MIN_POSITIONS_NEW_LINEAGE } from "./barcode-window.mjs";

/* ---- IUPAC nucleotide codes ------------------------------------------------
   Each code maps to the set of concrete bases it can stand for. Two positions
   are "compatible" when their base sets overlap -- that is what makes an N
   match everything and an R (A or G) match an A but not a C. */
const IUPAC = {
  A: "A", C: "C", G: "G", T: "T", U: "T",
  R: "AG", Y: "CT", S: "CG", W: "AT", K: "GT", M: "AC",
  B: "CGT", D: "AGT", H: "ACT", V: "ACG", N: "ACGT"
};

/* Precomputed compatibility table: COMPATIBLE[a][b] is true when codes a and b
   share at least one concrete base. Building it once keeps the inner comparison
   loop to a pair of object lookups. */
const COMPATIBLE = (() => {
  const codes = Object.keys(IUPAC);
  const table = {};
  for (const a of codes) {
    table[a] = {};
    for (const b of codes) {
      table[a][b] = [...IUPAC[a]].some((base) => IUPAC[b].includes(base));
    }
  }
  return table;
})();

/* An ambiguous position is compared by base set (above), but it cannot be looked
   up in an exact k-mer index by letter -- the index holds concrete words only.
   Rather than throw such a window away, we expand it into the concrete words it
   could stand for and look each one up. This is what stops a mediocre read from
   blinding the checker entirely; see EXPANDING AMBIGUOUS SEEDS below.

   The budget is on the number of realizations, not the number of codes, because
   that is what the work is proportional to: one N is 4 words, two Ns are 16, one
   R is 2, an R and an N together are 8. Sixteen keeps the worst case at ~114
   windows x 16 lookups per orientation, negligible beside the comparison work
   that follows. */
const MAX_SEED_EXPANSION = 16;

/**
 * Expand a k-mer into the concrete ACGT words it is compatible with.
 *
 * Returns the single word unchanged when it is already concrete, an array of
 * realizations when it is ambiguous but within MAX_SEED_EXPANSION, and null when
 * it is too ambiguous to expand or contains something that is not a nucleotide
 * code at all (a gap, a stray letter). Null means "this window cannot be used as
 * a seed", which is the same answer the module gave for every ambiguous window
 * before.
 */
export function expandSeedWord(word, maxVariants = MAX_SEED_EXPANSION) {
  // Fast path: the overwhelming majority of windows are already concrete.
  if (!/[^ACGT]/.test(word)) return [word];

  /* Count the realizations before building any of them, so an unusable window
     costs a short loop rather than a large intermediate array. */
  let variants = 1;
  for (const code of word) {
    const bases = IUPAC[code];
    if (!bases) return null; // not a nucleotide code -- never seedable
    variants *= bases.length;
    if (variants > maxVariants) return null;
  }

  /* Build the cross product one position at a time. */
  let words = [""];
  for (const code of word) {
    const bases = IUPAC[code];
    const next = [];
    for (const prefix of words) {
      for (const base of bases) next.push(prefix + base);
    }
    words = next;
  }
  return words;
}

const COMPLEMENT = {
  A: "T", T: "A", U: "A", G: "C", C: "G",
  R: "Y", Y: "R", S: "S", W: "W", K: "M", M: "K",
  B: "V", V: "B", D: "H", H: "D", N: "N", "-": "-"
};

/** Reverse-complement a sequence, preserving ambiguity codes. */
export function reverseComplement(seq) {
  let out = "";
  for (let i = seq.length - 1; i >= 0; i--) out += COMPLEMENT[seq[i]] || "N";
  return out;
}

/**
 * Split pasted text into FASTA records, one per header line.
 *
 * A bare sequence with no header is one unnamed record. A pasted FASTA with
 * three records is three, each carrying the name from its header. This exists
 * because cleanSequence() used to be handed the whole paste and simply dropped
 * every header, which glued three sequences into one chimeric query: if any one
 * of them matched a known lineage the page said "Already in MalAvi" and said
 * nothing about the other two, one of which may have been new. So the page
 * splits first, then checks each record on its own -- see checkSequences().
 *
 * Whitespace-only text before the first header is not a record. A header with
 * nothing under it IS kept, so the page can say "nothing to check" against that
 * name rather than silently losing it. Empty input yields one empty unnamed
 * record for the same reason: the caller always has something to report on.
 */
export function splitFastaRecords(raw) {
  const text = raw == null ? "" : String(raw);
  const records = [];
  let current = null;
  for (const line of text.split(/\r?\n/)) {
    if (line.trim().startsWith(">")) {
      current = { name: line.trim().slice(1).trim() || null, lines: [] };
      records.push(current);
    } else {
      if (!current) {
        // Sequence before any header: an unnamed record, but only if there is
        // actually something in it (blank lines ahead of a header are not).
        if (!line.trim()) continue;
        current = { name: null, lines: [] };
        records.push(current);
      }
      current.lines.push(line);
    }
  }
  if (records.length === 0) records.push({ name: null, lines: [] });
  return records.map((record) => ({ name: record.name, raw: record.lines.join("\n") }));
}

/**
 * Pull a single nucleotide sequence out of whatever the user pasted.
 *
 * Accepts a bare sequence or FASTA. Drops header lines, whitespace, digits and
 * punctuation (so sequence copied out of a paper with line numbers still
 * works), uppercases, and keeps only letters and gap characters. Anything else
 * that survives is reported to the user as ignored rather than silently
 * dropped -- see countContent.
 *
 * ONE record only. Given several FASTA records this concatenates them, which is
 * never what anyone wants; callers with pasted text of unknown shape go through
 * splitFastaRecords() first (checkSequences() does).
 */
export function cleanSequence(raw) {
  if (raw == null) return "";
  return String(raw)
    .split(/\r?\n/)
    .filter((line) => !line.trim().startsWith(">"))
    .join("")
    .toUpperCase()
    .replace(/[\s0-9.*]/g, "")
    .replace(/[^A-Z-]/g, "");
}

/** Break a cleaned sequence down into the categories the checker reports on. */
export function countContent(sequence) {
  const unambiguous = (sequence.match(/[ACGTU]/g) || []).length;
  const ambiguous = (sequence.match(/[RYSWKMBDHVN]/g) || []).length;
  const gaps = (sequence.match(/-/g) || []).length;
  return {
    unambiguous,
    ambiguous,
    gaps,
    // Letters that are not nucleotide codes at all (E, F, P, ... ) -- usually a
    // sign that protein sequence or stray prose was pasted in.
    invalid: sequence.length - unambiguous - ambiguous - gaps,
    length: sequence.length
  };
}

/* ---- the reference index ---------------------------------------------------
   Built once from docs/assets/data/lineage_sequences.json, then reused for
   every query. The k-mer index maps each exact k-length word in every
   reference to the (entry, position) pairs where it occurs, which is what lets
   a query find its candidate references without comparing against all 5,000+.

   k = 16 is chosen so that the index stays small while guaranteeing candidate
   recovery for anything close enough to matter: a 470 bp query differing from a
   reference at d positions must contain an exact run of at least
   floor((470 - d) / (d + 1)) matching bases, which stays above 16 for d up to
   about 26 differences. Real "is this a new lineage?" cases differ at a handful
   of positions, far inside that bound. Anything more divergent is not a
   near-match question and is sent to BLAST. */
export const K = 16;

/* Seeds are taken every SEED_STRIDE bases rather than at every position. The
   whole point of a seed is to nominate candidates for exact scoring, and
   overlapping seeds nominate the same candidates over and over: at stride 1 a
   single query costs millions of index lookups, because conserved 16-mers occur
   in thousands of references at once.

   Stride 4 leaves a 470 bp query with ~114 seeds. A reference differing from it
   at d positions loses at most 4 seeds per difference (a difference falls
   inside 16/4 = 4 sampled windows), so d would have to exceed about 28 before
   every seed is destroyed -- far beyond the handful of differences that a
   "is this a new lineage?" question ever involves, and anything more divergent
   than that is a BLAST question, which is where the checker sends it. */
export const SEED_STRIDE = 4;

/* ---- CORROBORATION REQUIRED OF AN EXACT MATCH -------------------------------
   containmentOffset() calls an alignment exact when every overlapping position
   is COMPATIBLE. Compatible is not the same as observed: N is compatible with
   every base, so a query shorter than a reference's run of ambiguity codes
   slides wholesale into that run and comes back "0 differences over its whole
   length" having been told nothing at all. BUTJAM13 carries 175 N of 479 bp,
   and that one reference tied with the genuine match for 149 of 150 measured
   150 bp queries (malavi_sanger, METHODS_draft.md 5H.8).

   So an exact alignment must additionally be CORROBORATED: it must contain at
   least one unbroken stretch of positions where both sides are a single
   concrete base and they agree.

   K is reused as that length rather than a new number being invented. It is
   already this module's standard for "a stretch long enough to nominate a
   candidate" -- the seeded path accepts nothing shorter -- so the exact path is
   now held to the same evidentiary bar, by construction rather than by
   coincidence.

   Measured separation in the 2026-03-23 release: every genuine member of a
   reported equivalence class scores at least 25, because 25 is the shortest
   concrete run any of the 191 ambiguity-carrying references has anywhere; every
   wildcard match scores 0 to 2. No reference in the release can be excluded by
   this test at its own true offset. */
const EXACT_MATCH_CORROBORATION = K;

/* ---- EXPANDING AMBIGUOUS SEEDS ---------------------------------------------
   The reasoning above is about seeds destroyed by DIFFERENCES, and it is correct
   about those. Ambiguity codes destroy seeds by a different mechanism: they are
   excluded from the index and from seeding outright, because they cannot be
   matched as exact letters. An ambiguity code every s positions leaves clean
   runs of exactly s - 1 bases, so at s <= 16 a K = 16 seed has nowhere to sit
   and NOT ONE seed survives anywhere in the query.

   That was measured (malavi_sanger, METHODS_draft.md 5H.2): with an N every
   17 bp all 60 test queries were named correctly; with an N every 16 bp all 60
   returned "no close match" while a position-wise comparison named the source
   lineage from a median of 478 informative positions. An N every 16 bp is 30
   ambiguous calls in 479 bp -- a mediocre but ordinary Sanger trace. One base of
   spacing separated full function from total failure, with no warning.

   Two changes remove that cliff:
     1. Ambiguous query windows are expanded into their concrete realizations and
        each is looked up (expandSeedWord). One N per window costs 4 lookups, so
        the s = 16 case seeds normally again, and spacings below it degrade
        gradually instead of falling off an edge.
     2. When a query really is too ambiguous to seed at all, checkSequence says
        exactly that rather than asserting that no lineage matches -- because
        that assertion was false.
   Only query-side seeding changed; the reference index is built as before. */

/* ---- THE SITE PROFILE -------------------------------------------------------
   Every reference is held padded to exactly the 479-column frame (a 478-wide
   window-2 payload is re-embedded by barcode-window.mjs), so column c of one
   sequence is homologous to column c of every other. That makes
   a per-column tally of the bases MalAvi has ever seen possible, and the tally
   is what lets the checker say something a plain nearest-neighbour comparison
   cannot: "the base you have here has never been seen at this position in any
   lineage."

   Counts are weighted by how many LINEAGE NAMES carry a sequence, not by how
   many distinct sequences do, because the question a submitter is asking is
   about lineages.

   It is built here, from the index itself, rather than shipped as its own data
   file, so it can never describe a different release from the sequences beside
   it. Cost is one pass over 5,359 x 479 characters -- far less than the k-mer
   index built in the same function.

   Columns with poor coverage are excluded from the novelty judgement. Column 1
   is covered by only 2,337 of the 5,367 lineages, because both standard inner
   forward primers end one base into the window (see the primer frame reference
   in reference/cytb_primer_frame_reference/), and "never seen before" means
   very little where most lineages have nothing recorded at all. The 50%
   threshold is the same one malaviR's lineage_screen() uses, and in this
   release it excludes column 1 and nothing else. From window 2 on, column 1 is
   outside the window and is excluded for that reason before coverage is
   looked at (siteBaseCount). */
const MIN_SITE_COVERAGE = 0.5;

/* ---- HOW MUCH OVERLAP AN EXACT MATCH NEEDS ----------------------------------
   An exact match is scored over the positions where BOTH sides carry a single
   concrete base (`jointlyInformative` in compareAtOffset). Zero differences
   over 20 such positions is not an identity: a partial barcode laid over a
   thinly covered reference agrees everywhere it can and disagrees nowhere, and
   the old wording -- "Already in MalAvi, this is X" -- presented that as a
   settled answer. Below this floor the checker still says the sequence is not
   new (the never-call-a-known-lineage-new guarantee is untouched, and the
   verdict stays "known") but it stops claiming it IS that lineage and asks for
   a longer read instead.

   The value is the same one the curation pipeline uses for the same decision
   (MIN_COMPARABLE_TO_RANK in curation/src/malavi_curation/sequence_check.py),
   so the page and the curator report cannot disagree about whether a match is
   long enough to trust. */
export const MIN_INFORMATIVE_FOR_IDENTITY = 300;

/* ---- HOW MANY WINDOW POSITIONS A NEW LINEAGE NEEDS ---------------------------
   The curators' rule, voted at the meeting of 2026-11-05 and amended on
   2026-11-06: a NEW lineage needs at least 477 positions of the MalAvi barcode
   window read (of 479 through the 2026-09-15 release, of 478 from the next
   edition). "Read" means a single definite base (A, C, G or
   T) at a position INSIDE the window; ambiguity codes, gaps and bases that lie
   outside the window do not count.

   The rule applies to new lineages only. A short sequence that matches a known
   lineage is still reported as that lineage (subject to
   MIN_INFORMATIVE_FOR_IDENTITY above); nothing here changes that.

   The number itself comes from the payload (`min_length`, written from
   config/project.yml alignment.min_unambiguous_bp) through barcode-window.mjs,
   and lives on the index as index.window.minimum. This constant is what is
   used when a payload does not state one; every payload since 2026-11-13
   states 477. checkSequence() reads the minimum through
   minPositionsForNewLineage() and never hard-codes it, and the text shown on
   the page is built from the same value. */
export const MIN_POSITIONS_NEW_LINEAGE = DEFAULT_MIN_POSITIONS_NEW_LINEAGE;

/* The Leucocytozoon minimum (rule B) when a payload does not state one: equal
   to the general minimum, i.e. no relaxation.

   The curators voted (closed 2026-11-06; decision D1 of 2026-11-24) to accept
   476 for a Leucocytozoon read that lacks exactly the last two window
   positions, for the 478 bp barcode: the standard Leucocytozoon inner primers
   give a barcode that ends two positions before the window does (see
   reference/cytb_primer_frame_reference/). The 476 arrives with the window-2
   payload as `min_length_leucocytozoon`, and minPositionsForNewLineage()
   applies it only at window 2 (index.window.leucocytozoonRuleActive): the rule
   was proposed for the 478 bp barcode and is tied to it. */
export const MIN_POSITIONS_NEW_LINEAGE_LEUCOCYTOZOON = MIN_POSITIONS_NEW_LINEAGE;

/**
 * Which window positions (1-based FRAME columns) the submission reads with a
 * single definite base.
 *
 * `placement` is the result of placeInWindow(). Returned as a Set of frame
 * columns so that the caller can both count them (the number the curators'
 * minimum is compared with) and ask about particular columns (the
 * Leucocytozoon case asks about frame columns 478 and 479). A Set also means a
 * column can never be counted twice. At window 2, frame column 1 is outside
 * the window and is never in the Set.
 */
export function windowPositionsRead(index, placement) {
  const read = new Set();
  const { oriented, columns } = placement;
  for (let i = 0; i < oriented.length; i++) {
    const column = columns[i];
    // Bases outside the barcode window play no part in naming a lineage.
    if (!index.window.inWindow(column)) continue;
    // Only A, C, G and T count as read; an ambiguity code does not.
    if (BASE_INDEX[oriented[i]] !== undefined) read.add(column);
  }
  return read;
}

/**
 * The minimum number of window positions that must be read before a sequence
 * that differs from every lineage can be put forward as a new lineage.
 *
 * `genera` is the genus list of the closest match (the only evidence of genus
 * a sequence gives). `readColumns` is the Set from windowPositionsRead().
 *
 * The Leucocytozoon minimum (rule B) is used only when all three hold:
 *   - the window is the 478 bp barcode (window 2); at window 1 the rule is not
 *     in force and the general minimum applies to every read;
 *   - every genus of the closest match is Leucocytozoon;
 *   - the read lacks EXACTLY the last two window positions (frame columns 478
 *     and 479, named, not counted: index.window.lacksExactlyLastTwo), so a
 *     read that also misses an internal base is held to the general minimum.
 * Otherwise the general minimum (477) applies.
 */
export function minPositionsForNewLineage(index, genera, readColumns) {
  const window = index.window;
  if (!window.leucocytozoonRuleActive) return window.minimum;
  const onlyLeucocytozoon =
    genera.length > 0 && genera.every((genus) => genus === "Leucocytozoon");
  if (onlyLeucocytozoon && window.lacksExactlyLastTwo(readColumns)) {
    return window.minimumLeucocytozoon;
  }
  return window.minimum;
}

const BASE_INDEX = { A: 0, C: 1, G: 2, T: 3 };

/* ---- READING FRAME AND STOP CODONS -----------------------------------------
   The MalAvi window is in frame: column 1 is a first codon position, so codons
   are columns 1-3, 4-6, and so on. malaviR relies on the same convention
   (R/internal.R, .qc_codon_position), and it holds -- of the 5,359 sequences in
   the 2026-03-23 release only 18 carry a stop codon read this way.

   The genetic code is NCBI table 4, mold/protozoan/coelenterate mitochondrial,
   which is the right one for Plasmodium, Haemoproteus and Leucocytozoon. It
   differs from the standard code in exactly the way that matters here: TGA
   codes tryptophan rather than stop, so TAA and TAG are the only stops. Reading
   these sequences under the vertebrate mitochondrial code (table 2) invents
   stop codons that are not there; malaviR carries a regression test for that
   same mistake. */
const STOP_CODONS = new Set(["TAA", "TAG"]);

export function buildIndex(payload) {
  /* The window in force (barcode-window.mjs): window_first absent = 1. An
     inconsistent payload throws here, and the page says the index did not
     load, rather than reading columns it cannot trust. */
  const window = windowFromPayload(payload);

  const entries = payload.entries.map((e) => {
    /* Every stored sequence is held in frame columns with the columns outside
       the window blanked to gaps (window.toFrame). At window 1 that changes
       nothing. At window 2 a 478-wide sequence is re-embedded with one gap in
       front, so placement and the reading frame keep their frame columns, and
       because frame column 1 is then a gap on every reference it takes no part
       in any comparison, identity, distance or count. */
    const seq = window.toFrame(e.seq);
    // Gaps are alignment padding, not biology. Comparison happens on the
    // ungapped string, with the gapped original kept for display.
    const ungapped = seq.replace(/-/g, "");
    return {
      ...e,
      seq,
      ungapped,
      /* Whether this reference carries an ambiguity code, computed once here so
         the exact scan can route each reference to the right comparison: 191 of
         the 5,359 entries in the 2026-03-23 release do, and only those need the
         slower compatibility-aware containment test. */
      hasAmbiguity: /[^ACGT]/.test(ungapped)
    };
  });

  /* References are indexed at every position; only the QUERY is strided. That
     way a seed taken at any query offset still finds its reference, whatever
     the alignment offset between them happens to be. */
  const kmers = new Map();
  entries.forEach((entry, entryIndex) => {
    const s = entry.ungapped;
    for (let pos = 0; pos + K <= s.length; pos++) {
      const word = s.substr(pos, K);
      // A word containing an ambiguity code cannot be used as an exact seed,
      // because the query may legitimately carry a different code there.
      if (/[^ACGT]/.test(word)) continue;
      let bucket = kmers.get(word);
      if (!bucket) kmers.set(word, (bucket = []));
      bucket.push({ entryIndex, pos });
    }
  });

  /* Per-column base counts over the whole release. See THE SITE PROFILE.
     Indexed by FRAME column (column c at slot c - 1), so the profile and the
     placement speak the same coordinates at either window; a column outside
     the window holds only gaps after toFrame() and so stays at zero. At
     window 1 the frame and the window are the same 479 columns. */
  const windowLength = window.width;
  const frameLength = window.frameWidth;
  const siteCounts = new Int32Array(frameLength * 4); // A, C, G, T per column
  const siteCoverage = new Int32Array(frameLength);   // lineages with a base there
  for (const entry of entries) {
    const weight = entry.names.length;
    const gapped = entry.seq;
    const columns = Math.min(gapped.length, frameLength);
    for (let column = 0; column < columns; column++) {
      // Gaps and ambiguity codes are not evidence that a base was observed, so
      // they contribute to neither the counts nor the coverage.
      const base = BASE_INDEX[gapped[column]];
      if (base === undefined) continue;
      siteCounts[column * 4 + base] += weight;
      siteCoverage[column] += weight;
    }
  }

  /* Every lineage name in the release, sorted. Used by suggestLineageName to
     work out which numbers a host acronym has already used. */
  const allNames = [...new Set(entries.flatMap((e) => e.names))].sort();

  return {
    entries,
    kmers,
    /* The window object (barcode-window.mjs): inWindow, barcodePosition,
       positionLabel, the minimums. Everything below that is about the window
       asks it. */
    window,
    // The window's WIDTH: 479 at window 1, 478 at window 2. Every width shown
    // on a page is this number.
    windowLength,
    // The frame's width, 479 at either window: what placement and the site
    // profile are indexed by.
    frameLength,
    minLength: payload.min_length,
    release: payload.release,
    nLineages: payload.n_lineages,
    siteCounts,
    siteCoverage,
    allNames
  };
}

/**
 * How many lineages carry `base` at 1-based FRAME column `column`?
 *
 * Returns -1 when the column is outside the window, or is too poorly covered
 * across the release for its tally to mean anything (see MIN_SITE_COVERAGE).
 * Callers treat -1 as "no opinion" rather than as zero, which is the whole
 * point of separating it from a genuine count of nought.
 */
export function siteBaseCount(index, column, base) {
  if (!index.window.inWindow(column)) return -1;
  const slot = BASE_INDEX[base];
  if (slot === undefined) return -1;
  if (index.siteCoverage[column - 1] < MIN_SITE_COVERAGE * index.nLineages) return -1;
  return index.siteCounts[(column - 1) * 4 + slot];
}

/**
 * Count differences between a query and a reference at a fixed alignment
 * offset, over the region where they overlap.
 *
 * `offset` is where the query's first base sits within the reference; it may be
 * negative when the query extends past the reference's 5' end. Positions where
 * either side is ambiguous but compatible are NOT counted as differences.
 */
export function compareAtOffset(query, reference, offset) {
  const start = Math.max(0, -offset);
  const end = Math.min(query.length, reference.length - offset);
  let differences = 0;
  let compared = 0;
  let ambiguousSites = 0;
  /* Positions where BOTH sides are a single concrete base. These are the only
     positions that carry POSITIVE evidence about which lineage this is:
     agreement at a position where either side is unresolved is a
     non-contradiction, not an observation, and conflating the two is what let a
     mostly-N reference pass for a match (see EXACT_MATCH_CORROBORATION). */
  let jointlyInformative = 0;
  /* The longest unbroken stretch of those positions on which the two sides also
     AGREE. A bare count cannot tell "corroborated by one solid stretch" apart
     from "one base here, one base there", and it is the stretch that decides
     whether an alignment was found on evidence. */
  let longestConcreteAgreement = 0;
  let currentAgreementRun = 0;

  for (let i = start; i < end; i++) {
    const q = query[i];
    const r = reference[i + offset];
    const qSet = IUPAC[q];
    const rSet = IUPAC[r];
    // A gap on either side is alignment padding; skip it entirely rather than
    // scoring it, and do not count it toward the compared length. It also
    // breaks the agreement run, because a run has to be contiguous to mean
    // anything.
    if (!qSet || !rSet) {
      currentAgreementRun = 0;
      continue;
    }
    compared++;

    const bothConcrete = qSet.length === 1 && rSet.length === 1;
    if (bothConcrete) jointlyInformative++;

    if (!COMPATIBLE[q][r]) {
      differences++;
      currentAgreementRun = 0;
      continue;
    }
    if (!bothConcrete) {
      // Compatible, but only because at least one side is unresolved.
      ambiguousSites++;
      currentAgreementRun = 0;
      continue;
    }
    // Two concrete bases, compatible -- therefore identical. Real evidence.
    currentAgreementRun++;
    if (currentAgreementRun > longestConcreteAgreement) {
      longestConcreteAgreement = currentAgreementRun;
    }
  }
  return {
    differences,
    compared,
    ambiguousSites,
    jointlyInformative,
    longestConcreteAgreement,
    offset
  };
}

/** Keep one candidate per reference entry, preserving order. A candidate can be
    produced twice — once per orientation, or by both the exact scan and the
    seeded search. */
function dedupeByEntry(candidates) {
  const seen = new Set();
  const out = [];
  for (const candidate of candidates) {
    if (seen.has(candidate.entry)) continue;
    seen.add(candidate.entry);
    out.push(candidate);
  }
  return out;
}

/**
 * Where does `inner` sit inside `outer`, comparing by IUPAC base set rather than
 * by letter? Returns the first such offset, or -1 if there is none.
 *
 * `ambiguous` says whether either string can carry a code outside A/C/G/T. When
 * neither does -- true for 5,168 of the 5,359 references, against a concrete
 * query -- set containment and literal containment are the same question, and
 * the engine's own substring search answers it far faster than a JS loop.
 *
 * This matters because the letter-wise test alone was wrong: a reference with an
 * N where the submitter has a real base is the submitter's OWN lineage, and
 * `includes()` cannot see it. See findMatches's exact path.
 *
 * `minAgreementRun` is the corroboration requirement (EXACT_MATCH_CORROBORATION):
 * an accepted offset must also carry an unbroken run of at least this many
 * positions where both sides are a single concrete base and agree. It is tested
 * INSIDE the scan rather than applied afterwards to the returned offset, because
 * a reference can contain the query at more than one offset -- and if an
 * uninformative one came first, filtering afterwards would throw away a genuine
 * match sitting further along. Default 0 preserves the plain containment
 * question for callers that only want that.
 */
export function containmentOffset(outer, inner, ambiguous, minAgreementRun = 0) {
  if (inner.length > outer.length) return -1;
  if (!ambiguous) {
    /* Neither string carries a code outside A/C/G/T, so every position of a
       literal containment is two concrete bases in agreement: the run is the
       whole of `inner`, and the requirement reduces to a length test. */
    if (inner.length < minAgreementRun) return -1;
    return outer.indexOf(inner);
  }

  const lastOffset = outer.length - inner.length;
  for (let offset = 0; offset <= lastOffset; offset++) {
    let matches = true;
    let currentRun = 0;
    let longestRun = 0;
    for (let i = 0; i < inner.length; i++) {
      const a = inner[i];
      const b = outer[i + offset];
      const aSet = IUPAC[a];
      const bSet = IUPAC[b];
      /* A character that is not a nucleotide code is not "compatible with
         everything" -- it cannot be part of an exact match at all. */
      if (!aSet || !bSet || !COMPATIBLE[a][b]) {
        matches = false;
        break;
      }
      if (aSet.length === 1 && bSet.length === 1) {
        currentRun++;
        if (currentRun > longestRun) longestRun = currentRun;
      } else {
        // Compatible only because one side is unresolved: no evidence here.
        currentRun = 0;
      }
    }
    if (matches && longestRun >= minAgreementRun) return offset;
  }
  return -1;
}

/**
 * How many of the seed windows a query would sample can actually be used.
 *
 * Reported for the better of the two orientations, since findMatches tries both.
 * This exists so that "we found nothing" can be told apart from "we could not
 * look" -- the difference between a sequence that is genuinely unlike anything in
 * MalAvi and one that is simply too ambiguous for an exact-word index. Only
 * called when a query fails to match, so it costs nothing in the normal case.
 */
export function countUsableSeeds(sequence) {
  const cleaned = sequence.replace(/-/g, "");

  const countOneOrientation = (query) => {
    let sampled = 0;
    let usable = 0;
    for (let pos = 0; pos + K <= query.length; pos += SEED_STRIDE) {
      sampled++;
      if (expandSeedWord(query.substr(pos, K))) usable++;
    }
    return { sampled, usable };
  };

  const forward = countOneOrientation(cleaned);
  const reverse = countOneOrientation(reverseComplement(cleaned));
  return forward.usable >= reverse.usable ? forward : reverse;
}

/**
 * Find the best-matching reference lineages for a query.
 *
 * Tries the query in both orientations. Returns every reference tied at the
 * lowest difference count, because a sequence shared by several lineage names
 * must not be reported as just one of them.
 */
export function findMatches(index, querySequence, { maxCandidates = 400 } = {}) {
  const cleanedQuery = querySequence.replace(/-/g, "");
  if (!cleanedQuery) return null;

  /* Exact path. When the query carries no ambiguity codes, an exact match can
     be found by straight string containment, and -- importantly -- EVERY such
     match can be found, by scanning the whole reference set.

     That exhaustiveness is the point, not the speed. A short sequence can sit
     inside many different lineages: in this release the 210 bp RBQ16 is
     contained in 13 of them. Reporting only the first one found would tell a
     submitter "this is RBQ16" when the sequence cannot distinguish RBQ16 from
     twelve others. The scan costs a couple of milliseconds and removes that
     whole class of over-claim. */
  /* Candidates are ranked by how many bases they actually explain, not by
     difference count alone. Ranking on differences alone is actively dangerous:
     a 479 bp sequence one base away from LBPIP1 happens to contain the 210 bp
     RBQ16 exactly, and "0 differences over 210 bp" would beat "1 difference
     over 479 bp" -- reporting a genuinely new lineage as already named. Matched
     bases gets this right: 478 beats 210. */
  const matchedBases = (candidate) => candidate.compared - candidate.differences;

  /* ---- AN EXACT MATCH OVER ENOUGH POSITIONS SETTLES IDENTITY -----------------
     Matched bases alone gets the RBQ16 case right and a commoner case wrong.
     3,374 of the 5,542 sequences in the 2026-09-15 release are stored shorter
     than the 479 bp window (CCF2 and PFC1 hold 470 positions, SYBOR05 473). A
     full-window read of such a lineage agrees with it everywhere the lineage
     holds a base -- 470 matched -- while a full-length relative one base away
     scores 478 matched, and so outranked it. The page then said "Looks like a
     new lineage" about CCF2, PFC1 and SYBOR05 (found 2026-10-01 with three real
     submitted sequences): the one error this module must not make.

     The curators' rule (2026-09-24) is that a sequence identical to a stored
     lineage over the overlap IS that lineage, and completes it under the old
     name. So a candidate with no differences over at least
     MIN_INFORMATIVE_FOR_IDENTITY jointly determined positions outranks every
     candidate that has a difference, whatever each covers. The floor is the
     curation checker's own (see MIN_INFORMATIVE_FOR_IDENTITY), which ranks the
     same way; below it the old ranking still applies, so 210 bp of RBQ16 inside
     a new 479 bp lineage still cannot pass for an identity. The corroboration
     run is required here too, for the reason given at EXACT_MATCH_CORROBORATION. */
  const settlesIdentity = (candidate) =>
    candidate.differences === 0 &&
    candidate.jointlyInformative >= MIN_INFORMATIVE_FOR_IDENTITY &&
    candidate.longestConcreteAgreement >= EXACT_MATCH_CORROBORATION;

  const better = (a, b) => {
    if (!b) return true;
    const aSettles = settlesIdentity(a);
    const bSettles = settlesIdentity(b);
    if (aSettles !== bSettles) return aSettles;
    /* Between two that settle, the one agreeing over more positions where BOTH
       carry a definite base wins. `compared` also counts positions that only
       match through an ambiguity code, and a reference full of Ns would win on
       it against a lineage the query actually agrees with base for base. */
    if (aSettles && a.jointlyInformative !== b.jointlyInformative) {
      return a.jointlyInformative > b.jointlyInformative;
    }
    if (matchedBases(a) !== matchedBases(b)) return matchedBases(a) > matchedBases(b);
    return a.differences < b.differences;
  };

  /* The pre-2026-10-02 ranking, kept for one purpose: when the winner is a
     partial lineage, the page also reports the closest lineage measured over
     everything the query covers, so a reader sees both statements. */
  const closerOverall = (a, b) => {
    if (!b) return true;
    if (matchedBases(a) !== matchedBases(b)) return matchedBases(a) > matchedBases(b);
    return a.differences < b.differences;
  };

  const exactCandidates = [];
  if (!/[^ACGT]/.test(cleanedQuery)) {
    for (const [orientation, query] of [
      ["forward", cleanedQuery],
      ["reverse", reverseComplement(cleanedQuery)]
    ]) {
      for (const entry of index.entries) {
        const reference = entry.ungapped;
        // Either the query sits inside the reference (a truncated submission)
        // or the reference sits inside the query (the submitter sequenced more
        // than the barcode window). Both are exact matches.
        //
        // Containment is judged by base set, not by letter. Using `includes()`
        // alone made the short-circuit below unsound: it missed every reference
        // carrying an ambiguity code where the query has a concrete base, and
        // then returned some OTHER lineage that happened to contain the query
        // literally. That produced 19 confidently mis-named queries in the
        // 2026-08-02 sweep -- "Already in MalAvi -- this is X", with the
        // submitter's actual lineage not among the names shown
        // (METHODS_draft.md 5H.5). The set-wise test makes `perfect` the
        // complete equivalence class, which is what the short-circuit assumes.
        //
        // Set-wise containment on its own over-shoots in the other direction --
        // a mostly-N reference absorbs any short query -- so the offset must
        // also be corroborated by a real stretch of agreeing concrete bases.
        // See EXACT_MATCH_CORROBORATION.
        const queryInside = containmentOffset(
          reference, query, entry.hasAmbiguity, EXACT_MATCH_CORROBORATION
        );
        const referenceInside =
          queryInside < 0
            ? containmentOffset(query, reference, entry.hasAmbiguity, EXACT_MATCH_CORROBORATION)
            : -1;
        if (queryInside >= 0 || referenceInside >= 0) {
          /* Score the hit with the same function every other candidate goes
             through, at the offset where it was found (negative when the
             reference sits inside the query). That keeps `compared`,
             `differences` and `ambiguousSites` consistent across both paths --
             `better()` compares candidates from each -- and reports the
             ambiguous sites honestly instead of assuming an exact match has
             none, which stopped being true once containment became set-wise. */
          const offset = queryInside >= 0 ? queryInside : -referenceInside;
          exactCandidates.push({
            entry,
            orientation,
            ...compareAtOffset(query, reference, offset)
          });
        }
      }
    }
  }

  /* Short-circuit only when a match explains the WHOLE query with no
     differences. No other candidate can beat that, because matched bases can
     never exceed the query length -- so skipping the search is provably safe
     rather than merely quick. This is the common case: someone pasting a
     sequence straight out of MalAvi or GenBank. */
  /* `differences === 0` is guaranteed by how these candidates were found -- they
     are scored at an offset already shown to be compatible at every position --
     but it is asserted rather than assumed, because the whole soundness of
     returning early rests on it. */
  const perfect = exactCandidates.filter(
    (c) => c.compared === cleanedQuery.length && c.differences === 0
  );
  /* The early return is sound only when the perfect candidates are the best
     there is under better(). They are, unless NONE of them settles identity
     while some other exact candidate does: a reference that is mostly Ns can be
     "perfect" (compatible at every position of the query) on a few dozen real
     bases, while a partial lineage the query matches base for base over 470 is
     not perfect, only because it is shorter than the query. In that case the
     search goes on and the settled lineage wins. When some perfect candidates
     settle and others do not, only the ones that settle are the answer. */
  const perfectSettled = perfect.filter(settlesIdentity);
  const anySettledExact = exactCandidates.some(settlesIdentity);
  if (perfect.length && (perfectSettled.length || !anySettledExact)) {
    const ties = dedupeByEntry(perfectSettled.length ? perfectSettled : perfect);
    return {
      best: ties[0],
      ties,
      names: [...new Set(ties.flatMap((t) => t.entry.names))].sort(),
      // Nothing can be an exact match over more than the whole query, and the
      // lineages matched over less of it are not gathered on this path.
      shorterExact: [],
      closestOverall: null
    };
  }

  let best = null;
  for (const candidate of exactCandidates) if (better(candidate, best)) best = candidate;
  // Every candidate we actually scored, kept so ties can be gathered from this
  // set rather than by re-scanning the whole reference (which would cost
  // millions of character comparisons per query and stall the page).
  const scored = [];

  for (const [orientation, query] of [
    ["forward", cleanedQuery],
    ["reverse", reverseComplement(cleanedQuery)]
  ]) {
    /* Seed: collect votes for (reference, offset) pairs from shared k-mers.
       A vote means "this reference lines up with the query at this offset". */
    /* Each candidate carries two vote counts, because expanded seeds and
       concrete seeds have to be ranked separately -- see THE TWO RANKINGS. */
    const votes = new Map();
    for (let pos = 0; pos + K <= query.length; pos += SEED_STRIDE) {
      /* An ambiguous window is expanded into the concrete words it could be and
         all of them are looked up, instead of the window being discarded. Two
         realizations of one window can never match the same reference position,
         so a window still contributes at most one vote per (reference, offset)
         and the vote counts keep meaning "how many sampled windows agree". */
      const word = query.substr(pos, K);
      const words = expandSeedWord(word);
      if (!words) continue;
      const isConcrete = words.length === 1 && words[0] === word;
      for (const realization of words) {
        const bucket = index.kmers.get(realization);
        if (!bucket) continue;
        for (const hit of bucket) {
          // offset = where query position 0 sits inside the reference
          const offset = hit.pos - pos;
          const key = hit.entryIndex + ":" + offset;
          let tally = votes.get(key);
          if (!tally) votes.set(key, (tally = { total: 0, concrete: 0 }));
          tally.total++;
          if (isConcrete) tally.concrete++;
        }
      }
    }
    if (votes.size === 0) continue;

    /* ---- THE TWO RANKINGS ---------------------------------------------------
       Extend: score the best-supported candidates exactly. Sorting by vote count
       first means the true match is scored early; the cap only ever discards
       candidates that shared fewer exact words than 400 others.

       Two rankings are taken and their union scored, because expanded seeds
       systematically DISADVANTAGE one particular candidate: the reference the
       query actually came from, when the query carries ambiguity codes of its
       own. The index holds no word containing an ambiguity code, so at exactly
       the windows where the query is ambiguous its own source cannot be voted
       for -- while every other reference, which has concrete bases there, can be.
       Ranking on expanded votes alone therefore pushed real sources (RBQ15,
       RBQ18, RBQ19 and others) out of the top 400 and reported near-misses
       instead.

       Ranking by concrete votes alone is exactly what this module did before
       expansion existed, and that ranking recognized every sequence in the
       release. So it is kept as a floor: whatever the old seeding would have
       scored is still scored, and expansion only ever ADDS candidates. */
    const rankedKeys = new Set();
    for (const [property, eligible] of [
      ["total", () => true],
      ["concrete", (tally) => tally.concrete > 0]
    ]) {
      const ranking = [...votes.entries()]
        .filter(([, tally]) => eligible(tally))
        .sort((a, b) => b[1][property] - a[1][property])
        .slice(0, maxCandidates);
      for (const [key] of ranking) rankedKeys.add(key);
    }

    for (const key of rankedKeys) {
      const sep = key.lastIndexOf(":");
      const entryIndex = Number(key.slice(0, sep));
      const offset = Number(key.slice(sep + 1));
      const entry = index.entries[entryIndex];
      const result = compareAtOffset(query, entry.ungapped, offset);
      if (result.compared === 0) continue;

      const candidate = { entry, orientation, ...result };
      scored.push(candidate);
      if (better(candidate, best)) best = candidate;
    }
  }

  if (!best) return null;

  /* Gather every candidate tied with the winner, so a sequence carried by more
     than one lineage name is reported under all of them. Exact matches came
     from an exhaustive scan; seeded matches are drawn from `scored`, and
     identical sequences always seed identically, so the relevant entries are
     present whenever the winner is. */
  const bestSettles = settlesIdentity(best);
  const ties = dedupeByEntry(
    [...exactCandidates, ...scored].filter(
      (c) => c.differences === best.differences && c.compared === best.compared &&
        // A tie with a settled identity has to settle it too: a reference that
        // matches the same span only through ambiguity codes is not the answer.
        (!bestSettles || settlesIdentity(c))
    )
  );

  const names = [...new Set(ties.flatMap((t) => t.entry.names))].sort();

  /* The closest lineage over everything the query covers, when the winner is
     an exact match to something shorter and a candidate WITH differences
     explains more of the query. A read of full-length F with one base changed
     at a column partial P lacks is P by the curators' rule, and it is also one
     base from F; saying only the first would hide the second (review of
     2026-10-02). Null when the winner already explains the most. */
  let closestOverall = null;
  if (bestSettles) {
    let closest = null;
    for (const candidate of scored) {
      if (candidate.differences > 0 && closerOverall(candidate, closest)) closest = candidate;
    }
    if (closest && matchedBases(closest) > matchedBases(best)) {
      const closestTies = dedupeByEntry(scored.filter(
        (c) => c.differences === closest.differences && c.compared === closest.compared));
      closestOverall = {
        differences: closest.differences,
        compared: closest.compared,
        names: [...new Set(closestTies.flatMap((t) => t.entry.names))].sort()
      };
    }
  }

  /* Every OTHER lineage the query is identical to over enough positions to
     settle identity, but over fewer positions than the winner. A full-window
     read can agree with two partial lineages of different lengths, and naming
     only the longer one would hide that the shorter is equally uncontradicted.
     Longest first, then by name, so the order never depends on scan order. */
  const tiedEntries = new Set(ties.map((t) => t.entry));
  const shorterExact = dedupeByEntry(
    [...exactCandidates, ...scored].filter(
      (c) => settlesIdentity(c) && !tiedEntries.has(c.entry)
    )
  ).sort(
    (a, b) => b.compared - a.compared || a.entry.names[0].localeCompare(b.entry.names[0])
  );

  return { best, ties, names, shorterExact, closestOverall };
}

/* ---- PLACING THE QUERY IN THE BARCODE WINDOW --------------------------------
   Everything below the identity question -- how much of the barcode region was
   actually read, whether the sequence reads through in frame, whether a base is
   one MalAvi has never seen at that position -- needs to know which alignment
   COLUMN each base of the submitted sequence sits in. The match gives us that
   for free: findMatches already worked out the offset at which the query lines
   up with its closest reference, and every reference is padded to the window,
   so the reference's own gap pattern converts an offset into columns.

   Bases that fall outside the window are the case the checker used to say
   nothing about at all: someone who sequenced past the barcode region on either
   side was told the length of everything they pasted and left to assume all of
   it had been compared, when only the part inside the window ever is.

   Columns here are FRAME columns (1-479) at either window: placement needs the
   frame, because the references' gap patterns and the reading frame are laid
   out in it. "Inside", "before" and "after" are judged against the window, so
   at window 2 a base placed at frame column 1 counts as before the barcode. */

/**
 * Work out the alignment column of every base of the submitted sequence.
 *
 * `query` is the cleaned, ungapped sequence as pasted (forward orientation);
 * `best` is the winning candidate from findMatches. Returns the oriented
 * sequence that was actually compared, the 1-based frame column of each of its
 * positions (which may be below the window's first column or above its last,
 * meaning the base lies outside the barcode region), and a tally of how much
 * fell where. firstColumn and lastColumn are frame columns inside the window;
 * a page shows them through index.window.positionLabel().
 */
export function placeInWindow(index, query, best) {
  const oriented = best.orientation === "reverse" ? reverseComplement(query) : query;

  /* Column of each ungapped position of the reference. A short lineage is
     stored padded -- RBQ18 is 133 bp of sequence inside 479 columns -- so this
     is not the identity mapping and cannot be assumed to be. */
  const referenceColumns = [];
  const gapped = best.entry.seq;
  for (let column = 0; column < gapped.length; column++) {
    if (gapped[column] !== "-") referenceColumns.push(column + 1);
  }

  const columns = new Array(oriented.length);
  let inside = 0;
  let before = 0;
  let after = 0;
  let firstColumn = 0;
  let lastColumn = 0;

  for (let i = 0; i < oriented.length; i++) {
    // Where this base sits along the reference's own ungapped sequence.
    const referencePosition = i + best.offset;
    let column;
    if (referencePosition >= 0 && referencePosition < referenceColumns.length) {
      column = referenceColumns[referencePosition];
    } else if (referencePosition < 0) {
      /* The query starts before the reference does. Step back through whatever
         padding the reference carries at its 5' end: those columns are still
         inside the barcode region, and only once the padding runs out is the
         base genuinely outside it. */
      column = referenceColumns[0] + referencePosition;
    } else {
      column = referenceColumns[referenceColumns.length - 1] +
        (referencePosition - referenceColumns.length + 1);
    }
    columns[i] = column;

    // Before, inside or after the WINDOW (at window 1, frame columns 1-479).
    if (column < index.window.first) {
      before++;
    } else if (column > index.window.last) {
      after++;
    } else {
      inside++;
      if (!firstColumn || column < firstColumn) firstColumn = column;
      if (column > lastColumn) lastColumn = column;
    }
  }

  return { oriented, columns, inside, before, after, firstColumn, lastColumn };
}

/**
 * How the submission sits against the stored sequence of its match.
 *
 * Most lineages are stored shorter than the window (3,374 of 5,542 in the
 * 2026-09-15 release; the commonest case lacks position 1, which sits under the
 * forward primer). A submission identical to such a lineage over everything the
 * lineage holds is that lineage, and where it reads further it can complete the
 * stored sequence under the same name -- the curators' rule of 2026-09-24.
 *
 * Returns three counts:
 *   held         positions MalAvi holds for the lineage: every column that is
 *                not a gap and not N. A two- or three-base ambiguity code (K,
 *                R, ...) is a position MalAvi holds, imprecisely; a submission
 *                with a definite base there has not added a position, and
 *                whether it should replace the code is a curator's question,
 *                not something this page announces.
 *   heldCovered  how many of those the submission also covers. Less than `held`
 *                when the two overlap only in part, and then "identical over
 *                all N positions MalAvi holds" would be untrue.
 *   beyond       positions the submission determines (a single concrete base,
 *                inside the window) where the stored sequence has a gap or N.
 *
 * Flanking sequence outside the window counts for nothing: it is not barcode.
 * At window 2 that includes frame column 1, so a full Sanger read is not told
 * it "reads beyond" every lineage that lacks column 1 (review of 2026-11-24,
 * round 1, finding 6: the LK06 error).
 */
function positionsAgainstStored(index, placement, entry) {
  const { oriented, columns } = placement;
  const stored = entry.seq;
  const window = index.window;
  const isHeld = (code) => code !== undefined && code !== "-" && code !== "N";

  // Positions held: stored frame columns inside the window that are not a gap or N.
  let held = 0;
  for (let offset = 0; offset < stored.length; offset++) {
    if (window.inWindow(offset + 1) && isHeld(stored[offset])) held++;
  }

  let beyond = 0;
  const covered = new Set();
  for (let i = 0; i < oriented.length; i++) {
    const column = columns[i];
    if (!window.inWindow(column)) continue;
    const storedCode = stored[column - 1];
    if (isHeld(storedCode)) {
      if (IUPAC[oriented[i]]) covered.add(column);
    } else if (BASE_INDEX[oriented[i]] !== undefined) {
      beyond++;
    }
  }
  return { held, heldCovered: covered.size, beyond };
}

/**
 * Report positions the way the submitter can act on them: as a 1-based index
 * into the sequence they pasted, not into the reverse complement we may have
 * compared, and not into a copy with the gap characters taken out.
 *
 * `gapMap[i]` is the position, in the cleaned sequence including gaps, of the
 * i-th ungapped base.
 */
function submissionPosition(orientedIndex, orientedLength, reversed, gapMap) {
  const ungappedIndex = reversed ? orientedLength - 1 - orientedIndex : orientedIndex;
  return gapMap[ungappedIndex] + 1;
}

/** Positions of the non-gap characters of a cleaned sequence, in order. */
function ungappedToCleaned(sequence) {
  const map = [];
  for (let i = 0; i < sequence.length; i++) if (sequence[i] !== "-") map.push(i);
  return map;
}

/** "positions 231 and 402" / "positions 12, 231 and 402" -- no Oxford comma. */
function joinList(items) {
  if (items.length <= 1) return items.join("");
  return items.slice(0, -1).join(", ") + " and " + items[items.length - 1];
}

/**
 * How much of the barcode region the submission covers, and how much of it sits
 * outside.
 */
/* Exported for tests/test_barcode_window.mjs only (the inside = 0 guard cannot
   be reached through checkSequence with real data); the page does not call it. */
export function coverageCheck(index, placement) {
  const { inside, before, after, firstColumn, lastColumn } = placement;
  const outside = before + after;
  // The window's width (479 or 478), and the first and last positions read,
  // shown as barcode positions through the one conversion function.
  const window = index.windowLength;
  const label = index.window.positionLabel;

  /* With no base inside the window there are no first and last positions to
     name: firstColumn and lastColumn are then 0, and labeling them would print
     "before position 1" twice (code review B of 2026-11-25, NIT 4). */
  const span =
    inside === window
      ? `the whole ${window} bp barcode region`
      : inside === 0
        ? `none of the ${window} bp barcode region`
        : `${inside} bp of the ${window} bp barcode region (positions ` +
          `${label(firstColumn)}–${label(lastColumn)})`;

  if (outside === 0) {
    return { state: "pass", label: "Coverage", text: `Covers ${span}.` };
  }

  /* At window 2, a read whose only extra is frame column 1 (the base before
     the 478 bp barcode, the last base of the forward primer) is an ordinary
     full read, and curation accepts it as it is. It passes, with a plain note
     and no advice to trim (Vincenzo's ruling of 2026-11-25 on code review A,
     SHOULD 3). At window 1 there is no column before the window inside the
     frame, so `before` there is always real flanking sequence and this branch
     is never taken. */
  const columnsBeforeWindow = index.window.first - 1;
  if (after === 0 && columnsBeforeWindow > 0 && before === columnsBeforeWindow &&
      placement.columns.every((column) => column >= 1)) {
    return {
      state: "pass",
      label: "Coverage",
      text: `Covers ${span}. Your sequence includes 1 base just before the barcode; that base is not used.`
    };
  }

  /* Sequenced past the region. The comparison is still sound -- only the
     overlap is ever scored -- but the submitter has no way of knowing that from
     a length alone, and the flanking bases are neither checked nor named from. */
  const where = [];
  if (before) where.push(`${before} bp before it`);
  if (after) where.push(`${after} bp after it`);
  return {
    state: "warn",
    label: "Coverage",
    text:
      `Covers ${span}, plus ${joinList(where)}. ` +
      /* Singular for one base, plural otherwise (Vincenzo's ruling of
         2026-11-25: the old text said "Those 1 bp lie ... they were"). */
      (outside === 1
        ? "That 1 bp lies outside the barcode region: it was not compared, and it plays "
        : `Those ${outside} bp lie outside the barcode region: they were not compared, ` +
          "and they play ") +
      "no part in whether this is a new lineage. Trim to the barcode region before depositing."
  };
}

/**
 * The words that say which numbering a Frame or Sites position is in.
 *
 * Those two lines name positions along the sequence as pasted (so the
 * submitter can find them on the trace), while the Coverage line names barcode
 * positions. At window 2 the two numberings differ for every read (a full
 * 479-base read's base 241 is barcode position 240), so the Frame and Sites
 * positions are labeled as the submitter's own (code review A of 2026-11-25,
 * SHOULD 4). At window 1 no label is added: the window-1 answers are held to
 * the 84eca7e baseline (tests/fixtures/window1_baseline.json), and adding the
 * words there would change every Frame and Sites line on the live site. Set
 * LABEL_SEQUENCE_POSITIONS_AT_WINDOW_1 to true to label them at window 1 too
 * (and regenerate that baseline, saying why).
 */
const LABEL_SEQUENCE_POSITIONS_AT_WINDOW_1 = false;
function sequencePositionWords(index) {
  const label = index.window.first !== 1 || LABEL_SEQUENCE_POSITIONS_AT_WINDOW_1;
  return label ? " of your sequence" : "";
}

/**
 * Read the submission in frame and report stop codons.
 *
 * Only codons whose three columns all lie inside the window, and that are
 * wholly concrete, are read. A codon in sequence pasted from outside the
 * barcode region (vector, primer or flanking gene sequence) is not read, and
 * at window 2 neither is the codon of frame columns 1-3, because column 1 is
 * outside the window (code review B of 2026-11-25, SHOULD 1; review A, NIT 6).
 * An ambiguity code could stand for a stop or for something else, and
 * guessing either way would be inventing a finding.
 */
function frameCheck(index, placement, position) {
  const { oriented, columns } = placement;
  const inWindow = index.window.inWindow;

  // Column -> index in the oriented sequence, so a codon can be assembled from
  // its three columns rather than from three adjacent bases (which is only the
  // same thing when nothing is missing).
  const byColumn = new Map();
  for (let i = 0; i < columns.length; i++) byColumn.set(columns[i], i);

  let codonsRead = 0;
  const stops = [];
  for (const [column, index] of byColumn) {
    if ((column - 1) % 3 !== 0) continue; // not a first codon position
    // The whole codon must be inside the window: flank codons are not read.
    if (!inWindow(column) || !inWindow(column + 2)) continue;
    const second = byColumn.get(column + 1);
    const third = byColumn.get(column + 2);
    if (second === undefined || third === undefined) continue;
    const codon = oriented[index] + oriented[second] + oriented[third];
    if (/[^ACGT]/.test(codon)) continue;
    codonsRead++;
    if (!STOP_CODONS.has(codon)) continue;
    // Report the span in the submitter's own coordinates, low end first --
    // a reverse-complemented read runs the other way.
    const ends = [position(index), position(third)].sort((a, b) => a - b);
    stops.push({ codon, column, from: ends[0], to: ends[1] });
  }

  if (codonsRead === 0) return null; // nothing readable in frame; say nothing

  if (stops.length === 0) {
    return {
      state: "pass",
      label: "Frame",
      text: `Reads through all ${codonsRead} codons without a stop.`
    };
  }

  stops.sort((a, b) => a.from - b.from);
  const where = sequencePositionWords(index);
  const listed = stops
    .slice(0, 4)
    .map((s) => `${s.codon} at positions ${s.from}–${s.to}${where}`);
  const rest = stops.length - listed.length;

  return {
    state: "fail",
    label: "Frame",
    text:
      `Stop codon${stops.length === 1 ? "" : "s"} in the reading frame: ` +
      joinList(listed) + (rest > 0 ? `, and ${rest} more` : "") +
      ". Cytochrome b should read through the whole barcode region, so this " +
      "usually means a mis-called base, an insertion or deletion that has shifted " +
      "the frame, or sequence pasted in from outside the region. " +
      "(TAA and TAG are the only stops in these parasites; TGA codes tryptophan.)"
  };
}

/**
 * Compare each base against everything MalAvi has ever seen at that column.
 *
 * A base at a position where no lineage carries it is the single most useful
 * thing this profile can say: 97% of the lineages in the release carry no such
 * base at all when held out of their own reference, so it is rare enough to be
 * worth a second look at the trace, and common enough in bad reads to catch
 * real errors.
 */
function sitesCheck(index, placement, position) {
  const { oriented, columns } = placement;
  const unseen = [];
  let scarce = 0;
  let judged = 0;

  for (let i = 0; i < oriented.length; i++) {
    const base = oriented[i];
    const count = siteBaseCount(index, columns[i], base);
    if (count < 0) continue; // outside the window, ambiguous, or a thin column
    judged++;
    if (count === 0) unseen.push({ base, position: position(i), column: columns[i] });
    else if (count <= 2) scarce++;
  }

  if (judged === 0) return null;

  const scarceNote = scarce
    ? ` ${scarce} other base${scarce === 1 ? " sits" : "s sit"} at a position where ` +
      `${scarce === 1 ? "it is" : "they are"} carried by no more than two lineages.`
    : "";

  if (unseen.length === 0) {
    return {
      state: "pass",
      label: "Sites",
      text: `Every base is one MalAvi has seen at that position before.${scarceNote}`
    };
  }

  unseen.sort((a, b) => a.position - b.position);
  const where = sequencePositionWords(index);
  const listed = unseen.slice(0, 6).map((u) => `${u.base} at position ${u.position}${where}`);
  const rest = unseen.length - listed.length;

  return {
    state: "warn",
    label: "Sites",
    text:
      `${joinList(listed)}${rest > 0 ? `, and ${rest} more,` : ""} ` +
      `${unseen.length === 1 && rest === 0 ? "is a base" : "are bases"} found at ` +
      "that position in no other MalAvi lineage. That can be perfectly real, but it is " +
      "also what a mis-called base looks like — please check the trace at " +
      `${unseen.length === 1 ? "that position" : "those positions"} before naming it.` +
      scarceNote
  };
}

/* ---- NAMING A NEW LINEAGE ---------------------------------------------------
   From the submission guide, in Staffan Bensch's words: a new lineage gets "a
   5-6 letter acronym based on the scientific name of the first encountered host
   species followed by a two-digit number. The name must be unique for the
   database."

   The acronym is genus letters plus epithet letters, and BOTH widths are in
   real use -- Turdus migratorius has 24 lineages named TUMIG and 17 named
   TURMIG. So the checker does not pick one. It works out both candidates, says
   which numbers each has already used, and leaves the choice where it belongs:
   with the curator, who is confirming the name anyway. */

/** Two-digit zero padding, widening past 99 rather than truncating. */
function padNumber(n) {
  return String(n).padStart(2, "0");
}

/**
 * Which lineage names already use this acronym, and what the next number is.
 *
 * `claims` is the list of names claimed by submissions that have been received
 * but are not yet in a release, each with the date it was claimed. A claimed
 * number is not free: the submission guide's reason for sending names before
 * publication is that they are held for you, and priority runs by the date the
 * submission arrived. So the next proposal steps over the claims as well as over
 * the release, and the claims are reported rather than silently skipped -- being
 * told "TUMIG25 is spoken for, you would be TUMIG26" is the useful answer.
 *
 * `retired` is the list from retiredLineageNames(): names no longer in use,
 * which are never given again (decision D13). The proposal steps over them
 * too, and the ones built on this acronym are reported as `retired`. The key
 * is present only when some retired name uses the acronym, so a page that
 * passes no list (or an empty one) gets exactly the answer it always got.
 */
function acronymUsage(index, acronym, claims, retired = []) {
  const pattern = new RegExp("^" + acronym + "(\\d+)$");

  const numbers = [];
  for (const name of index.allNames) {
    const hit = pattern.exec(name);
    if (hit) numbers.push(Number(hit[1]));
  }

  const claimed = [];
  for (const claim of claims) {
    const hit = pattern.exec(claim.name);
    if (hit) claimed.push({ name: claim.name, claimed: claim.claimed, number: Number(hit[1]) });
  }
  claimed.sort((a, b) => a.number - b.number);

  // Retired names on this acronym, lowest number first.
  const retiredHere = [];
  for (const name of retired) {
    const hit = pattern.exec(name);
    if (hit) retiredHere.push({ name, number: Number(hit[1]) });
  }
  retiredHere.sort((a, b) => a.number - b.number || (a.name < b.name ? -1 : 1));

  const highestInRelease = numbers.length ? Math.max(...numbers) : 0;
  const highestClaimed = claimed.length ? claimed[claimed.length - 1].number : 0;
  const highestRetired = retiredHere.length ? retiredHere[retiredHere.length - 1].number : 0;
  const next = Math.max(highestInRelease, highestClaimed, highestRetired) + 1;

  const usage = {
    acronym,
    taken: numbers.length,
    highest: numbers.length ? acronym + padNumber(highestInRelease) : null,
    claims: claimed.map((c) => ({ name: c.name, claimed: c.claimed })),
    proposal: acronym + padNumber(next)
  };
  if (retiredHere.length) usage.retired = retiredHere.map((r) => r.name);
  return usage;
}

/**
 * Turn a host species name into the lineage names that are still free.
 *
 * Pure and offline, like everything else here: it reads the lineage names in
 * the loaded release, plus whatever names pending submissions have claimed, and
 * nothing else. It proposes; it does not assign.
 *
 * `reservations` is the reserved_names.json payload, or its `names` array, or
 * nothing at all. Nothing at all is a supported answer, not a failure: the feed
 * is optional, and a page that could not load it still gives the right answer
 * about the release -- it just cannot speak for submissions in the queue.
 *
 * `taxonomy` is the bird_names.json payload, and is optional in the same way.
 * When supplied, the result carries a `taxonomy` verdict on the host name (see
 * checkHostName). It never changes what is proposed: an unrecognized name still
 * gets its acronym, because taxonomy moves and a dated checklist is not the
 * authority on what a submitter found.
 *
 * `retired` is optional too: the names from retiredLineageNames(), which are
 * never given again (D13). Without it the answer is the one the page has
 * always given.
 */
export function suggestLineageName(index, hostName, reservations, taxonomy, retired = []) {
  const claims = Array.isArray(reservations)
    ? reservations
    : (reservations && reservations.names) || [];

  /* Keep only things that look like words. This drops "sp.", "cf.", authorities
     and any punctuation, so "Turdus sp." is correctly treated as a genus with no
     epithet rather than as a binomial. */
  const words = String(hostName == null ? "" : hostName)
    .split(/[^A-Za-z]+/)
    .filter((word) => word.length >= 3);

  if (words.length < 2) {
    return {
      ok: false,
      message:
        "Enter the host's scientific name (genus and species), for example " +
        "Turdus migratorius. The acronym is built from both."
    };
  }

  const typed = acronymOptions(index, words[0], words[1], claims, retired);
  // What the avian checklist makes of the name, when one was supplied.
  const verdict = checkHostName(taxonomy, words[0], words[1]);

  /* When the typed name is an older synonym, the acronyms for the CURRENT name
     are worked out as well. The page tells the submitter about the current name
     and says both are offered; it used to offer only the typed name's acronyms,
     so someone who typed Abrornis maculipennis was told about Phylloscopus
     maculipennis and then handed a number from the ABRMAC sequence with no way
     to see what PHYMAC had used. Which name to follow is still the submitter's
     call -- it should be the one their paper uses -- so neither set is chosen. */
  let synonym = null;
  if (verdict.status === "synonym") {
    const currentWords = String(verdict.current).split(/[^A-Za-z]+/).filter((w) => w.length >= 3);
    if (currentWords.length >= 2) {
      synonym = acronymOptions(index, currentWords[0], currentWords[1], claims, retired);
    }
  }

  return {
    ok: true,
    host: typed.host,
    options: typed.options,
    inUse: typed.inUse,
    // Whether any pending claim bore on this host at all, so the page can say
    // when it has checked the queue and found nothing rather than staying silent.
    claimsChecked: claims.length > 0,
    claimed: typed.claimed,
    taxonomy: verdict,
    // The current name's own acronyms when the typed name is a synonym; null
    // otherwise. Same shape as the top level: { host, options, inUse, claimed }.
    synonym
  };
}

/**
 * The acronyms one binomial yields, and what each has already used.
 *
 * Both widths that MalAvi uses, longer first: 3,336 of the 5,367 names in this
 * release use a six-letter acronym and 1,343 a five-letter one. A duplicate is
 * dropped, which is what happens when the genus is only two letters long.
 */
function acronymOptions(index, genusWord, epithetWord, claims, retired = []) {
  const genus = genusWord.toUpperCase();
  const epithet = epithetWord.toUpperCase();
  const acronyms = [...new Set([
    genus.slice(0, 3) + epithet.slice(0, 3),
    genus.slice(0, 2) + epithet.slice(0, 3)
  ])];

  const options = acronyms.map((acronym) => acronymUsage(index, acronym, claims, retired));
  // An acronym already in use for this host is the one to follow; show it first.
  options.sort((a, b) => b.taken - a.taken);

  return {
    host: genus.charAt(0) + genusWord.slice(1).toLowerCase() + " " + epithet.toLowerCase(),
    options,
    inUse: options.some((o) => o.taken > 0),
    claimed: options.some((o) => o.claims.length > 0)
  };
}

/**
 * Look a lineage name up: is it in the release, and has a submission claimed it?
 *
 * The name checker used to take a host species only, which answers "which name
 * is free?" and not "is THIS name taken, and by what?". Asked for on 2026-10-01
 * after PARMAJ01: a name proposed for a new sequence that the release already
 * uses for a lineage with a sequence and no host records, which no host-based
 * lookup would show.
 *
 * Pure and offline like the rest of this module. It reads the names and
 * sequences in the loaded release and the queue's claimed names, and returns
 * findings; it decides nothing. What it cannot know from those two files -- how
 * many host records a lineage has, or that the name is an older alternative
 * name of another lineage -- the page looks up in the release tables and adds.
 *
 * A leading genus prefix as written in alignments and trees (H_, P_, L_ and the
 * rest) is dropped before the lookup, and the comparison ignores case, because
 * that is how people type lineage names. `prefixDropped` says when that
 * happened so the page can show which name was actually looked up.
 *
 * `retired` (optional) is the list from retiredLineageNames(). With it, a typed
 * name that is no longer in use comes back with `retiredName: true`, and the
 * same-acronym summary lists the retired names on that acronym (`retired`).
 * Without it, or when nothing applies, those keys are absent and the answer is
 * the one the page has always given.
 */
export function lookupLineageName(index, typedName, reservations, retired = []) {
  const claims = Array.isArray(reservations)
    ? reservations
    : (reservations && reservations.names) || [];

  const typed = String(typedName == null ? "" : typedName).trim();
  if (!typed) {
    return { ok: false, message: "Type a lineage name, as in SGS1 or TURDUS1." };
  }
  if (!/^[A-Za-z0-9_\- ]+$/.test(typed) || typed.length > 40) {
    return {
      ok: false,
      message: "That does not read as a lineage name. Lineage names are letters and " +
        "digits, as in SGS1 or TUMIG19."
    };
  }

  /* H_SGS1, P-GRW04 and "L SISKIN2" all mean the lineage after the prefix. Only
     a single letter followed by a separator is treated as a prefix, so no real
     name (none carries a separator) can lose its first letter. */
  const compact = typed.replace(/\s+/g, " ");
  const prefix = /^[A-Za-z][_\- ]/.exec(compact);
  const wanted = (prefix ? compact.slice(2) : compact).replace(/[\s_\-]/g, "").toUpperCase();
  if (!wanted) {
    // "P_" or "-" on its own: a prefix or a separator with no name after it.
    return { ok: false, message: "Type a lineage name, as in SGS1 or TURDUS1." };
  }

  /* Names are compared in upper case: one release name (REB12p) carries a lower
     case letter, and a submitter cannot be expected to know that. */
  let entry = null;
  let releaseName = null;
  for (const candidate of index.entries) {
    const hit = candidate.names.find((name) => name.toUpperCase() === wanted);
    if (hit) {
      entry = candidate;
      releaseName = hit;
      break;
    }
  }

  const claim = claims.find((c) => String(c.name).toUpperCase() === wanted) || null;

  /* The other names built on the same letters (PARMAJ01 -> every PARMAJnn), in
     the release and in the queue: what someone choosing a number needs next.

     Only for a name in the current convention, a five- or six-letter acronym
     and a number of two digits or more. The older names (SGS1, GRW04, CCF2) are
     not built from a host acronym, and "2 lineages use the acronym SGS, up to
     SGS02" would be a sentence about a pattern that does not exist. */
  const conventional = /^([A-Z]{5,6})\d{2,}$/.exec(wanted);
  let sameAcronym = null;
  if (conventional) {
    const usage = acronymUsage(index, conventional[1], claims, retired);
    sameAcronym = {
      acronym: usage.acronym,
      taken: usage.taken,
      highest: usage.highest,
      claims: usage.claims
    };
    if (usage.retired) sameAcronym.retired = usage.retired;
  }

  const result = {
    ok: true,
    typed,
    name: releaseName || wanted,
    prefixDropped: Boolean(prefix),
    inRelease: Boolean(entry),
    release: index.release,
    claim: claim ? { name: claim.name, claimed: claim.claimed } : null,
    sameAcronym
  };
  // A name that was a MalAvi lineage and is no longer in use is never given
  // again (D13); the page says so beside what the Lineage History tells.
  if (!entry && retired.includes(wanted)) result.retiredName = true;
  if (!entry) return result;

  // Definite bases inside the window only (at window 2, never frame column 1).
  const held = index.window.determinedInWindow(entry.seq);
  return {
    ...result,
    genus: entry.genus || [],
    accession: entry.acc || [],
    // How many of the barcode positions MalAvi holds a definite base for.
    heldPositions: held,
    windowLength: index.windowLength,
    // Other lineage names stored with exactly the same sequence.
    sharesSequenceWith: entry.names.filter((name) => name !== releaseName)
  };
}

/**
 * Is this a real bird, according to the eBird/Clements checklist?
 *
 * Returns a verdict, never a veto. The checker's job here is to catch a typo or
 * an invented name before it becomes a lineage name in a paper and in GenBank --
 * not to decide what exists. Taxonomy moves, this checklist is a dated snapshot,
 * and a submitter naming a bird it has not caught up with is right more often
 * than the file is. So an unrecognized name is reported and the acronym is
 * offered anyway.
 *
 * Deliberately checked against the WHOLE checklist rather than MalAvi's own host
 * list. The interesting case for a new lineage is a parasite sequenced from a
 * host nobody has screened before: 11,167 species are in the checklist and only
 * about 2,300 have ever appeared in MalAvi, so validating against MalAvi's hosts
 * would reject the great majority of legitimate new host species.
 *
 * `checklist` is the bird_names.json payload, or nothing. Nothing is a supported
 * answer -- the page still works, it just cannot speak about the name.
 *
 * The returned `status` is one of:
 *   "unchecked"  no checklist was loaded
 *   "accepted"   a current eBird species
 *   "synonym"    a valid older name; `current` gives the name it resolves to
 *   "genus-only" the genus is real but the epithet is not one of its species
 *   "unknown"    neither the genus nor the name is in the checklist
 */
export function checkHostName(checklist, rawGenus, rawEpithet) {
  if (!checklist || !checklist.accepted) return { status: "unchecked" };

  /* The checklist stores names as they are written: capitalised genus, lower
     case epithet. Submitters type all sorts of things, so compare on a
     normalised form rather than demanding they get the casing right. */
  const genus = rawGenus.charAt(0).toUpperCase() + rawGenus.slice(1).toLowerCase();
  const epithet = rawEpithet.toLowerCase();
  const binomial = genus + " " + epithet;

  const species = checklist.accepted[genus];
  if (species && species.indexOf(epithet) !== -1) {
    return {
      status: "accepted",
      name: binomial,
      family: (checklist.families && checklist.families[genus]) || null
    };
  }

  const synonyms = checklist.synonyms && checklist.synonyms[genus];
  const current = synonyms && synonyms[epithet];
  if (current) {
    /* An older name. Both forms are reported and neither is chosen: the acronym
       should follow the name the submitter will publish, and which that is
       depends on what their paper says, not on what this file prefers. */
    return { status: "synonym", name: binomial, current };
  }

  if (species) {
    return {
      status: "genus-only",
      name: binomial,
      genus,
      family: (checklist.families && checklist.families[genus]) || null
    };
  }
  return { status: "unknown", name: binomial };
}

/* ---- EARLIER NAMES OF A MATCHED LINEAGE --------------------------------------
   From the next edition a merge retires names (FOUSEY01 into CINCOQ01, ...),
   and someone pasting a read from a paper that used the old name should see
   it. The payload carries, per sequence, a `formerly` list written by the
   exporter from the Lineage History (plan T5; trim plan s.3c.3):
     [{ name: "FOUSEY01", lineage: "CINCOQ01", event: "merged_into",
        release: "<edition>" }, ...]
   `lineage` is which of the sequence's current names the old name leads to;
   `event` is "merged_into" or "renamed" (the Lineage History's own words);
   `release` is the edition that made the change. A payload without the key
   (every payload through 2026-09-15) gives no statements. */
const FORMERLY_VERBS = { merged_into: "merged", renamed: "renamed" };

/** "CINCOQ01 also published as FOUSEY01 (merged in the <edition> edition)",
    once per earlier name, for the matched entries `ties`. */
export function formerlyStatements(ties) {
  const statements = [];
  const seen = new Set();
  for (const tie of ties || []) {
    const entry = tie.entry || tie;
    for (const earlier of entry.formerly || []) {
      if (!earlier || !earlier.name) continue;
      // Only the two events that carry a name forward; anything else is not
      // an earlier name of a current lineage.
      const verb = FORMERLY_VERBS[earlier.event];
      if (!verb) continue;
      const current = earlier.lineage || entry.names[0];
      const key = `${earlier.name}>${current}`;
      if (seen.has(key)) continue;
      seen.add(key);
      const when = earlier.release ? ` in the ${earlier.release} edition` : "";
      statements.push(`${current} also published as ${earlier.name} (${verb}${when})`);
    }
  }
  return statements;
}

/* ---- NAMES THAT ARE NEVER GIVEN AGAIN (decision D13 of 2026-11-24) -----------
   A name that has ever been a MalAvi lineage, merged or removed, stays
   unavailable for good, and numbering for a host acronym continues after the
   highest number ever used (gaps are expected and are not filled). The
   screen's taken-name set is current lineages + every OLD_NAME and
   LINEAGE_NAME in the Lineage History + names in the Removed Records table +
   alternative names of MalAvi form + reserved names (plan s.14.1); the site's
   name helper reads the same set from the published tables. The current
   lineages are the index's own names and the reserved names come from
   reserved_names.json, as before; this function supplies the rest, the names
   that are no longer current. */

/* A lineage name in the current convention: a five- or six-letter host acronym
   and a number of two digits or more. The same test lookupLineageName uses. An
   alternative name counts toward the taken set only in this form, so an
   author's own label such as "hLOPSWI01" (seven letters) never takes
   LOPSWI01 (plan s.15.9). */
const CONVENTIONAL_NAME = /^([A-Z]{5,6})\d{2,}$/;

/**
 * The retired names: every name the published tables record that is not a
 * current lineage of the loaded release, upper case, sorted.
 *
 * Each argument is a table's rows as objects keyed by column, or null when the
 * table is not on the site (today: no Lineage History or Removed Records
 * table is published, so the answer is empty and nothing changes):
 *   history         the Lineage History: `old`, `new` and `lineage`
 *   removedRecords  the Removed Records table: `lineage`, and `alt` for the
 *                   alternative names of a removed lineage
 *   altNames        the Lineage Names table: `alt` (conventional form only)
 */
export function retiredLineageNames(index, { history = null, removedRecords = null,
  altNames = null } = {}) {
  /* Each source is null (the release does not publish that table), its rows,
     or an Error (the release publishes it but it did not load). A table that
     did not load is NOT read as "no retired names": that would let a name that
     is never given again be proposed again (decision D13; code review A of
     2026-11-25, SHOULD 5). The caller is told, and proposes nothing. */
  const sources = [["Lineage History", history], ["Removed Records", removedRecords],
    ["Lineage Names", altNames]];
  const failed = sources.filter(([, rows]) => rows instanceof Error).map(([title]) => title);
  if (failed.length) {
    throw new Error(`the ${joinList(failed)} table${failed.length === 1 ? "" : "s"} did not ` +
      "load, so names no longer in use cannot be checked and no name is proposed. " +
      "Reload the page to try again");
  }
  const current = new Set((index.allNames || []).map((name) => String(name).toUpperCase()));
  const retired = new Set();
  const consider = (value, conventionalOnly) => {
    const written = String(value == null ? "" : value).trim();
    const name = written.toUpperCase();
    if (!name || current.has(name)) return;
    /* The form test is made on the name AS WRITTEN: MalAvi writes its names in
       capitals, and an author's label such as "lTUMIG40" (lower-case genus
       letter in front) is not one, even though its capitalized spelling would
       look like a six-letter acronym. */
    if (conventionalOnly && !CONVENTIONAL_NAME.test(written)) return;
    retired.add(name);
  };
  for (const row of history || []) {
    consider(row.old, false);
    consider(row.new, false);
    consider(row.lineage, false);
  }
  for (const row of removedRecords || []) {
    consider(row.lineage, false);
    consider(row.alt, true);
  }
  for (const row of altNames || []) consider(row.alt, true);
  return [...retired].sort();
}

/**
 * Check everything the user pasted, one FASTA record at a time.
 *
 * Returns one entry per record, in the order pasted, each as
 * `{ name, result }` where `name` is the FASTA header (null for a bare
 * sequence) and `result` is what checkSequence() returns for that record on
 * its own. The page reports each record under its own name, so "Already in
 * MalAvi" for one record cannot hide a new lineage in the next.
 */
export function checkSequences(index, raw) {
  return splitFastaRecords(raw).map((record) => ({
    name: record.name,
    result: checkSequence(index, record.raw)
  }));
}

/**
 * The full check for ONE sequence: content validation plus identity, as a
 * plain data structure. Rendering lives in the page; this returns only
 * findings. Pasted text that may hold several FASTA records goes through
 * checkSequences() instead.
 *
 * `verdict` is one of:
 *   "stop"    something is wrong with the input, or it is too short to judge.
 *             `tooShortForNewLineage` is true when the sequence differs from
 *             every lineage but reads fewer barcode window positions than a new
 *             lineage needs (see MIN_POSITIONS_NEW_LINEAGE); `positionsRead`
 *             and `minimumPositions` then carry the two numbers
 *   "known"   an exact match to one or more named lineages. `completes` is true
 *             when the submission also reads barcode positions that MalAvi's
 *             stored sequence for the match lacks: still the existing name, and
 *             the page asks for the sequence so the stored one can be completed
 *   "new"     no exact match, but a close relative was found
 *   "unknown" nothing close enough to say anything useful -- go to BLAST
 */
export function checkSequence(index, raw) {
  /* U (an RNA-style T) is read as T, as the matcher does (sequence-match.mjs).
     cleanSequence() keeps a U and countContent() counts it as a definite base,
     but the comparison, the window count, the frame and the site checks only
     know A, C, G and T, so a U used to be counted in the Length line and then
     ignored everywhere else (code review B of 2026-11-25, NIT 3). */
  const sequence = cleanSequence(raw).replace(/U/g, "T");
  const content = countContent(sequence);
  const checks = [];

  if (!sequence) {
    return {
      verdict: "stop",
      title: "Nothing to check",
      message: "Paste a nucleotide sequence, with or without a FASTA header.",
      content,
      checks
    };
  }

  if (content.invalid > 0) {
    checks.push({
      state: "fail",
      label: "Content",
      text:
        `${content.invalid} character${content.invalid === 1 ? "" : "s"} that are not ` +
        "nucleotide codes were found and ignored. Check that this is a DNA sequence."
    });
  } else {
    checks.push({ state: "pass", label: "Content", text: "Nucleotide codes only." });
  }

  if (content.ambiguous > 0) {
    checks.push({
      state: "warn",
      label: "Ambiguity",
      text:
        `${content.ambiguous} ambiguous position${content.ambiguous === 1 ? "" : "s"} ` +
        "(N, R, Y…). These are not counted as differences: a difference at an " +
        "ambiguous site does not make a new lineage."
    });
  }

  if (content.gaps > 0) {
    checks.push({
      state: "warn",
      label: "Gaps",
      text:
        `${content.gaps} gap character${content.gaps === 1 ? "" : "s"}. Cytochrome b ` +
        "should not carry indels — please check for a frameshift."
    });
  }

  const minLength = index.minLength;
  /* The "Length" line states the curators' minimum for naming a new lineage
     (MIN_POSITIONS_NEW_LINEAGE, 477 since 2026-11-06), not the release export's
     older `min_length` (470). Until 2026-11-13 it compared with the export's
     figure, so a 470-476 bp sequence showed "Length: pass" and then a "too
     short to name" verdict. A sequence with fewer definite bases in total than
     the minimum cannot have that many inside the barcode region, so this early
     line can never pass a sequence that the exact window count further down
     then refuses for length alone on fewer total bases. The minimum is about
     naming a NEW lineage; a shorter sequence that matches a known lineage is
     still reported as known. The minimum is the payload's (index.window.minimum,
     477 in every payload since 2026-11-13; MIN_POSITIONS_NEW_LINEAGE when a
     payload states none). */
  const generalMinimum = index.window.minimum;
  if (content.unambiguous < generalMinimum) {
    checks.push({
      state: "fail",
      label: "Length",
      text:
        `${content.unambiguous} bp of unambiguous sequence, below the ` +
        `${generalMinimum} bp minimum for naming a new lineage.`
    });
  } else {
    checks.push({
      state: "pass",
      label: "Length",
      text: `${content.unambiguous} bp of unambiguous sequence.`
    });
  }

  /* Identity is assessed even for short sequences: telling someone their 300 bp
     read already matches a named lineage is useful and safe. What a short
     sequence cannot support is naming something NEW, which the verdict below
     refuses to do. */
  const match = findMatches(index, sequence);

  if (!match) {
    /* Distinguish "we found nothing" from "we could not look". A query with an
       ambiguity code in every 16 bp window leaves the exact-word index with
       nothing to seed from, and the old copy below then told the submitter their
       sequence was probably very divergent or not cytochrome b at all -- a
       confident claim the checker had no evidence for, and one that was
       measurably false: these sequences were named lineages
       (METHODS_draft.md 5H.2). Expanded seeds handle the ordinary degraded read;
       when even that is not enough, say so plainly.

       Only for input that is actually nucleotide sequence: something with
       non-nucleotide characters in it (protein, pasted prose) also has no usable
       seeds, but "too ambiguous" is the wrong explanation for it -- the Content
       check above has already said the right one. */
    const seeds = countUsableSeeds(sequence);
    if (content.invalid === 0 && seeds.sampled > 0 && seeds.usable === 0) {
      checks.push({
        state: "fail",
        label: "Identity",
        text:
          "Not checked — every part of this sequence carries too many ambiguous " +
          "positions for the quick comparison. This is not evidence either way."
      });
      return {
        verdict: "unknown",
        title: "Too ambiguous to check here",
        message:
          "The ambiguous positions are spread so evenly that no stretch of this " +
          "sequence is definite enough for the quick check to use. This does not show " +
          "whether the sequence is new, and it may be a named lineage. Re-check the " +
          "trace if you can, try the full BLAST search, and also send the sequence to the curators for review.",
        content,
        match: null,
        checks
      };
    }

    checks.push({
      state: "warn",
      label: "Identity",
      text:
        "No MalAvi lineage shares a substantial exact stretch with this sequence. " +
        "That can mean it is very divergent, is not avian haemosporidian cytochrome b, " +
        "or is not in the standard barcode region."
    });
    return {
      verdict: "unknown",
      title: "No close match found",
      message:
        "No lineage in the database aligns with this sequence closely enough to allow for " +
        "evaluation. Try the full BLAST search and also send the sequence to the curators " +
        "for review.",
      content,
      match: null,
      checks
    };
  }

  const { best, names } = match;
  const nameList = names.join(", ");

  checks.push({
    state: best.orientation === "reverse" ? "warn" : "pass",
    label: "Orientation",
    text:
      best.orientation === "reverse"
        ? "Reverse-complemented. Flipped for you — no need to resubmit."
        : "Forward, as expected."
  });

  /* With a match in hand the submission can be placed in the alignment window,
     which is what the remaining checks all read from. */
  const placement = placeInWindow(index, sequence.replace(/-/g, ""), best);
  const gapMap = ungappedToCleaned(sequence);
  const position = (i) =>
    submissionPosition(i, placement.oriented.length, best.orientation === "reverse", gapMap);

  checks.push(coverageCheck(index, placement));

  if (best.differences === 0) {
    /* An exact match means the sequence is certainly already in MalAvi, which
       is the safe and important half of the answer. WHICH lineage it is can
       still be undecidable: a short sequence may sit inside many lineages, and
       claiming one of them would be a guess dressed as a result. */
    const ambiguousIdentity = names.length > 1;
    const genusText = [...new Set(match.ties.flatMap((t) => t.entry.genus))].join(" / ");

    /* Exact -- but over how many positions? See MIN_INFORMATIVE_FOR_IDENTITY.
       The verdict stays "known" so this can never be mistaken for a new lineage,
       and `lowCoverage` tells the page to paint it as a caution rather than a
       tick, because the title no longer says "this is X". */
    const informative = best.jointlyInformative;
    if (informative < MIN_INFORMATIVE_FOR_IDENTITY) {
      checks.push({
        state: "warn",
        label: "Genus",
        text: `${genusText}, read from only ${informative} positions.`
      });
      checks.push({
        state: "warn",
        label: "Identity",
        text:
          `Identical to ${nameList} over the ${informative} positions where both carry ` +
          `a definite base. That overlap is too short to call it the same lineage: at ` +
          `least ${MIN_INFORMATIVE_FOR_IDENTITY} are needed.`
      });
      checks.push({
        state: "warn",
        label: "Naming",
        text:
          "Nothing can be named from this. It is not new, and it is not confirmed as " +
          "an existing lineage either."
      });
      return {
        verdict: "known",
        lowCoverage: true,
        title: ambiguousIdentity
          ? `Matches ${names.length} lineages, but over only ${informative} bp`
          : `Matches ${nameList}, but over only ${informative} bp`,
        message:
          `This sequence is identical to ${nameList} over the ${informative} positions ` +
          "both cover, which is too short to call it the same lineage. A longer read " +
          "that covers more of the barcode is needed before this can be called " +
          (ambiguousIdentity ? "one of these" : nameList) + " or anything new. " +
          `Curators apply the same floor of ${MIN_INFORMATIVE_FOR_IDENTITY} positions.`,
        content,
        match,
        checks
      };
    }

    /* Does the submission read further than MalAvi's stored sequence does? Then
       the exact match is over what MalAvi holds, the name is still the existing
       one, and the longer sequence is worth sending: it completes the stored
       one under the same name. See positionsAgainstStored. With several tied
       lineages the smallest count is used, so the claim holds for every one. */
    const against = match.ties.map((tie) => positionsAgainstStored(index, placement, tie.entry));
    const beyondStored = Math.min(...against.map((a) => a.beyond));
    const reads = beyondStored > 0;
    const beyondText = `${beyondStored} more position${beyondStored === 1 ? "" : "s"}`;

    /* "Over all N positions MalAvi holds" is only said when the submission
       covers every one of them. A read that overlaps the stored sequence in
       part was compared over the overlap, and the page says that instead. */
    const first = against[0];
    const coversAllHeld = against.every((a) => a.heldCovered === a.held);
    const overWhat = first.heldCovered === first.held
      ? `all ${first.held} positions MalAvi holds for it`
      : `the ${best.compared} positions both cover (MalAvi holds ${first.held} for it)`;

    /* The positions the submission adds were compared with nothing, because the
       lineage it matches has nothing there. So they get the two checks a new
       sequence gets: does it read in frame, and is any base one MalAvi has
       never seen at its position. A stop codon means those positions cannot
       complete anything as they stand, and the page says so instead of inviting
       the sequence as a completion (review of 2026-10-02). */
    const addedQuality = reads
      ? [frameCheck(index, placement, position), sitesCheck(index, placement, position)].filter(Boolean)
      : [];
    const addedFails = addedQuality.some((check) => check.state === "fail");
    /* A completion is a read that covers everything MalAvi holds AND more. One
       that adds a few positions at one end while missing more at the other
       would shorten the stored sequence, not complete it. */
    const completes = reads && coversAllHeld && !addedFails;

    /* Other lineages this sequence is equally identical to, over fewer
       positions than the one named. Only raised when the named match is itself
       a partial sequence: a match over the whole region is the settled answer. */
    const alsoExact = reads ? match.shorterExact || [] : [];
    const alsoText = alsoExact
      .map((c) => `${c.entry.names.join(" / ")} (${c.compared} positions)`)
      .join(", ");

    /* The closest lineage over everything the submission covers, when that is
       not the one named. See closestOverall in findMatches. */
    const closest = reads ? match.closestOverall : null;
    const closestText = closest
      ? `Over all ${closest.compared} positions compared, the closest lineage is ` +
        `${closest.names.join(", ")}, at ${closest.differences} difference` +
        `${closest.differences === 1 ? "" : "s"}.`
      : "";

    checks.push({ state: "pass", label: "Genus", text: genusText });
    checks.push({
      state: ambiguousIdentity || alsoExact.length ? "warn" : "pass",
      label: "Identity",
      text:
        (ambiguousIdentity
          ? `Exact match over ${best.compared} bp, but to ${names.length} lineages: ${nameList}. ` +
            (reads
              ? "It is identical to each of them over the positions they hold, so nothing " +
                "here can tell them apart."
              : "This sequence is too short to tell them apart.")
          : reads
            ? `Exact match to ${nameList} over ${overWhat}.`
            : `Exact match to ${nameList} over ${best.compared} bp.`) +
        (alsoExact.length ? ` Also identical, over fewer positions, to ${alsoText}.` : "")
    });
    if (closest) {
      checks.push({ state: "warn", label: "Closest", text: closestText });
    }
    /* Earlier names of the matched lineage(s), when the payload carries them
       (`formerly`, from the next edition). A payload without the key, like
       today's, adds no line. */
    const formerly = formerlyStatements(match.ties);
    if (formerly.length) {
      checks.push({ state: "pass", label: "Formerly", text: formerly.join("; ") + "." });
    }
    for (const quality of addedQuality) checks.push(quality);
    if (completes) {
      checks.push({
        state: "pass",
        label: "Completes",
        text:
          `This sequence covers ${beyondText} of the barcode region than the sequence stored for this lineage. ` +
          "If you submit it, the stored sequence can be completed under the same name."
      });
    }
    checks.push({
      state: "pass",
      label: "Naming",
      text: "This sequence is already in the database and does not need a new name."
    });

    if (addedFails) {
      /* Identical where it can be compared, and not readable where it cannot.
         Still not a new lineage, so the verdict stays "known"; painted as a
         caution, because the title can no longer say "this is X" and stop. */
      return {
        verdict: "known",
        // Painted as a caution, like the thin-overlap answer, but for a different
        // reason, which `needsChecking` names: the match itself is settled.
        lowCoverage: true,
        needsChecking: true,
        completes: false,
        title: `Matches ${nameList}, but the rest of the read needs checking`,
        message:
          `Identical to ${nameList} over ${overWhat}. The ${beyondText} your sequence ` +
          "reads beyond that do not read cleanly in frame (see Frame below), so they " +
          "cannot complete the stored sequence as they stand, and they are not evidence " +
          "of a new lineage either. Check the read at those positions, and also send the sequence " +
          "to the curators for review.",
        content,
        match,
        checks
      };
    }

    if (ambiguousIdentity) {
      return {
        verdict: "known",
        completes,
        title: `Already in MalAvi: matches ${names.length} lineages`,
        message:
          `This sequence matches ${names.length} MalAvi lineages exactly over ` +
          `${best.compared} bp: ${nameList}. It is already in the database, so it does not ` +
          "need a new name, but " +
          (reads
            ? "it is identical to each of them over the positions they hold, so it " +
              "cannot be said here which of these it is. A curator can settle that."
            : "it is too short to say which of these it is. A longer " +
              "sequence, or a curator, can settle that."),
        content,
        match,
        checks
      };
    }

    return {
      verdict: "known",
      completes,
      title: `Already in MalAvi: this is ${nameList}`,
      message: completes
        ? `Identical to ${nameList}` +
          (best.entry.acc.length ? ` (GenBank ${best.entry.acc.join(", ")})` : "") +
          ` over ${overWhat}. Your sequence reads ` +
          `${beyondText} of the barcode region, which does not make it a new lineage. ` +
          (closest ? closestText + " " : "") +
          "Use the existing name, and send us the sequence: the stored one can be " +
          "completed under the same name. A curator confirms that."
        : reads
        ? `Identical to ${nameList}` +
          (best.entry.acc.length ? ` (GenBank ${best.entry.acc.join(", ")})` : "") +
          ` over ${overWhat}. ` + (closest ? closestText + " " : "") +
          "Use the existing name; no new lineage is needed."
        : `An exact match over ${best.compared} bp to ${nameList}` +
          (best.entry.acc.length ? ` (GenBank ${best.entry.acc.join(", ")})` : "") +
          ". Use the existing name; no new lineage is needed.",
      content,
      match,
      checks
    };
  }

  const identity = (100 * (1 - best.differences / best.compared)).toFixed(1);

  /* Reading frame and per-position novelty, the two checks malaviR's
     lineage_qc() runs on a candidate lineage. They are worth running here for
     the same reason they exist there: a sequence that differs from everything
     named is either a new lineage or a bad read, and these are what tell those
     two apart.

     They are run only when the sequence DOES differ from its closest match. An
     exact match to a named lineage is already in the database with whatever
     properties it has -- 18 lineages in this release carry a stop codon -- and
     reporting the database's own quirks back to someone who has simply
     re-sequenced a known lineage would be noise, not a finding. */
  const sequenceQuality = [
    frameCheck(index, placement, position),
    sitesCheck(index, placement, position)
  ].filter(Boolean);

  /* Is enough of the barcode window read to name a new lineage from? The
     curators' rule (see MIN_POSITIONS_NEW_LINEAGE) counts positions INSIDE the
     barcode window (479 wide at window 1, 478 at window 2) that carry a single
     definite base. That is a stricter and more exact measure than the one this
     branch used before, which compared the total count of definite bases
     anywhere in the pasted sequence with the release's `min_length` (470): a
     read with 466 window positions and a few flanking bases passed that test
     and was presented as a nameable new lineage. The old test is kept in the
     condition below only as a backstop, so that nothing that stopped before
     can pass now.

     The backstop compares the total with the minimum that APPLIES to this
     read, not with the payload's general `min_length`: at window 2 a
     Leucocytozoon read of exactly 476 window positions and nothing else is
     what rule B admits, and a backstop of 477 total bases would refuse it. At
     window 1 the minimum that applies is always the payload's `min_length`
     (477), so the condition is the one it has always been. */
  const readColumns = windowPositionsRead(index, placement);
  const positionsRead = readColumns.size;
  const minimumPositions = minPositionsForNewLineage(index, best.entry.genus || [], readColumns);
  const backstopMinimum = minLength === undefined || minLength === null
    ? minLength
    : Math.min(minLength, minimumPositions);

  if (positionsRead < minimumPositions || content.unambiguous < backstopMinimum) {
    /* The early "Length" line counted every definite base pasted. When that
       total meets the minimum but the barcode window holds fewer (bases
       outside the window, or at window 2 frame column 1), the line said
       "pass" above a "too short to name" answer (code review B of 2026-11-25,
       SHOULD 2). It is replaced by a failing line with the window count, the
       number the minimum is about. A Length line that already fails is left as
       it is: it does not contradict the answer. */
    if (positionsRead < minimumPositions) {
      const lengthAt = checks.findIndex((c) => c.label === "Length");
      if (lengthAt >= 0 && checks[lengthAt].state === "pass") {
        checks[lengthAt] = {
          state: "fail",
          label: "Length",
          text:
            `${positionsRead} bp of unambiguous sequence in the barcode region, below the ` +
            `${minimumPositions} bp minimum for naming a new lineage.`
        };
      }
    }
    checks.push({
      state: "fail",
      label: "Identity",
      text:
        `Closest is ${nameList} at ${best.differences} difference` +
        `${best.differences === 1 ? "" : "s"} over ${best.compared} bp, but the sequence ` +
        "is too short to name a new lineage from."
    });
    for (const quality of sequenceQuality) checks.push(quality);
    checks.push({
      state: "fail",
      label: "Naming",
      text:
        `No name can be given: ${positionsRead} of ${index.windowLength} barcode positions ` +
        `are read, and a new lineage needs at least ${minimumPositions}.`
    });
    return {
      /* "stop", not "new": the page paints it as a refusal and, with no
         `naming` flag, does not offer the naming box. The extra fields let the
         page or a test tell this case from the other "stop" results without
         reading the wording. */
      verdict: "stop",
      tooShortForNewLineage: true,
      positionsRead,
      minimumPositions,
      title: "Too short to name",
      message:
        `Only ${positionsRead} bp of unambiguous sequence in the barcode region. The closest ` +
        `match is ${nameList} (${identity}% identical). The minimum sequence length for ` +
        `naming a new lineage is ${minimumPositions} bp.`,
      content,
      match,
      checks
    };
  }

  /* The "Length" line near the top was written before the closest match was
     known, against the general minimum. When rule B has lowered the minimum for
     this read (window 2 only: a Leucocytozoon read lacking exactly the last two
     positions) and the read meets it, that early line would say "below the 477
     bp minimum" above a "new lineage" answer. It is replaced by the ordinary
     pass line. This never happens at window 1, where the minimum that applies
     is always the general one. */
  if (minimumPositions < generalMinimum && content.unambiguous >= minimumPositions) {
    const lengthAt = checks.findIndex((c) => c.label === "Length");
    if (lengthAt >= 0) {
      checks[lengthAt] = {
        state: "pass",
        label: "Length",
        text: `${content.unambiguous} bp of unambiguous sequence.`
      };
    }
  }

  checks.push({
    state: "warn",
    label: "Genus",
    text:
      `Probably ${best.entry.genus.join(" / ")}, inferred from the closest match at ` +
      `${identity}% identity. A curator confirms this.`
  });
  checks.push({
    state: "pass",
    label: "Identity",
    text:
      `Closest is ${nameList} at ${best.differences} difference` +
      `${best.differences === 1 ? "" : "s"} over ${best.compared} bp.`
  });
  for (const quality of sequenceQuality) checks.push(quality);
  checks.push({
    state: "warn",
    label: "Naming",
    text:
      "A name is needed. Enter the host species below to see which numbers " +
      "its acronym has already used."
  });

  return {
    verdict: "new",
    /* Tells the page to offer the naming box. The suggestion itself is made by
       suggestLineageName once the submitter has told us the host, which is the
       one thing a sequence cannot tell us. */
    naming: true,
    title: "Looks like a new lineage",
    message:
      `The closest match is ${nameList}, at ${best.differences} difference` +
      `${best.differences === 1 ? "" : "s"} over ${best.compared} bp (${identity}% identical). ` +
      "One difference from every lineage in the database is enough for a sequence to be " +
      "called a new lineage. Therefore, your sequence needs a name so that it can be " +
      "recorded as a new lineage.",
    content,
    match,
    checks
  };
}
