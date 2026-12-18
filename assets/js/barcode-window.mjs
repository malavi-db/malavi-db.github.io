/* =============================================================================
 * barcode-window.mjs
 * -----------------------------------------------------------------------------
 * The MalAvi barcode window, for the site's browser tools: the JavaScript twin
 * of curation/src/malavi_curation/barcode_window.py. Same arithmetic, same
 * words.
 *
 * TWO THINGS THAT USED TO BE CALLED "THE 479 BP WINDOW"
 *   - The FRAME. 479 columns: cytochrome b gene positions 235-713. Placement of
 *     a read, the reading frame (codon position 1 is frame column 1) and the
 *     site profile all work in frame columns. The frame never changes.
 *   - The WINDOW. The frame columns that COUNT: compared, counted toward the
 *     minimum for a new lineage, and shown to people. Through the 2026-09-15
 *     release the window is the whole frame (columns 1-479). From the next
 *     edition it is columns 2-479, 478 wide (the curators' vote of 2026-11-06).
 *     The first frame column is the last base of the forward primer and is
 *     dropped.
 *
 * WHERE THE WINDOW COMES FROM
 *   The sequence index payload (export/build_sequence_index.R). Its metadata
 *   carries `window_first` (1 or 2) from the next edition on. ABSENT means 1,
 *   so the 2026-09-15 payload, which has no such key, behaves exactly as it
 *   always did. `window_length` (the window's width) is kept in the payload,
 *   and is checked against `window_first` and `window_last` when those are
 *   present.
 *
 * NUMBERING SHOWN TO PEOPLE (decision D6 of 2026-11-24)
 *   Positions are shown as barcode positions 1..width: barcode position =
 *   frame column - (first - 1). At window 1 the two numberings coincide; at
 *   window 2 frame column 479 is shown as position 478. A frame column outside
 *   the window has NO barcode position: barcodePosition() returns null for it,
 *   and positionLabel() describes it instead of numbering it. Every place a
 *   position is shown goes through positionLabel() (or barcodePosition()), and
 *   nowhere else converts.
 *
 * Pure functions with no DOM access; tests/test_barcode_window.mjs runs them.
 * ============================================================================= */

/* The width of the frame: every stored sequence is this many columns, and a
   window-wide sequence is re-embedded into it. 479 at window 1 AND window 2.
   Python's barcode_window.FRAME_WIDTH; not a setting. */
export const FRAME_WIDTH = 479;

/* The only values window_first may take (Python's ALLOWED_WINDOW_FIRST):
   1, the whole frame, every release through 2026-09-15; 2, the 478 bp barcode. */
export const ALLOWED_WINDOW_FIRST = [1, 2];

/* Rule B's read shape: how many positions at the end of the window a
   Leucocytozoon read may leave unread (the standard Leucocytozoon inner primers
   stop two positions short; trim plan s.4a). Fixed by the vote, not a setting;
   windowFromPayload() refuses a Leucocytozoon minimum that does not match it. */
export const RULE_B_UNREAD_TAIL = 2;

/* The store's gap character, which pads an undetermined position. */
export const GAP = "-";

/* The four determined bases. An ambiguity code or a gap is not determined. */
const DETERMINED = new Set(["A", "C", "G", "T"]);

/* The new-lineage minimum the checker applies when the payload does not state
   one. It is the curators' 477 of 2026-11-06 (config/project.yml
   alignment.min_unambiguous_bp), which every payload since 2026-11-13 also
   carries as `min_length`. */
export const DEFAULT_MIN_POSITIONS_NEW_LINEAGE = 477;

/** A window description, a payload key or a position the helpers cannot use.
    The message says which value and what is allowed. */
export class WindowError extends Error {
  constructor(message) {
    super(message);
    this.name = "WindowError";
  }
}

/* A payload value as a whole number, or a WindowError naming the key. A boolean
   is refused on purpose, as in Python: `true` must never pass as 1. */
function wholeNumber(payload, key) {
  const value = payload[key];
  if (typeof value !== "number" || !Number.isInteger(value)) {
    throw new WindowError(`the sequence index's ${key} must be a whole number, not ` +
      `${JSON.stringify(value)}`);
  }
  return value;
}

/**
 * Build the window object a payload describes.
 *
 * Keys read, each optional except where said:
 *   window_first   1 or 2; ABSENT = 1 (every payload before the next edition)
 *   window_last    must be the last frame column (479) when present; the
 *                  window always ends where the frame ends (Python refuses any
 *                  other value, code review 2026-11-24 N1)
 *   frame_length   must be 479 when present
 *   window_length  the window's width; kept for older code; when present it
 *                  must equal window_last - window_first + 1
 *   min_length                  the new-lineage minimum (absent: 477)
 *   min_length_leucocytozoon    the Leucocytozoon minimum (rule B); absent:
 *                               equal to the general minimum
 *
 * Every inconsistency is refused with a WindowError; nothing is repaired. The
 * page then shows its "index did not load" message, which is the right outcome
 * for a payload whose columns cannot be trusted.
 */
export function windowFromPayload(payload) {
  const meta = payload || {};
  const has = (key) => meta[key] !== undefined && meta[key] !== null;

  // The frame width: a fact about the data, never a setting.
  const frameWidth = has("frame_length") ? wholeNumber(meta, "frame_length") : FRAME_WIDTH;
  if (frameWidth !== FRAME_WIDTH) {
    throw new WindowError(`the sequence index says the frame is ${frameWidth} columns; ` +
      `it is ${FRAME_WIDTH} and is not configurable`);
  }

  // The switch. Absent means 1, so a payload from before the switch loads as before.
  const first = has("window_first") ? wholeNumber(meta, "window_first") : 1;
  if (!ALLOWED_WINDOW_FIRST.includes(first)) {
    throw new WindowError(`the sequence index's window_first is ${first}; it must be ` +
      `${ALLOWED_WINDOW_FIRST.join(" or ")}`);
  }

  // The window ends at the last frame column, always.
  const last = has("window_last") ? wholeNumber(meta, "window_last") : frameWidth;
  if (last !== frameWidth) {
    throw new WindowError(`the sequence index's window_last is ${last}; it must be ` +
      `${frameWidth}, the last column of the frame`);
  }
  const width = last - first + 1;

  // window_length is kept for older code; it must agree with the two ends.
  if (has("window_length") && wholeNumber(meta, "window_length") !== width) {
    throw new WindowError(`the sequence index's window_length is ${meta.window_length}, but ` +
      `window_first ${first} and window_last ${last} make the window ${width} wide`);
  }

  // The two minimums, counted in determined bases inside the window.
  const minimum = has("min_length") ? wholeNumber(meta, "min_length")
    : DEFAULT_MIN_POSITIONS_NEW_LINEAGE;
  const minimumLeucocytozoon = has("min_length_leucocytozoon")
    ? wholeNumber(meta, "min_length_leucocytozoon") : minimum;
  // A minimum larger than the window could never be met, and the Leucocytozoon
  // minimum is a relaxation of the general one, never a stricter rule (as in Python).
  if (!(1 <= minimumLeucocytozoon && minimumLeucocytozoon <= minimum && minimum <= width)) {
    throw new WindowError(`the minimums (${minimum}; Leucocytozoon ${minimumLeucocytozoon}) ` +
      `do not fit the ${width}-column window`);
  }

  /* Rule B (vote closed 2026-11-06, D1) admits a Leucocytozoon read that lacks
     EXACTLY the last two window positions, and lacksExactlyLastTwo() tests
     those two columns by name. Its minimum therefore has to be the window less
     those two positions (476 at the 478-wide window). A payload that states
     any other Leucocytozoon minimum at window 2 describes a rule this page does
     not implement, so it is refused rather than half-applied (code review A of
     2026-11-25, SHOULD 2). The one other value accepted is the general minimum
     itself, which leaves rule B with no effect: that is what a window-2 payload
     without the key gives. At window 1 rule B is not in force (see
     leucocytozoonRuleActive below) and the value is not used, so it is not
     checked there. */
  if (first === 2 && minimumLeucocytozoon !== minimum &&
      minimumLeucocytozoon !== width - RULE_B_UNREAD_TAIL) {
    throw new WindowError(`the sequence index's min_length_leucocytozoon is ` +
      `${minimumLeucocytozoon}; at the ${width}-column window it must be ` +
      `${width - RULE_B_UNREAD_TAIL} (the window less its last ${RULE_B_UNREAD_TAIL} ` +
      `positions) or equal to min_length (${minimum})`);
  }

  return makeWindow({ frameWidth, first, last, minimum, minimumLeucocytozoon });
}

/**
 * The window object. Immutable, so nothing that was handed it can find it
 * changed. All positions are 1-based, as a curator counts them.
 */
export function makeWindow({ frameWidth = FRAME_WIDTH, first, last = frameWidth,
  minimum = DEFAULT_MIN_POSITIONS_NEW_LINEAGE, minimumLeucocytozoon = minimum }) {
  const width = last - first + 1;

  /** True when 1-based frame column `column` belongs to the window. */
  function inWindow(column) {
    return column >= first && column <= last;
  }

  /** The barcode position (1..width) a person is shown for frame column
      `column`, or null when the column is outside the window and so has no
      barcode position. Never converts a column outside the window. */
  function barcodePosition(column) {
    if (!Number.isInteger(column) || !inWindow(column)) return null;
    return column - (first - 1);
  }

  /** The frame column of barcode position `position` (1..width), or null when
      the position is outside 1..width. The inverse of barcodePosition(). */
  function framePosition(position) {
    if (!Number.isInteger(position) || position < 1 || position > width) return null;
    return position + (first - 1);
  }

  /**
   * THE function for showing a position. Frame column in, text out: the
   * barcode position as a number for a column inside the window, and a
   * description, not a number, for one outside it. Used by every message that
   * names a position, so that no page ever shows a frame column by mistake.
   */
  function positionLabel(column) {
    const position = barcodePosition(column);
    if (position !== null) return String(position);
    return column < first ? "before position 1" : `after position ${width}`;
  }

  /** The window's columns of a frame-wide sequence, in order. Anything that is
      not frame-wide is refused: slicing it would cut the wrong columns. */
  function windowSlice(frameSequence) {
    if (frameSequence.length !== frameWidth) {
      throw new WindowError(`windowSlice needs a sequence of the ${frameWidth}-column ` +
        `frame; this one is ${frameSequence.length} characters`);
    }
    return frameSequence.slice(first - 1, last);
  }

  /** A window-wide sequence put back into the frame, with a gap in every
      column outside the window (one in front at window 2). The inverse of
      windowSlice() for the window's columns. */
  function embed(windowSequence) {
    if (windowSequence.length !== width) {
      throw new WindowError(`embed needs a sequence of the ${width}-column window; ` +
        `this one is ${windowSequence.length} characters`);
    }
    return GAP.repeat(first - 1) + windowSequence + GAP.repeat(frameWidth - last);
  }

  /**
   * A stored sequence from the payload, as the frame-wide string the tools
   * work on, with every column outside the window blanked to a gap.
   *
   *   frame-wide (479)        columns outside the window become gaps. At
   *                           window 1 there are none, so the string comes
   *                           back unchanged.
   *   window-wide (478 at 2)  re-embedded with embed(), as Python's
   *                           Reference.from_fasta does with a 478 alignment.
   *   any other width         refused, at BOTH windows: which character is
   *                           which frame column is then unknown, and reading
   *                           it anyway would put the reading frame, the site
   *                           profile and every position shown one or more
   *                           columns off without any sign of it (code review
   *                           A of 2026-11-25, MUST 1: a window-1 payload of
   *                           478-wide data). At window 1 the window is the
   *                           frame, so the only width accepted is 479. The
   *                           2026-09-15 payload has 479 in all 5,542 entries.
   *
   * Blanking rather than trusting the exporter means a window-2 payload that
   * still carried frame column 1 would be masked all the same.
   */
  function toFrame(sequence) {
    if (sequence.length === frameWidth) {
      if (first === 1 && last === frameWidth) return sequence;
      return GAP.repeat(first - 1) + sequence.slice(first - 1, last) +
        GAP.repeat(frameWidth - last);
    }
    if (sequence.length === width) return embed(sequence);
    // Neither the frame nor the window: refuse, whatever the window.
    throw new WindowError(`a stored sequence is ${sequence.length} characters; at window ` +
      `${first} it must be ` + (width === frameWidth
        ? `${frameWidth} (the frame)`
        : `${width} (the window) or ${frameWidth} (the frame)`));
  }

  /** Number of A/C/G/T inside the window of a sequence in frame columns (case
      ignored). Characters past the frame are outside the window and count for
      nothing. */
  function determinedInWindow(sequence) {
    const text = String(sequence || "").toUpperCase();
    let count = 0;
    for (let i = 0; i < text.length; i++) {
      if (inWindow(i + 1) && DETERMINED.has(text[i])) count++;
    }
    return count;
  }

  /**
   * Rule B's read shape (vote closed 2026-11-06, decision D1 of 2026-11-24):
   * the read lacks EXACTLY the last two window positions. True when frame
   * columns last-1 and last (478 and 479) are both unread and every other
   * window column is read. Named columns, not a count, so a read that misses
   * one internal base and the last two can never qualify (trim plan s.4a).
   * `readColumns` is the Set of frame columns read with a definite base.
   */
  function lacksExactlyLastTwo(readColumns) {
    // The unread tail: frame columns last-1 and last (RULE_B_UNREAD_TAIL = 2).
    for (let column = last - RULE_B_UNREAD_TAIL + 1; column <= last; column++) {
      if (readColumns.has(column)) return false;
    }
    // Every window column before the tail must be read.
    for (let column = first; column <= last - RULE_B_UNREAD_TAIL; column++) {
      if (!readColumns.has(column)) return false;
    }
    return true;
  }

  return Object.freeze({
    frameWidth,
    first,
    last,
    width,
    minimum,
    minimumLeucocytozoon,
    // Rule B was proposed for the 478 bp barcode and is tied to it: with the
    // window at 1 its minimum is ignored (trim plan s.4b, "active only when
    // window_first: 2").
    leucocytozoonRuleActive: first === 2,
    inWindow,
    barcodePosition,
    framePosition,
    positionLabel,
    windowSlice,
    embed,
    toFrame,
    determinedInWindow,
    lacksExactlyLastTwo
  });
}

/* ---------------------------------------------------------------------------
 * Which file holds the sequence index
 *
 * From the next edition the payload has a per-edition file name (plan T5;
 * review 2026-11-24 round 1, finding 6): a browser holding the old checker in
 * its cache keeps fetching the old name and never meets 478-wide data it would
 * misread, and the new checker never reads an old file by accident. The name
 * is given by `sequence_index` in tables_index.json, which both pages already
 * load. ABSENT means the name every release through 2026-09-15 used.
 * --------------------------------------------------------------------------- */

/* The file name before per-edition names, and the fallback when none is given. */
export const DEFAULT_SEQUENCE_INDEX_FILE = "lineage_sequences.json";

/* What a per-edition name may look like: the old name, or the old name with an
   edition tag (letters, digits, dots and dashes). Anything else is refused, so
   a damaged tables_index.json can never point a page at some other file. */
const SEQUENCE_INDEX_FILE_FORM = /^lineage_sequences(_[A-Za-z0-9.-]+)?\.json$/;

/**
 * The sequence index's file name under assets/data/, from tables_index.json
 * (the parsed object).
 *
 *   key absent                 lineage_sequences.json, the name every release
 *                              through 2026-09-15 used (today's site)
 *   key a name of the right form   that name
 *   tables_index.json missing  refused (WindowError)
 *   key present but not a name of the right form   refused (WindowError)
 *
 * No fallback when something is wrong (code review A of 2026-11-25, SHOULD 5).
 * Falling back to the old name would run the page on whatever
 * lineage_sequences.json the server still holds, which after a per-edition
 * switch can be an older edition's data in the other window. The page then
 * says the index did not load, which is true.
 */
export function sequenceIndexFile(tablesIndex) {
  if (!tablesIndex || typeof tablesIndex !== "object") {
    throw new WindowError("the list of release files, tables_index.json, did not load, " +
      "so it is not known which file holds this edition's sequences");
  }
  if (tablesIndex.sequence_index === undefined) return DEFAULT_SEQUENCE_INDEX_FILE;
  const named = tablesIndex.sequence_index;
  if (typeof named === "string" && SEQUENCE_INDEX_FILE_FORM.test(named)) return named;
  throw new WindowError("the list of release files, tables_index.json, names the sequence " +
    `file as ${JSON.stringify(named)}, which is not a sequence file name`);
}
