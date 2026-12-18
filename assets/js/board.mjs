/* =============================================================================
 * board.mjs
 * -----------------------------------------------------------------------------
 * The curators' board: decrypting it, and putting what it says into words.
 *
 * WHAT THE BOARD IS
 *   One file, assets/data/board.json, written by curation/build_status_board.py
 *   from the review ledger. It says where every submission stands: its state,
 *   which curator recorded which verdict, what it is waiting on and since when,
 *   and where its report is. It is published ENCRYPTED, because this site is
 *   static and its repository is public, so nothing here can be kept from a
 *   reader except by encryption. The board page asks for a shared password and
 *   decrypts in the browser; nothing is sent anywhere.
 *
 * WHAT THE ENCRYPTION IS
 *   AES-256-GCM. The key is derived from the password with PBKDF2-HMAC-SHA256,
 *   using the salt and the iteration count carried in the file. Both are the
 *   browser's own WebCrypto, with no library. A wrong password fails the GCM
 *   authentication tag, which is how "wrong password" is told from "opened".
 *   The format is written by malavi_curation.status_board.encrypt, and a test on
 *   the Python side decrypts its output with THIS module under Node, so the two
 *   cannot drift apart unnoticed.
 *
 * WHAT IS NOT HERE
 *   No submitter's name, no reason for any verdict, no lineage name. The file
 *   does not carry them (see status_board.py), so this module could not show
 *   them if it tried.
 *
 * Pure functions with no DOM access, so all of it runs under Node. See
 * tests/test_board.mjs.
 * ============================================================================= */

/** Decode base64 into bytes, in the browser and under Node alike. */
function fromBase64(text) {
  const binary = atob(text);
  const bytes = new Uint8Array(binary.length);
  for (let i = 0; i < binary.length; i++) bytes[i] = binary.charCodeAt(i);
  return bytes;
}

/* What decryptBoard throws. `code` lets the page say the right thing without
   matching on message text: "password" for a password that does not open the
   file, "format" for a file this module does not understand, "unsupported" when
   the browser has no WebCrypto (an insecure origin, in practice). */
export class BoardError extends Error {
  constructor(code, message) {
    super(message);
    this.code = code;
  }
}

/**
 * Open the encrypted board with a password. Resolves to the board's data.
 *
 * `envelope` is the parsed board.json. `subtle` is the WebCrypto SubtleCrypto
 * to use; it defaults to the platform's own and is a parameter only so a test
 * can pass Node's.
 */
export async function decryptBoard(envelope, password, subtle) {
  const crypto = subtle || (globalThis.crypto && globalThis.crypto.subtle);
  if (!crypto) {
    throw new BoardError("unsupported",
      "This browser will not decrypt here. Open the page over https.");
  }
  if (!envelope || envelope.v !== 1 || envelope.cipher !== "AES-256-GCM" ||
      envelope.kdf !== "PBKDF2-HMAC-SHA256" || !envelope.salt || !envelope.iv ||
      !envelope.ciphertext || !(Number(envelope.iterations) > 0)) {
    throw new BoardError("format", "The board file is not in a form this page reads.");
  }

  const material = await crypto.importKey(
    "raw", new TextEncoder().encode(String(password)), "PBKDF2", false, ["deriveKey"]);
  const key = await crypto.deriveKey(
    { name: "PBKDF2", hash: "SHA-256", salt: fromBase64(envelope.salt),
      iterations: Number(envelope.iterations) },
    material, { name: "AES-GCM", length: 256 }, false, ["decrypt"]);

  let plain;
  try {
    plain = await crypto.decrypt(
      { name: "AES-GCM", iv: fromBase64(envelope.iv) }, key, fromBase64(envelope.ciphertext));
  } catch (err) {
    // AES-GCM authenticates: the wrong key cannot produce plausible garbage, it
    // fails outright. So a failure here is the password (or a damaged file).
    throw new BoardError("password", "That password does not open the board.");
  }
  try {
    return JSON.parse(new TextDecoder().decode(plain));
  } catch (err) {
    throw new BoardError("format", "The board opened but its contents could not be read.");
  }
}

/* ---- words ------------------------------------------------------------------
   The ledger's state names, as a curator would say them. */
const STATE_WORDS = {
  received: "Received, not screened yet",
  screening_failed: "Screening could not finish",
  ready_for_review: "Ready for review",
  in_review: "In review",
  held: "Flagged",
  awaiting_submitter: "Waiting for the submitter",
  approved: "Accepted",
  released: "Released",
  declined: "Declined",
  withdrawn: "Withdrawn",
  dormant: "Dormant"
};

export function stateWords(state) {
  return STATE_WORDS[state] || String(state || "");
}

/** "2026-10-04" from any timestamp the board carries; "" for none. */
export function dayOf(stamp) {
  const when = new Date(stamp);
  return Number.isNaN(when.getTime()) ? "" : when.toISOString().slice(0, 10);
}

/** "2026-10-04 21:50 UTC": for the one moment that matters to the hour. */
export function momentOf(stamp) {
  const when = new Date(stamp);
  return Number.isNaN(when.getTime())
    ? "" : when.toISOString().slice(0, 16).replace("T", " ") + " UTC";
}

/** Whole days from `stamp` to `now`, never negative; null if `stamp` is unreadable. */
export function daysSince(stamp, now = new Date()) {
  const when = new Date(stamp);
  if (Number.isNaN(when.getTime())) return null;
  return Math.max(0, Math.floor((now.getTime() - when.getTime()) / 86400000));
}

/** "today", "1 day", "12 days". */
export function daysWords(days) {
  if (days === null || days === undefined) return "";
  if (days === 0) return "today";
  return days === 1 ? "1 day" : `${days} days`;
}

/**
 * What a submission is waiting on, in words, as of `now`.
 *
 * The builder writes a code and its facts; the sentence is made here so that
 * the one thing that depends on when the page is read -- whether the hold after
 * an acceptance has run out -- is decided at reading time, not at build time.
 *
 * Returns { who, text }: `who` is the short answer to "whose move is it?"
 * (a curator, a lead curator, the submitter, the maintainer; empty while a hold
 * is running, when it is nobody's) and `text` is the sentence.
 */
export function waitingWords(waiting, now = new Date(), flags = []) {
  const w = waiting || {};
  switch (w.code) {
    case "screening":
      return { who: "the maintainer", text: "The automated checks have not run yet." };
    case "verdict":
      return { who: "a curator", text: "No verdict has been recorded on this revision." };
    case "flag": {
      // Every standing flag (board version 2 lists them, from any revision); a
      // version 1 file names only the oldest, through `w`.
      const standing = (flags && flags.length) ? flags
        : [{ id: w.flag || "", by: w.by || "a curator" }];
      const names = [...new Set(standing.map((f) => f.by || "a curator"))];
      const list = standing.map((f) => `${f.id} by ${f.by || "a curator"}`);
      // Corrected 2026-11-03. This used to say a flag "ends when the submitter's
      // answer comes in as a new revision". It does not: the ledger keeps a flag
      // from any revision standing (ledger.blocking_holds) until the curator who
      // placed it withdraws it or a lead curator clears it.
      return {
        who: joinNames(names),
        text: (standing.length === 1
          ? `Flag ${list[0]} stands. It stands until ${names[0]} withdraws it or a ` +
            "lead curator clears it."
          : `Flags ${joinNames(list)} stand. Each stands until the curator who placed ` +
            "it withdraws it or a lead curator clears it.") +
          " A new revision does not end a flag."
      };
    }
    case "correction_approval":
      return { who: "a lead curator",
               text: `Correction ${w.correction || ""} is waiting for a lead curator's approval.` };
    case "correction_recording":
      return { who: "the maintainer",
               text: `Correction ${w.correction || ""} is approved and has to be recorded and applied.` };
    case "submitter":
      return { who: "the submitter", text: "A question was put to the submitter." };
    case "hold": {
      const ends = new Date(w.ends);
      if (!Number.isNaN(ends.getTime()) && now.getTime() < ends.getTime()) {
        // Nobody's move: the hold is a wait, so there is no "waiting on" to name.
        return {
          who: "",
          text: `Accepted. The ${w.hours || 72}-hour hold, in which any curator can still ` +
            `flag it, ends ${momentOf(w.ends)}.`
        };
      }
      return { who: "the maintainer",
               text: "Accepted and the hold has ended. Next: the name confirmation to the " +
                 "submitter, then the next release." };
    }
    default:
      return { who: "", text: "" };
  }
}

/** "A", "A and B", "A, B and C". */
export function joinNames(names) {
  const list = (names || []).filter(Boolean);
  if (list.length <= 1) return list.join("");
  return list.slice(0, -1).join(", ") + " and " + list[list.length - 1];
}

/**
 * The standing flags of a row. Board version 2 carries them (every revision);
 * a version 1 file has none, and its flags are only in the waiting code, so the
 * page then shows no flag buttons rather than guessing links.
 */
export function flagsOf(row) {
  return (row && Array.isArray(row.flags)) ? row.flags : [];
}

/** "Assigned at the report of 2026-11-02: Luz Garcia-Longoria", or "". */
export function assigneeWords(row) {
  const a = row && row.assignee;
  if (!a || !a.name) return "";
  return `${a.name} (assigned when the report went out, ${dayOf(a.at)})`;
}

/**
 * The two buttons of one standing flag, as { label, hint, url } each.
 *
 * Withdraw: only the curator who placed the flag can withdraw it; the ledger
 * refuses anyone else's (ledger.retract_verdict), so the label names them.
 * Clear: a lead curator's action (ledger.override_hold), said in the label.
 * `hint` says what is left to do on the form, which depends on how much the
 * link could fill in (the entry ids pinned in config/project.yml).
 */
export function flagButtons(flag) {
  const f = flag || {};
  const route = f.route_filled ? "" : "Choose the route on the first page, then Next. ";
  const by = f.by || "the curator who placed it";
  return {
    withdraw: {
      label: `Withdraw ${f.id} (${by} only)`,
      // ledger.retract_verdict refuses anyone else, and a curator no longer active.
      hint: route + (f.withdraw_filled
        ? `The flag id ${f.id} is filled in.`
        : `Type the flag id ${f.id}.`) +
        ` Only ${by} can withdraw it, while still an active curator; otherwise a lead clears it.`,
      url: safeLink(f.withdraw_link)
    },
    clear: {
      label: `Clear ${f.id} (lead curators)`,
      // ledger.override_hold refuses a lead clearing their own flag.
      hint: route + (f.clear_filled
        ? `The hold id ${f.id} is filled in, and ${by} as the person consulted: change ` +
          "it if you consulted someone else. Give the date, how, and what was resolved."
        : `Type the hold id ${f.id} and who you consulted.`) +
        ` A lead cannot clear a flag of their own; they withdraw it.`,
      url: safeLink(f.clear_link)
    }
  };
}

/* The note at the top of a card's "Lead actions" block. */
export const LEAD_ACTIONS_NOTE =
  "For lead curators. Each link opens the verdict form with this submission, its " +
  "revision and the decision filled in. The decision is applied at the next intake " +
  "cycle (up to six hours), and only if the submission is still at this revision and " +
  "has no flag other than those shown here. From anyone but a lead curator it is " +
  "refused. No email is sent, except to a curator whose flag is cleared, once the " +
  "decision has been applied. The decision appears under \"Recent decisions\".";

/**
 * The "Lead actions" of a row, as [{ action, label, hint, url }].
 *
 * The builder writes `lead_actions` only when the form's "Lead decision" page is
 * configured (status_board.py _lead_actions); an older file, or a card with
 * nothing to offer, has none, and this returns []. The words are here; the link
 * comes from the decrypted file and is kept only if safeLink accepts it, so an
 * action whose link is missing or not a Google Forms link is left out.
 *
 *   accept  the lead's own approval, or one a curator gave by email (chosen on
 *           the form), with the flags shown cleared in the same step;
 *   clear   the flags shown, and nothing else;
 *   ask     "Waiting on the submitter". The builder does not offer it on an
 *           accepted submission.
 */
export function leadActions(row) {
  const listed = (row && Array.isArray(row.lead_actions)) ? row.lead_actions : [];
  const out = [];
  for (const item of listed) {
    const url = safeLink(item && item.link);
    if (!url) continue;
    const flags = Array.isArray(item.flags) ? item.flags.map(String) : [];
    const named = joinNames(flags);
    if (item.action === "accept") {
      out.push({
        action: "accept",
        label: flags.length ? `Accept and clear ${named}` : "Accept",
        hint: "Records your own approval, or one a curator gave by email: choose the " +
          "curator on the form. Type the evidence line (whose email, the date, the subject)." +
          (flags.length
            ? ` ${named} ${flags.length === 1 ? "is" : "are"} cleared in the same step: ` +
              "check who was consulted and give the date."
            : ""),
        url
      });
    } else if (item.action === "clear" && flags.length) {
      out.push({
        action: "clear",
        label: `Clear ${named}`,
        hint: "Clears the flags shown and nothing else. Check who was consulted, give " +
          "the date and type the evidence line.",
        url
      });
    } else if (item.action === "ask") {
      out.push({
        action: "ask",
        label: "Waiting on the submitter",
        hint: "Records that a question was put to the submitter; type what was asked. " +
          "Nothing is sent: write to the submitter yourself. The wait ends when a revised " +
          "workbook is uploaded and cannot otherwise be undone from the board. The " +
          "submitter is reminded automatically after 14 and 30 days.",
        url
      });
    }
  }
  return out;
}

/* The note above the "Recent decisions" list (2026-11-22). */
export const RECENT_DECISIONS_NOTE =
  "The latest decisions recorded in the review ledger on any submission, newest first, " +
  "whatever route they came by: the verdict form, a lead decision from this board, or " +
  "the maintainer's command line. A lead's acceptance is not emailed to the curators; " +
  "it is listed here.";

/**
 * One item of the board's `recent` list as a sentence, or "" for an item this
 * page does not know how to say (a newer builder's action, a damaged item).
 *
 * The builder (status_board.py _recent_decisions) writes a short action code and
 * the curators' names; the words are made here, like every other sentence on
 * the board:
 *
 *   accepted / flagged / rejected   "Ben Second accepted MALAVI-SUB-...-000002."
 *   withdrew                        "... withdrew flag V1 on ...", naming the
 *                                   flag's owner when it was not the actor
 *   cleared                         "Ada Lead cleared Ben Second's flag V1 on ..."
 *   waiting                         "... marked ... as waiting on the submitter."
 *
 * `entered_by` adds "(entered by Ada Lead)", `board` adds "from the board".
 */
export function decisionWords(item) {
  const d = item || {};
  const by = d.by || "A curator";
  const id = d.submission || "a submission";
  let text;
  switch (d.action) {
    case "accepted":
    case "flagged":
    case "rejected":
      text = `${by} ${d.action} ${id}`;
      break;
    case "withdrew":
      text = (d.flag_by && d.flag_by !== by)
        ? `${by} withdrew ${d.flag_by}'s flag ${d.flag || ""} on ${id}`
        : `${by} withdrew flag ${d.flag || ""} on ${id}`;
      break;
    case "cleared":
      text = d.flag_by
        ? `${by} cleared ${d.flag_by}'s flag ${d.flag || ""} on ${id}`
        : `${by} cleared flag ${d.flag || ""} on ${id}`;
      break;
    case "waiting":
      text = `${by} marked ${id} as waiting on the submitter`;
      break;
    default:
      return "";
  }
  const extras = [];
  if (d.entered_by) extras.push(`entered by ${d.entered_by}`);
  if (d.board) extras.push("from the board");
  return text.replace(/\s+/g, " ").trim() + (extras.length ? ` (${extras.join(", ")})` : "") + ".";
}

/** The board's `recent` list, each item with its sentence; [] for an older file. */
export function recentDecisions(board) {
  const listed = (board && Array.isArray(board.recent)) ? board.recent : [];
  const out = [];
  for (const item of listed) {
    const text = decisionWords(item);
    if (text) out.push({ at: item.at, text });
  }
  return out;
}

/** One verdict as a phrase: "V1 flagged by A Curator, 2026-10-01". */
export function verdictWords(verdict) {
  const base = `${verdict.id} ${verdict.verdict} by ${verdict.curator}, ${dayOf(verdict.at)}`;
  return verdict.standing ? base : `${base} (${verdict.ended || "no longer standing"})`;
}

/**
 * Only an https link to the two Google hosts the board links to is rendered as
 * a link. The file is ours, but it is also decrypted input, and a link is the
 * one place where its content becomes something a click acts on.
 */
export function safeLink(url) {
  try {
    const parsed = new URL(String(url || ""));
    if (parsed.protocol !== "https:") return "";
    return ["drive.google.com", "docs.google.com"].includes(parsed.hostname) ? parsed.href : "";
  } catch (err) {
    return "";
  }
}
