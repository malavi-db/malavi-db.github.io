/* =============================================================================
 * downloads.mjs
 * -----------------------------------------------------------------------------
 * The "Previous release" link of the Tables page (A24, ruled 2026-11-25): the
 * current release keeps its loose files and its zip; exactly one previous release
 * stays online, as its zip only.
 *
 * Which release that is comes from assets/data/downloads.json, written by
 * export/prune_site_files.py after it has removed everything else, so the page
 * never offers a file that is not there. The link is shown only when that file
 * describes the release the rest of the page shows (site_stats.json) and names an
 * earlier, well-formed date; anything else hides it.
 *
 * Pure function; see tests/test_downloads.mjs.
 * ============================================================================= */

const DATE = /^\d{4}-\d{2}-\d{2}$/;

/* {release, href} for the previous release's zip, or null when there is none to offer. */
export function previousRelease(downloads, currentRelease) {
  if (!downloads || typeof downloads !== "object") return null;
  if (typeof currentRelease !== "string" || downloads.release !== currentRelease) return null;
  const previous = downloads.previous_release;
  if (typeof previous !== "string" || !DATE.test(previous)) return null;
  if (!(previous < currentRelease)) return null;
  return { release: previous, href: "assets/downloads/malavi_" + previous + ".zip" };
}
