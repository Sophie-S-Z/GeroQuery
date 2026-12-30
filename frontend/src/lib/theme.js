/**
 * Theme plumbing.
 *
 * Observable Plot draws into an SVG with resolved colour values, so it cannot
 * read CSS custom properties the way the rest of the page does. `css()` reads
 * the computed values off :root once per render, which keeps a single source of
 * truth in styles.css instead of a second palette hard-coded in JavaScript.
 */

import { useCallback, useEffect, useState } from "react";

const STORAGE_KEY = "geroquery-theme";

/** Resolved design tokens, for canvas/SVG contexts that cannot use var(). */
export function css() {
  const style = getComputedStyle(document.documentElement);
  const read = (name) => style.getPropertyValue(name).trim();
  return {
    ink: read("--ink"),
    inkSoft: read("--ink-soft"),
    inkFaint: read("--ink-faint"),
    paper: read("--paper"),
    paperRaised: read("--paper-raised"),
    rule: read("--rule"),
    up: read("--up"),
    down: read("--down"),
    // `null` is a reserved word, so the token is spelled with a trailing
    // underscore rather than quoted at every call site.
    null_: read("--null"),
    mono: read("--mono"),
    // Sequential single-hue ramp (light→dark), for an *ordered* magnitude like
    // the dysregulation quartiles on the survival curves — never for identity.
    seq: [read("--seq-1"), read("--seq-2"), read("--seq-3"), read("--seq-4")],
  };
}

/**
 * x = 0 is the protagonist: the whole claim of this tool is that an interval
 * can cross zero and mean "we cannot tell", so the zero line is a structural
 * element and is drawn heavier than any other rule on the page.
 *
 * It lives here because it had drifted. Four charts drew it in ink at 1.75;
 * six drew it in --rule at 1, which is lighter than their own grid, so the
 * reference the reader is meant to measure against receded behind the
 * scaffolding. One definition cannot drift.
 *
 * For a zero that is an axis floor rather than a no-change reference — the
 * bottom of a survival curve — use an ordinary light rule instead.
 */
export const zeroRule = (c) => ({ stroke: c.ink, strokeWidth: 1.75 });

/**
 * Light/dark with an explicit override that beats the system preference in
 * both directions.
 *
 * @returns {[("light"|"dark"|"system"), () => void, ("light"|"dark")]}
 */
export function useTheme() {
  const [choice, setChoice] = useState(
    () => localStorage.getItem(STORAGE_KEY) ?? "system",
  );
  const [systemDark, setSystemDark] = useState(
    () => window.matchMedia("(prefers-color-scheme: dark)").matches,
  );

  useEffect(() => {
    const media = window.matchMedia("(prefers-color-scheme: dark)");
    const onChange = (event) => setSystemDark(event.matches);
    media.addEventListener("change", onChange);
    return () => media.removeEventListener("change", onChange);
  }, []);

  const resolved = choice === "system" ? (systemDark ? "dark" : "light") : choice;

  useEffect(() => {
    if (choice === "system") {
      document.documentElement.removeAttribute("data-theme");
      localStorage.removeItem(STORAGE_KEY);
    } else {
      document.documentElement.setAttribute("data-theme", choice);
      localStorage.setItem(STORAGE_KEY, choice);
    }
  }, [choice]);

  const toggle = useCallback(() => {
    setChoice(resolved === "dark" ? "light" : "dark");
  }, [resolved]);

  return [choice, toggle, resolved];
}
