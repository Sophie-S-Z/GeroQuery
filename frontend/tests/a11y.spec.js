import { createRequire } from "node:module";

import { expect, test } from "@playwright/test";

const AXE = createRequire(import.meta.url).resolve("axe-core/axe.min.js");

/**
 * Every view, both themes, no WCAG violations.
 *
 * This suite was added after an audit found five distinct faults, none of them
 * visible by looking: body text at 3.3:1 where AA asks 4.5, links falling back
 * to the user agent's blue at 1.88:1 on the dark theme, tables that scrolled
 * sideways with no way to reach them from a keyboard, five views with no h1,
 * and a tablist that pointed at no tabpanel. Contrast and keyboard reach are
 * not things that can be eyeballed, so they are measured here instead.
 *
 * axe is run as a whole rather than rule by rule: a new view or a new
 * component should have to pass everything, not only what was broken once.
 */

const VIEWS = [
  ["overview", "/?view=overview"],
  ["gene", "/?view=gene&gene=CDKN1A&species=human"],
  ["gene list", "/?view=list&genes=FOXO3,CDKN2A,IGF1"],
  ["landscape", "/?view=landscape"],
  ["certainty", "/?view=certainty"],
  ["cross-species", "/?view=crossspecies"],
  ["panel", "/?view=panel"],
  ["mortality", "/?view=mortality"],
  ["perturbation", "/?view=perturbation"],
];

const TAGS = ["wcag2a", "wcag2aa", "wcag21a", "wcag21aa", "best-practice"];

for (const [name, route] of VIEWS) {
  for (const theme of ["light", "dark"]) {
    test(`no accessibility violations — ${name}, ${theme}`, async ({ page }) => {
      if (theme === "dark") {
        await page.addInitScript(() => localStorage.setItem("geroquery-theme", "dark"));
      }
      await page.goto(route);
      await expect(page.locator("main h1, main h2").first()).toBeVisible({ timeout: 30_000 });
      // Contrast is measured against what is actually painted, so wait for the
      // real face and for the charts to finish drawing.
      await page.evaluate(() => document.fonts.ready);
      await page.waitForTimeout(900);

      await page.addScriptTag({ path: AXE });
      const violations = await page.evaluate(async (tags) => {
        const result = await window.axe.run(document, {
          resultTypes: ["violations"],
          runOnly: { type: "tag", values: tags },
        });
        return result.violations.map((v) => ({
          id: v.id,
          impact: v.impact,
          nodes: v.nodes.slice(0, 4).map((n) => n.target.join(" ")),
        }));
      }, TAGS);

      expect(violations).toEqual([]);
    });
  }
}
