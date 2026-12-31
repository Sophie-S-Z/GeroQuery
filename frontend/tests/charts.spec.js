import { expect, test } from "@playwright/test";

/**
 * Chart text must fit inside its chart.
 *
 * Every chart draws its y axis as a column of study labels in a fixed left
 * gutter, so a label that outgrows the gutter is not wrapped or ellipsised by
 * the renderer — it is simply painted outside the SVG and clipped, and the
 * reader sees a study accession with its first characters missing.
 *
 * This had already happened before anyone changed a font: on the mouse gene
 * view a repeated study carries a "·2" disambiguator, and 96 labels were being
 * cut. Measuring is the only way to catch it, because at a glance a clipped
 * accession still looks like an accession.
 *
 * Both themes, because the charts are redrawn per theme and a margin is easy
 * to fix in one path and not the other.
 */

const ROUTES = [
  // The dense charts: forest plot, leave-one-out strip, tissue small-multiples.
  ["gene (human)", "/?view=gene&gene=CDKN1A&species=human"],
  // The worst case: repeated studies add a "·N" suffix to every label.
  ["gene (mouse)", "/?view=gene&gene=Trp53&species=mouse"],
  ["landscape", "/?view=landscape"],
  ["certainty (mouse)", "/?view=certainty&species=mouse"],
  ["cross-species", "/?view=crossspecies"],
  ["panel", "/?view=panel"],
  ["mortality", "/?view=mortality"],
  ["perturbation", "/?view=perturbation"],
];

/** Every chart label whose box escapes its own SVG, with how far it escaped. */
async function clippedText(page) {
  return page.evaluate(() => {
    const out = [];
    for (const svg of document.querySelectorAll("svg")) {
      const box = svg.getBoundingClientRect();
      if (!box.width) continue;
      for (const node of svg.querySelectorAll("text")) {
        const label = (node.textContent ?? "").trim();
        if (!label) continue;
        const rect = node.getBoundingClientRect();
        if (!rect.width) continue;
        const over = Math.max(box.left - rect.left, rect.right - box.right);
        // Half a pixel of slack: sub-pixel text metrics are not a defect.
        if (over > 0.5) out.push(`${label} (+${over.toFixed(1)}px)`);
      }
    }
    return out;
  });
}

for (const [name, route] of ROUTES) {
  for (const theme of ["light", "dark"]) {
    test(`no chart label is clipped — ${name}, ${theme}`, async ({ page }) => {
      if (theme === "dark") {
        await page.addInitScript(() => localStorage.setItem("geroquery-theme", "dark"));
      }
      await page.goto(route);
      await expect(page.locator(".chart svg, .facet svg").first()).toBeVisible({
        timeout: 30_000,
      });
      // Measure the real face. Until the bundled mono has loaded, Chromium
      // lays these labels out in a fallback whose metrics differ, which would
      // make this test report a clip that no reader ever sees.
      await page.evaluate(() => document.fonts.ready);
      // Charts draw in an effect after the data resolves; let the last one land.
      await page.waitForTimeout(900);
      expect(await clippedText(page)).toEqual([]);
    });
  }
}
