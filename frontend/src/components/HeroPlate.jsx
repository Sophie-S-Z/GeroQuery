import { useEffect, useRef } from "react";
import { css } from "../lib/theme.js";

/**
 * The certainty funnel, rendered as the surface the headline is printed on.
 *
 * Not decoration standing in for data. Dot density across the field is the
 * funnel itself: it starts at every gene the panel pooled, drops to the share
 * whose confidence interval excludes zero, and drops again to the share whose
 * *prediction* interval does. Those three ratios come from `meta.json`, the
 * same numbers the chart below the hero plots. Read it as the shape of the
 * argument, not as a scale to measure off — the chart is there to be read.
 *
 * A halftone because that is how a measured figure has been printed since the
 * first scientific plates: an ordered (Bayer) dither, so the falloff resolves
 * into a screen of discrete dots rather than a smooth gradient, which would
 * read as a product gradient and say nothing.
 *
 * It develops once, in dither order, the way a plate comes up in the tray, and
 * then stops: no loop, no rAF left running, nothing burning battery behind the
 * page. Under `prefers-reduced-motion` the finished field is drawn on the first
 * frame instead.
 */

// Ordered 4x4 Bayer thresholds, normalized. Also the order dots develop in.
const BAYER = [
  [0, 8, 2, 10],
  [12, 4, 14, 6],
  [3, 11, 1, 9],
  [15, 7, 13, 5],
].map((row) => row.map((v) => (v + 0.5) / 16));

const SPACING = 7; // px between dot centres
const DEVELOP_MS = 1100;

/** Density at horizontal position `u`, interpolating the three funnel ratios. */
function densityAt(u, stops) {
  const span = 1 / (stops.length - 1);
  const i = Math.min(stops.length - 2, Math.floor(u / span));
  const t = (u - i * span) / span;
  return stops[i] + (stops[i + 1] - stops[i]) * t;
}

export default function HeroPlate({ funnel }) {
  const ref = useRef(null);

  useEffect(() => {
    const canvas = ref.current;
    if (!canvas || !funnel?.n_with_pi) return undefined;

    // The funnel as ratios of the whole panel. Floored well above zero so the
    // right-hand edge still carries a visible screen: the honest point is that
    // the number collapses, not that it reaches nothing.
    const total = funnel.n_with_pi;
    const stops = [
      1,
      Math.max(0.1, funnel.n_ci_excludes_zero / total),
      Math.max(0.045, funnel.n_pi_excludes_zero / total),
    ];

    const ink = css().ink;
    const reduced = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
    const context = canvas.getContext("2d");
    let frame = 0;
    let start = 0;
    let cells = [];
    let width = 0;
    let height = 0;

    const layout = () => {
      const rect = canvas.getBoundingClientRect();
      if (!rect.width || !rect.height) return false;
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      width = rect.width;
      height = rect.height;
      canvas.width = Math.round(width * dpr);
      canvas.height = Math.round(height * dpr);
      context.setTransform(dpr, 0, 0, dpr, 0, 0);

      // Precompute every dot once; the animation only varies one scalar.
      cells = [];
      for (let y = 0; y + SPACING / 2 < height; y += SPACING) {
        for (let x = 0; x + SPACING / 2 < width; x += SPACING) {
          const threshold = BAYER[(y / SPACING) % 4][(x / SPACING) % 4];
          const weight = densityAt(x / width, stops) - threshold;
          if (weight > 0) cells.push({ x, y, threshold, r: Math.sqrt(weight) * (SPACING / 2) });
        }
      }
      return true;
    };

    const paint = (progress) => {
      context.clearRect(0, 0, width, height);
      context.fillStyle = ink;
      for (const cell of cells) {
        // Dots arrive in dither order, so the screen resolves rather than
        // wiping across. Each fades in over the last quarter of its own travel.
        const local = (progress - cell.threshold * 0.55) / 0.45;
        if (local <= 0) continue;
        const eased = local >= 1 ? 1 : 1 - (1 - local) ** 3;
        context.globalAlpha = 0.5 * eased;
        context.beginPath();
        context.arc(cell.x, cell.y, cell.r * eased, 0, Math.PI * 2);
        context.fill();
      }
      context.globalAlpha = 1;
    };

    const step = (now) => {
      if (!start) start = now;
      const t = Math.min(1, (now - start) / DEVELOP_MS);
      paint(t === 1 ? 1 : 1 - (1 - t) ** 4);
      if (t < 1) frame = requestAnimationFrame(step);
    };

    const render = () => {
      if (!layout()) return;
      if (reduced) {
        paint(1);
        return;
      }
      cancelAnimationFrame(frame);
      start = 0;
      frame = requestAnimationFrame(step);
    };

    render();

    // Re-lay-out on resize, but redraw finished rather than replaying the
    // develop: a reader dragging a window edge is not watching an animation.
    const observer = new ResizeObserver(() => {
      if (layout()) paint(1);
    });
    observer.observe(canvas);

    return () => {
      cancelAnimationFrame(frame);
      observer.disconnect();
    };
  }, [funnel]);

  return <canvas ref={ref} className="hero-plate" aria-hidden="true" />;
}
