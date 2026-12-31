import { useEffect, useState } from "react";
import ForestPlot from "./ForestPlot.jsx";
import LeaveOneOut from "./LeaveOneOut.jsx";
import TissueFacets from "./TissueFacets.jsx";
import {
  contrastsForSymbol,
  json,
  perturbationForGene,
  pooledForSymbol,
  searchGenes,
} from "../lib/db.js";
import { downloadCsv } from "../lib/export.js";
import {
  VERDICT_LABEL,
  VERDICT_SUB,
  fmtEffect,
  fmtInt,
  fmtInterval,
  fmtP,
} from "../lib/format.js";

// The sources pooled apart in the exporter (`PLATFORMS` in build_frontend_data).
const PLATFORMS = [
  ["microarray", "array"],
  ["RNA-seq", "rnaseq"],
];

const CONTRAST_COLUMNS = [
  "study_id",
  "source",
  "tissue",
  "age_range",
  "sex",
  "effect_size",
  "standard_error",
  "q_value",
  "loo_g",
];

/**
 * The same gene elsewhere. GeroQuery answers one question — does expression
 * change with age — so it points at the resources that answer the next ones
 * rather than restating them: structure, curation, tissue expression, the
 * gene record. GenAge is linked only for genes it actually lists, under the
 * name it lists them by.
 */
function outLinks(symbol, species, row, genageName) {
  const links = [];
  if (row?.uniprot) {
    links.push([
      "AlphaFold structure",
      `https://alphafold.ebi.ac.uk/entry/${row.uniprot}`,
      `Predicted 3D structure for UniProt ${row.uniprot} at AlphaFold DB`,
    ]);
  }
  if (genageName) {
    links.push([
      "GenAge",
      `https://genomics.senescence.info/genes/entry.php?hgnc=${encodeURIComponent(genageName)}`,
      "Curated human aging gene entry at Human Ageing Genomic Resources",
    ]);
  }
  if (species === "human") {
    links.push([
      "GTEx",
      `https://gtexportal.org/home/gene/${encodeURIComponent(symbol)}`,
      "Expression across human tissues at the GTEx Portal",
    ]);
  }
  const organism = species === "human" ? "Homo sapiens" : "Mus musculus";
  links.push([
    "NCBI Gene",
    `https://www.ncbi.nlm.nih.gov/gene/?term=${encodeURIComponent(`${symbol}[sym] AND ${organism}[orgn]`)}`,
    "Gene record at NCBI",
  ]);
  return links;
}

/** Debounce so a fast typist does not queue a query per keystroke. */
function useDebounced(value, delay = 160) {
  const [debounced, setDebounced] = useState(value);
  useEffect(() => {
    const timer = setTimeout(() => setDebounced(value), delay);
    return () => clearTimeout(timer);
  }, [value, delay]);
  return debounced;
}

function QueryRail({ symbol, onPick, nPooled }) {
  const [term, setTerm] = useState("");
  const [results, setResults] = useState([]);
  const [error, setError] = useState(null);
  const debounced = useDebounced(term);

  useEffect(() => {
    let live = true;
    if (debounced.length < 1) {
      setResults([]);
      return undefined;
    }
    searchGenes(debounced)
      .then((rows) => live && setResults(rows))
      .catch((e) => live && setError(e.message));
    return () => {
      live = false;
    };
  }, [debounced]);

  // Collapse the per-species rows into one entry per symbol: the readout shows
  // both species side by side, so listing a symbol twice would be a false
  // distinction in the picker.
  const bySymbol = [];
  const seen = new Set();
  for (const row of results) {
    if (seen.has(row.symbol)) continue;
    seen.add(row.symbol);
    bySymbol.push(row);
  }

  return (
    <div className="rail">
      <label htmlFor="gene-search" className="panel-title">
        Gene
      </label>
      <input
        id="gene-search"
        data-search
        className="search-field"
        value={term}
        placeholder="CDKN2A"
        autoComplete="off"
        spellCheck="false"
        onChange={(event) => setTerm(event.target.value)}
        onKeyDown={(event) => {
          if (event.key === "Enter" && bySymbol.length) onPick(bySymbol[0].symbol);
        }}
      />
      <p className="rail-hint">
        Symbol or alias.{" "}
        {nPooled ? `${fmtInt(nPooled)} gene estimates have three or more contrasts to pool. ` : ""}
        <span className="keyboard-only">
          Press <span className="kbd">/</span> to search from any view.
        </span>
      </p>
      {error ? <p className="error">{error}</p> : null}
      {bySymbol.length ? (
        <ul className="result-list">
          {bySymbol.map((row) => (
            <li key={row.symbol}>
              <button
                type="button"
                className="result"
                aria-current={row.symbol === symbol}
                onClick={() => onPick(row.symbol)}
              >
                <span>
                  <i className="dot" data-verdict={row.verdict} />
                  <span className="result-symbol">{row.symbol}</span>
                </span>
                <span className="result-effect">{fmtEffect(row.g)}</span>
              </button>
            </li>
          ))}
        </ul>
      ) : null}
    </div>
  );
}

/**
 * What is known about switching this gene off, from the CRISPRi screens.
 *
 * Deliberately separate from the verdict above: a knockdown in a cell line is a
 * different experiment from an age contrast in tissue, and the two cell lines
 * agree with each other only about half the time. The panel therefore reports
 * what was done and declines to draw a conclusion from one screen.
 */
function Knockdown({ geneId }) {
  const [row, setRow] = useState(undefined);

  useEffect(() => {
    let live = true;
    setRow(undefined);
    perturbationForGene(geneId)
      .then((found) => live && setRow(found))
      .catch(() => live && setRow(null));
    return () => {
      live = false;
    };
  }, [geneId]);

  if (!geneId || row === undefined) return null;

  const screens = [
    ["RPE1", "rpe1"],
    ["K562", "k562"],
  ];
  const everPerturbed = row && screens.some(([, tag]) => row[`${tag}_perturbed`]);

  return (
    <div className="panel">
      <h2 className="panel-title">Switching this gene off</h2>
      {!everPerturbed ? (
        <p className="note" style={{ maxWidth: "70ch" }}>
          This gene has not been switched off in either screen, so there is nothing to report.
          {row ? " It is measured as a readout gene, so it responds to other knockdowns." : ""}
        </p>
      ) : (
        <>
          <div className="table-scroll" tabIndex={0}>
            <table>
              <thead>
                <tr>
                  <th>Cell line</th>
                  <th className="num">Adjusted score</th>
                  <th>What was measured</th>
                </tr>
              </thead>
              <tbody>
                {screens.map(([name, tag]) => (
                  <tr key={tag}>
                    <td>{name}</td>
                    <td className="num">
                      {row[`${tag}_scored`] ? row[`${tag}_z`].toFixed(2) : "—"}
                    </td>
                    <td className={row[`${tag}_scored`] ? "" : "null"}>
                      {row[`${tag}_scored`]
                        ? row[`${tag}_z`] > 0
                          ? "the cell moved toward the aging signature"
                          : "the cell moved away from the aging signature"
                        : row[`${tag}_perturbed`]
                          ? "switched off, nothing measurable changed"
                          : "never switched off in this screen"}
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
          <p className="note" style={{ marginTop: "0.7rem", maxWidth: "70ch" }}>
            {row.replicates
              ? "Both screens rank this knockdown in their most extreme tenth and agree on the direction, which is the strongest this layer gets. It is a lead for an experiment, not evidence about aging."
              : row.direction === "discordant"
                ? "The two cell lines disagree about the direction, so neither reading is supported."
                : "Scores are relative to other knockdowns that disturbed the cell about as much. No single gene reaches significance in these screens, and the two cell lines agree on direction only about half the time, so one score on its own means little."}
          </p>
        </>
      )}
    </div>
  );
}

export default function GeneView({ symbol, species, onPick, onSpecies }) {
  const [pooled, setPooled] = useState(null);
  const [contrasts, setContrasts] = useState(null);
  const [loading, setLoading] = useState(true);
  const [error, setError] = useState(null);
  const [meta, setMeta] = useState(null);
  const [curated, setCurated] = useState(null);
  const [copied, setCopied] = useState(false);

  useEffect(() => {
    json("meta.json").then(setMeta).catch(() => {});
    json("curated.json").then(setCurated).catch(() => {});
  }, []);

  useEffect(() => {
    if (!copied) return undefined;
    const timer = setTimeout(() => setCopied(false), 1800);
    return () => clearTimeout(timer);
  }, [copied]);

  useEffect(() => {
    let live = true;
    setLoading(true);
    setError(null);
    Promise.all([pooledForSymbol(symbol), contrastsForSymbol(symbol, species)])
      .then(([p, c]) => {
        if (!live) return;
        setPooled(p);
        setContrasts(c);
      })
      .catch((e) => live && setError(e.message))
      .finally(() => live && setLoading(false));
    return () => {
      live = false;
    };
  }, [symbol, species]);

  const here = pooled?.find((row) => row.species === species) ?? null;
  const other = pooled?.filter((row) => row.species !== species) ?? [];
  const availableSpecies = pooled?.map((row) => row.species) ?? [];
  const name = here?.symbol ?? symbol;

  let genageName = null;
  if (species === "human" && curated?.available) {
    const renamedFrom = Object.keys(curated.renamed).find((old) => curated.renamed[old] === name);
    if (renamedFrom) genageName = renamedFrom;
    else if (curated.genes.some((g) => g.symbol === name)) genageName = name;
  }

  // The citation states the estimate exactly as shown and the data version it
  // came from, so a reader can recover the same number from the same release.
  const cite = () => {
    const text =
      `${name} (${species}): pooled g = ${fmtEffect(here.g, 3)}, 95% CI ` +
      `${fmtInterval(here.ci_low, here.ci_high)}, 95% prediction interval ` +
      `${fmtInterval(here.pi_low, here.pi_high)}, k = ${here.k} GEO Series ` +
      `(${here.n_contrasts} contrasts). GeroQuery, data version ` +
      `${meta?.data_version ?? "unknown"}. ${window.location.href} ` +
      `(accessed ${new Date().toISOString().slice(0, 10)}).`;
    navigator.clipboard?.writeText(text).then(() => setCopied(true), () => {});
  };

  const downloadContrasts = () =>
    downloadCsv(
      `geroquery-${name}-${species}-${meta?.data_version ?? "data"}.csv`,
      CONTRAST_COLUMNS,
      contrasts,
    );

  return (
    <div className="split">
      <QueryRail symbol={symbol} onPick={onPick} nPooled={meta?.n_pooled} />

      <div>
        {error ? <p className="error">{error}</p> : null}

        {loading ? (
          <div className="panel" aria-busy="true">
            <div className="skeleton" style={{ width: "40%", height: "2rem" }} />
            <div className="skeleton" style={{ width: "70%" }} />
            <div className="skeleton" style={{ width: "55%" }} />
          </div>
        ) : null}

        {!loading && !here && !contrasts?.length ? (
          <div className="state">
            <p className="state-title">Not measured</p>
            <p className="mono">
              {symbol} is not in this panel, or has fewer than three contrasts in {species}.
            </p>
            <p className="note" style={{ maxWidth: "42ch", margin: "0.8rem auto 0" }}>
              That is different from finding no effect.
              {meta ? ` The panel is ${fmtInt(meta.n_studies)} contrasts from ${fmtInt(meta.n_series)} GEO Series;` : ""}{" "}
              a gene absent from it was never measured here.
            </p>
          </div>
        ) : null}

        {!loading && (here || contrasts?.length) ? (
          <>
            {/* Keyed on the answer being shown, so the readout re-settles when
                the gene or the species changes rather than swapping silently. */}
            <div className="readout-head" key={`${symbol}:${species}`}>
              <div>
                <h1 className="gene-symbol">{symbol}</h1>
                <p className="gene-meta">
                  {species} · {contrasts?.length ?? 0} contrasts
                  {here ? ` · I² ${here.i2}% · ${here.n_tissues} tissues` : ""}
                </p>
              </div>
              {here ? (
                <p className="verdict" data-verdict={here.verdict}>
                  {VERDICT_LABEL[here.verdict]}
                  <span className="verdict-sub">{VERDICT_SUB[here.verdict]}</span>
                </p>
              ) : null}
            </div>

            <div className="gene-actions">
              {here ? (
                <button
                  type="button"
                  className="button-quiet"
                  onClick={cite}
                  aria-live="polite"
                  data-done={copied || undefined}
                >
                  {copied ? "Citation copied" : "Copy citation"}
                </button>
              ) : null}
              {contrasts?.length ? (
                <button type="button" className="button-quiet" onClick={downloadContrasts}>
                  Download contrasts (CSV)
                </button>
              ) : null}
              {outLinks(name, species, here, genageName).map(([label, href, title]) => (
                <a
                  key={label}
                  className="structure-link"
                  href={href}
                  target="_blank"
                  rel="noreferrer"
                  title={title}
                >
                  {label} ↗
                </a>
              ))}
            </div>

            {availableSpecies.length > 1 ? (
              <div className="species-switch">
                {availableSpecies.map((s) => (
                  <button key={s} type="button" aria-pressed={s === species} onClick={() => onSpecies(s)}>
                    {s}
                  </button>
                ))}
              </div>
            ) : null}

            {here ? (
              <>
                <p className="pooled-line">
                  g = {fmtEffect(here.g, 3)}{" "}
                  <span className="interval">{fmtInterval(here.ci_low, here.ci_high)}</span>{" "}
                  <span className="interval">
                    · k = {here.k} series ({here.n_contrasts} contrasts) · p ={" "}
                    {fmtP(here.p_value)}
                  </span>
                </p>
                {here.pi_low != null ? (
                  <p className="note" style={{ marginTop: "-0.4rem" }}>
                    Next study {fmtInterval(here.pi_low, here.pi_high)} — the 95% prediction
                    interval. The interval above is where the <em>mean</em> effect is; this is
                    where the effect of <em>one more study</em> would fall. Under this much
                    heterogeneity they are not close, and only the second answers &ldquo;what
                    would I see if I ran this myself?&rdquo;
                  </p>
                ) : null}
              </>
            ) : (
              <p className="note">
                Fewer than three contrasts in {species}, so no pooled estimate. The per-study
                effects below are shown without one — with one or two studies the between-study
                variance is not estimable and an interval would be a shape, not a summary.
              </p>
            )}

            {here?.k_array != null && here?.k_rnaseq != null ? (
              <div className="panel">
                <h2 className="panel-title">Arrays and RNA-seq, pooled apart</h2>
                <div className="table-scroll" tabIndex={0}>
                  <table>
                    <thead>
                      <tr>
                        <th>Platform</th>
                        <th className="num">g</th>
                        <th className="num">95% CI</th>
                        <th className="num" title="independent GEO Series pooled; contrasts from one Series share subjects">Series</th>
                        <th>Verdict</th>
                      </tr>
                    </thead>
                    <tbody>
                      {PLATFORMS.map(([name, tag]) => (
                        <tr key={tag}>
                          <td>{name}</td>
                          <td className="num">{fmtEffect(here[`g_${tag}`])}</td>
                          <td className="num">
                            {fmtInterval(here[`ci_low_${tag}`], here[`ci_high_${tag}`])}
                          </td>
                          <td className="num">{here[`k_${tag}`]}</td>
                          <td className={here[`verdict_${tag}`] === "no_evidence" ? "null" : ""}>
                            <i className="dot" data-verdict={here[`verdict_${tag}`]} />
                            {VERDICT_LABEL[here[`verdict_${tag}`]]}
                          </td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
                <p className="note" style={{ marginTop: "0.7rem" }}>
                  The same estimator on each platform&rsquo;s contrasts alone. They share no samples,
                  labs or measurement technology, so agreement is independent replication, and
                  disagreement is a reason to doubt the pooled answer above.
                </p>
              </div>
            ) : null}

            {species === "human" ? <Knockdown geneId={here?.gene_id} /> : null}

            <div className="panel">
              <h2 className="panel-title">Per-study evidence</h2>
              <div className="forest-row">
                <ForestPlot contrasts={contrasts ?? []} pooled={here} symbol={symbol} />
                {here ? (
                  <LeaveOneOut contrasts={contrasts ?? []} pooled={here} symbol={symbol} />
                ) : null}
              </div>
            </div>

            {here && here.n_tissues > 1 ? (
              <div className="panel">
                <h2 className="panel-title">By tissue</h2>
                <TissueFacets contrasts={contrasts ?? []} pooled={here} symbol={symbol} />
              </div>
            ) : null}

            {other.length ? (
              <div className="panel">
                <h2 className="panel-title">Other species</h2>
                <div className="table-scroll" tabIndex={0}>
                  <table>
                    <thead>
                      <tr>
                        <th>Species</th>
                        <th className="num">g</th>
                        <th className="num">95% CI</th>
                        <th className="num" title="independent GEO Series pooled; contrasts from one Series share subjects">Series</th>
                        <th>Verdict</th>
                      </tr>
                    </thead>
                    <tbody>
                      {other.map((row) => (
                        <tr key={row.species}>
                          <td>
                            <button
                              type="button"
                              className="link-button"
                              onClick={() => onSpecies(row.species)}
                            >
                              {row.species}
                            </button>
                          </td>
                          <td className="num">{fmtEffect(row.g)}</td>
                          <td className="num">{fmtInterval(row.ci_low, row.ci_high)}</td>
                          <td className="num">{row.k}</td>
                          <td className={row.verdict === "no_evidence" ? "null" : ""}>
                            <i className="dot" data-verdict={row.verdict} />
                            {VERDICT_LABEL[row.verdict]}
                          </td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
                <p className="note" style={{ marginTop: "0.7rem" }}>
                  Species are pooled separately. A cross-species comparison is a comparison of two
                  meta-analyses, not one meta-analysis over both.
                </p>
              </div>
            ) : null}

            <div className="panel">
              <h2 className="panel-title">Contrast table</h2>
              <div className="table-scroll" tabIndex={0}>
                <table>
                  <thead>
                    <tr>
                      <th>Study</th>
                      <th>Tissue</th>
                      <th>Age contrast</th>
                      <th>Sex</th>
                      <th className="num">g</th>
                      <th className="num">SE</th>
                      <th className="num">q</th>
                      {here ? (
                        <th className="num" title="pooled g with this contrast removed (leave-one-out)">
                          pooled w/o
                        </th>
                      ) : null}
                    </tr>
                  </thead>
                  <tbody>
                    {(contrasts ?? []).map((row) => (
                      <tr key={`${row.study_id}-${row.tissue}`}>
                        <td className="mono">{row.study_id.replace(/^GEO:/, "")}</td>
                        <td>{row.tissue ?? "—"}</td>
                        <td className="mono">{row.age_range ?? "—"}</td>
                        <td>{row.sex ?? "—"}</td>
                        <td className={`num ${row.effect_size > 0 ? "up" : "down"}`}>
                          {fmtEffect(row.effect_size, 3)}
                        </td>
                        <td className="num">{row.standard_error?.toFixed(3) ?? "—"}</td>
                        <td className="num">{fmtP(row.q_value)}</td>
                        {here ? (
                          <td className="num">
                            {row.loo_g != null ? fmtEffect(row.loo_g, 3) : "—"}
                          </td>
                        ) : null}
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </div>
          </>
        ) : null}
      </div>
    </div>
  );
}
