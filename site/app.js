import { renderLab, renderMarkdown, esc } from "./render.js";

const REPO = "https://github.com/sarahletchford42/fiv-cure-research";
const STATUS = {
  setup: "Toolkit",
  prediction: "Prediction",
  negative: "Negative result",
  literature: "Literature",
  corrected: "Later corrected",
  correction: "Correction",
  stands: "Still stands",
  retraction: "Retraction",
  proposal: "Study design",
  note: "Note",
};
const TOPICS = [
  ["all", "All"],
  ["protease", "Protease"],
  ["rt", "Reverse transcriptase"],
  ["integrase", "Integrase"],
  ["restriction", "Restriction factor"],
  ["crispr", "CRISPR"],
  ["literature", "Literature"],
  ["proposal", "Study design"],
];

const main = document.querySelector("main");
const dialog = document.querySelector("#lightbox");
const lightboxImg = document.querySelector("#lightbox-img");
const lightboxCap = document.querySelector("#lightbox-cap");

let journal = null;
let loadToken = 0;
let lastPath = "";

function ext(href, label) {
  return `<a href="${esc(href)}" target="_blank" rel="noopener noreferrer">${esc(label)}</a>`;
}

function parseHash() {
  let raw = location.hash.replace(/^#/, "");
  if (!raw) return { path: "/", params: new URLSearchParams() };
  const q = raw.indexOf("?");
  let path = raw;
  let params = new URLSearchParams();
  if (q >= 0) {
    path = raw.slice(0, q);
    params = new URLSearchParams(raw.slice(q + 1));
  }
  if (!path.startsWith("/")) path = `/${path}`;
  if (path.length > 1 && path.endsWith("/")) path = path.slice(0, -1);
  return { path, params };
}

function bySort(a, b) {
  return a.sort < b.sort ? -1 : a.sort > b.sort ? 1 : 0;
}

function entryById(id) {
  return journal.entries.find((e) => e.id === id);
}

function setTitle(text) {
  document.title = text ? `${text} · FIV cure research` : "FIV cure research";
}

function markNav(path) {
  document.querySelectorAll("[data-nav]").forEach((a) => {
    const on = a.dataset.nav === path;
    if (on) a.setAttribute("aria-current", "page");
    else a.removeAttribute("aria-current");
  });
}

function statusPill(status) {
  return `<span class="status status-${esc(status)}">${esc(STATUS[status] || status)}</span>`;
}

function figureButton(fig) {
  return `<button type="button" class="figure">
    <img src="${esc(fig.src)}" alt="${esc(fig.alt)}" loading="lazy">
    <span class="cap">${esc(fig.caption)}</span>
  </button>`;
}

function renderHome(params) {
  const topic = params.get("topic") || "all";
  const entries = [...journal.entries].sort(bySort).reverse();
  const shown = topic === "all" ? entries : entries.filter((e) => e.topic === topic);
  const stands = journal.entries.filter((e) => e.status === "stands").sort(bySort);

  const filters = TOPICS.map(([id, label]) => {
    const pressed = id === topic ? "true" : "false";
    return `<button type="button" data-topic="${esc(id)}" aria-pressed="${pressed}">${esc(label)}</button>`;
  }).join("");

  const standCards = stands.map((e) => `<a class="stand" href="#/entry/${esc(e.id)}">
    ${statusPill(e.status)}
    <strong>${esc(e.title)}</strong>
    <span>${esc(e.dateLabel)}</span>
  </a>`).join("");

  const ordered = [...journal.entries].sort(bySort);
  const rail = ordered.map((e) => `
    <li>
      <a href="#/entry/${esc(e.id)}" data-status="${esc(e.status)}" title="${esc(e.shortDate)}. ${esc(e.title)}">
        <span class="sr">${esc(e.shortDate)}. ${esc(e.title)}</span>
      </a>
    </li>`).join("");
  const standLine = stands.map((e) => `${e.shortDate}. ${e.title}`).join(" · ");

  const rows = shown.length
    ? shown.map((e) => {
      const thumb = e.figures[0]
        ? `<img class="row-thumb" src="${esc(e.figures[0].src)}" alt="">`
        : `<span class="row-thumb row-thumb-empty" aria-hidden="true"></span>`;
      return `<a class="row" href="#/entry/${esc(e.id)}" data-status="${esc(e.status)}">
        <time datetime="${esc(e.sort.slice(0, 10))}">${esc(e.shortDate)}<span>2026</span></time>
        <span class="row-body">
          ${statusPill(e.status)}
          <span class="row-title">${esc(e.title)}</span>
          <span class="row-sum">${esc(e.summary)}</span>
        </span>
        ${thumb}
      </a>`;
    }).join("")
    : `<p class="callout">No entries in this group.</p>`;

  setTitle("");
  main.innerHTML = `
    <section class="hero hero-intro">
      <div>
        <p class="eyebrow">Dedicated to Rocky and Big Thumbs · 9 Nov – 8 Dec 2026</p>
        <h1>FIV cure research</h1>
        <p class="dek">For Rocky, who passed away from complications of FIV, and for Big Thumbs, who is healthy and living indoors.</p>
      </div>
    </section>
    <section class="progress" aria-labelledby="progress-title">
      <div class="section-head">
        <h2 id="progress-title">Progress</h2>
        <a href="#/corrections">${journal.corrections.length} corrections kept in the record</a>
      </div>
      <p class="progress-lead">Two simulations still stand. Any ranking of the four drugs was retracted. The cell measurement has not been run.</p>
      <ol class="stages">
        <li class="stage done">
          <span class="stage-kicker">1 · Record</span>
          <strong>${entries.length} entries</strong>
          <span class="stage-note">9 Nov through 8 Dec. One step a day. ${journal.corrections.length} corrections stay in the record.</span>
        </li>
        <li class="stage stands">
          <a href="#/entry/dec-03">
            <span class="stage-kicker">2 · Still standing</span>
            <strong>${stands.length} simulations</strong>
            <span class="stage-note">${esc(standLine)}</span>
          </a>
        </li>
        <li class="stage retracted">
          <a href="#/entry/dec-07">
            <span class="stage-kicker">3 · Retracted</span>
            <strong>No drug picked</strong>
            <span class="stage-note">7 Dec. Across 96 runs, the protein shape drove the order.</span>
          </a>
        </li>
        <li class="stage next">
          <a href="#/entry/dec-08">
            <span class="stage-kicker">4 · Not started</span>
            <strong>Cell measurement</strong>
            <span class="stage-note">8 Dec study design, about $48,600. No cell was infected.</span>
          </a>
        </li>
      </ol>
      <ol class="rail" style="--days:${ordered.length}" aria-label="Journal entries from 9 Nov to 8 Dec">${rail}</ol>
      <ul class="legend">
        <li><i class="swatch swatch-stands"></i> Still stands</li>
        <li><i class="swatch swatch-retract"></i> Retracted or negative</li>
        <li><i class="swatch swatch-corrected"></i> Later corrected</li>
        <li><i class="swatch swatch-proposal"></i> Study design</li>
        <li><i class="swatch swatch-other"></i> Other steps</li>
      </ul>
    </section>
    <section class="hero">
      <div>
        <p class="schedule">Dr. Rocky is a Grok agent with one job a day, the way a cron has one job a day. It reads this record and what is new, runs one model, and writes down only what that model can support. <a href="#/about">What would actually help a cat</a>.</p>
        <p class="warning">Everything here is a prediction, a model, or a study design. Nothing was measured in a cell or in a cat. This is not veterinary advice.</p>
        <div class="cat-row">
          <a href="#/about">
            <img class="pos-rocky" src="photos/rocky.jpg" alt="Rocky, a tabby cat asleep in a blanket.">
            <span><strong>Rocky</strong><span class="cat-note">Passed away from complications of FIV.</span></span>
          </a>
          <a href="#/about">
            <img class="pos-thumbs" src="photos/big-thumbs.jpg" alt="Big Thumbs, a white cat sitting in the sun.">
            <span><strong>Big Thumbs</strong><span class="cat-note">Healthy, and living indoors.</span></span>
          </a>
        </div>
      </div>
      <a class="hero-fig" href="#/entry/dec-03">
        <img src="renders/20261203_4PA1_release_activesite.png" alt="Active site of FIV integrase after the 3 Dec restraint-release test, with two magnesium ions.">
        <span class="cap">3 Dec. Released 4PA1 active site. This simulation result still stands.</span>
      </a>
    </section>
    <section class="stands">
      <div class="section-head">
        <h2>Still standing</h2>
        <a href="#/corrections">Read the four corrections</a>
      </div>
      <div class="stand-grid">${standCards}</div>
      <p class="stand-note">Drug preference among the integrase inhibitors was <a href="#/entry/dec-07">retracted on 7 Dec</a>. Receptor conformation was driving the order.</p>
    </section>
    <section id="record">
      <div class="section-head">
        <h2>The journal</h2>
      </div>
      <div class="filters" role="group" aria-label="Filter the journal">${filters}</div>
      <div class="rows">${rows}</div>
    </section>`;
}

function renderEntry(id) {
  const entry = entryById(id);
  if (!entry) {
    setTitle("Not in the journal");
    main.innerHTML = `<h1>Not in the journal</h1><p><a href="#/">Back to the journal</a></p>`;
    return;
  }
  const ordered = [...journal.entries].sort(bySort);
  const index = ordered.findIndex((e) => e.id === entry.id);
  const older = ordered[index - 1];
  const newer = ordered[index + 1];
  const structs = (entry.structures || []).map((s) => ext(s.href, `PDB ${s.id}`)).join("");
  const figs = entry.figures.length
    ? `<div class="figures">${entry.figures.map(figureButton).join("")}</div>`
    : "";
  const callout = entry.status === "corrected"
    ? `<p class="callout">A claim from this day was corrected later. <a href="#/corrections">Read the corrections</a>.</p>`
    : "";
  const extra = (entry.links || []).map((l) => ext(l.href, l.label)).join(" · ");
  const source = entry.writeup
    ? ext(`${REPO}/blob/main/${entry.writeup}`, "Source file")
    : "";
  const links = [source, extra].filter(Boolean).join(" · ");

  setTitle(entry.title);
  main.innerHTML = `
    <article class="entry">
      <p class="crumbs"><a href="#/">Journal</a> · ${esc(entry.dateLabel)}</p>
      ${statusPill(entry.status)}
      <h1>${esc(entry.title)}</h1>
      <p class="dek">${esc(entry.summary)}</p>
      ${structs ? `<p class="structs">${structs}</p>` : ""}
      ${callout}
      ${figs}
      <div class="writeup" id="writeup"><p class="loading">Opening the write-up…</p></div>
      ${links ? `<p class="source">${links}</p>` : ""}
      <nav class="prevnext" aria-label="Adjacent days">
        ${older ? `<a href="#/entry/${esc(older.id)}"><span>Earlier</span>${esc(older.shortDate)} · ${esc(older.title)}</a>` : "<span></span>"}
        ${newer ? `<a class="next" href="#/entry/${esc(newer.id)}"><span>Later</span>${esc(newer.shortDate)} · ${esc(newer.title)}</a>` : "<span></span>"}
      </nav>
    </article>`;
  loadWriteup(entry);
}

async function loadWriteup(entry) {
  const token = ++loadToken;
  const box = document.getElementById("writeup");
  if (!box) return;
  if (!entry.writeup) {
    box.innerHTML = `<p class="callout">No standalone write-up was saved for this day. The summary above is the whole public note.</p>`;
    return;
  }
  try {
    const res = await fetch(entry.writeup);
    if (!res.ok) throw new Error(String(res.status));
    const text = await res.text();
    if (token !== loadToken) return;
    const html = entry.writeupKind === "markdown" ? renderMarkdown(text) : renderLab(text);
    const live = document.getElementById("writeup");
    if (live) live.innerHTML = html;
  } catch (err) {
    if (token !== loadToken) return;
    const live = document.getElementById("writeup");
    if (live) {
      live.innerHTML = `<p class="callout">The write-up did not load. Serve this folder with a web server and open the site root, rather than the HTML file on its own.</p>`;
    }
  }
}

function renderCorrections() {
  setTitle("Corrections");
  const items = journal.corrections.map((c) => `
    <article class="correction">
      <p class="eyebrow">${esc(c.dateLabel)}</p>
      <h2>${esc(c.title)}</h2>
      <p><span class="label">What was wrong.</span> ${esc(c.wrong)}</p>
      <p><span class="label">Where it stands.</span> ${esc(c.outcome)}</p>
      <p><a href="#/entry/${esc(c.entry)}">Read that day</a></p>
    </article>`).join("");
  const stands = journal.entries.filter((e) => e.status === "stands").sort(bySort);
  const standList = stands.map((e) => `<li><a href="#/entry/${esc(e.id)}">${esc(e.dateLabel)}. ${esc(e.title)}</a></li>`).join("");
  main.innerHTML = `
    <article class="prose-page">
      <p class="crumbs"><a href="#/">Journal</a></p>
      <h1>Corrections and retractions</h1>
      <p class="dek">The honest record matters more than a tidy story. These are the places an earlier conclusion was wrong.</p>
      <div class="corrections">${items}</div>
      <h2>What survives</h2>
      <ul class="plain">${standList}</ul>
    </article>`;
}

function renderFigures() {
  setTitle("Figures");
  const entries = [...journal.entries].filter((e) => e.figures.length).sort(bySort).reverse();
  const groups = entries.map((e) => `
    <section class="fig-group">
      <h2><a href="#/entry/${esc(e.id)}">${esc(e.shortDate)}. ${esc(e.title)}</a></h2>
      <div class="figures">${e.figures.map(figureButton).join("")}</div>
    </section>`).join("");
  main.innerHTML = `
    <article class="prose-page wide">
      <p class="crumbs"><a href="#/">Journal</a></p>
      <h1>Figures</h1>
      <p class="dek">PyMOL renders and charts from the journal. A chart is a view of a prediction, not a measurement.</p>
      ${groups}
    </article>`;
}

function renderAbout() {
  setTitle("About");
  main.innerHTML = `
    <article class="prose-page">
      <p class="crumbs"><a href="#/">Journal</a></p>
      <h1>Dedicated to Rocky and Big Thumbs</h1>
      <p class="dek">This research is for Rocky, who passed away from complications of FIV, and for Big Thumbs, who is healthy and living as an indoor-only cat after retiring from life as a tomcat.</p>
      <div class="cats">
        <button type="button" class="figure">
          <img class="pos-rocky" src="photos/rocky.jpg" alt="Rocky, a gray tabby asleep under a blue blanket.">
          <span class="cap"><strong>Rocky</strong> passed away from complications of FIV. The journal is dedicated to him.</span>
        </button>
        <button type="button" class="figure">
          <img class="pos-thumbs" src="photos/big-thumbs.jpg" alt="Big Thumbs, a white cat sitting on a path in the sun.">
          <span class="cap"><strong>Big Thumbs</strong> is healthy. He lives indoors only, after retiring from life as a tomcat.</span>
        </button>
      </div>
      <h2>One step a day</h2>
      <p>Dr. Rocky is a Grok agent. The schedule is one research step each day, the same shape as a cron entry. The agent opens the journal, including the corrections. It takes in what is new: a paper, a structure, or a claim that no longer holds. It then runs one model with the toolkit in the repository. That step is a docking run, a structure comparison, a short simulation, or a pass through the literature. The write-up is the output of the job.</p>
      <p>The models run where that toolkit is installed. This website publishes the journal. The day’s job ends at a prediction. It does not choose a medicine, and it does not dose a cat. When a result contradicts an earlier day, the correction stays on the page.</p>
      <h2>What would materially help</h2>
      <p>Rocky has died. Big Thumbs is well. For a cat who is sick the way Rocky was, the help that matters is a measurement a veterinarian can use. For a cat who is well, as Big Thumbs is, the help that matters is already ordinary, and it works.</p>
      <h3>Keep a cat from the bite that transmits FIV</h3>
      <p>FIV almost always passes in a deep bite, when saliva from an infected cat is driven through the skin. Casual sharing of a bowl is not the usual route. Living indoors, and no longer living as a tomcat who fights, is the protection Big Thumbs has now. A veterinarian directs care for a cat who is already positive: keep that cat indoors, feed well, and treat other illness early. Nothing in this journal is that care. <a href="https://www.vet.cornell.edu/departments-centers-and-institutes/cornell-feline-health-center/health-information/feline-health-topics/ask-elizabeth-can-i-catch-fiv-my-cat" target="_blank" rel="noopener noreferrer">Cornell Feline Health Center on how FIV spreads</a>.</p>
      <h3>Measure the drugs the models could not rank</h3>
      <p>On <a href="#/entry/dec-07">7 Dec</a> the agent retracted any preference among dolutegravir, bictegravir, cabotegravir, and raltegravir. Across 96 runs, the shape of the protein, not the choice of drug, was driving the order. Another docking score will not tell a clinic which drug to try. The <a href="#/entry/dec-08">8 Dec</a> entry is a study design for the missing experiment: a dose-response of those four drugs in FIV-infected feline cells, about $48,600, written to fit an EveryCat grant under $50,000. No cell was infected for this project. An EC50 from that assay is the first number that could change what a lab tests next. The design names groups that already work with FIV, including Colorado State, Glasgow, and Davis.</p>
      <h3>Pay for the assay</h3>
      <p>The material spend is a cell measurement at a lab that already studies FIV, not a longer list of predicted scores. The funder named in the design is the <a href="https://everycat.org/" target="_blank" rel="noopener noreferrer">EveryCat Health Foundation</a>. The daily agent still has a job beside that: stop the assay from being built on a retracted ranking, and read the new papers before the design is treated as finished.</p>
      <h2>What a score is</h2>
      <p>A Vina score is an estimated binding energy from a docking program, in kcal/mol. A more negative number is a tighter predicted fit in that model. It is not a measured affinity, and a better score here has already failed to match known FIV biology.</p>
      <p>An RMSD, in ångströms, is how far a docked pose sits from a reference structure. On 9 Nov the toolkit recovered a TL-3 pose at 0.92 Å from the crystal, which was taken as a near-native check of the setup.</p>
      <h2>What is not claimed</h2>
      <p>No result on this site shows that a drug treats FIV. The two findings that still stand are simulations of the integrase active site. The 8 Dec entry is a study design with a budget. No cell was infected and no cat was dosed.</p>
      <p>This is not veterinary advice. No cat should receive a human antiretroviral, or any other drug, except on a veterinarian’s call.</p>
      <h2>The files</h2>
      <p>Each day links to the original write-up in <a href="${REPO}" target="_blank" rel="noopener noreferrer">the research repository</a>. Scripts, structures, and docking logs live there too. Downloaded PDB files can be fetched again from the RCSB.</p>
      <p>Support for feline health research goes to the <a href="https://everycat.org/" target="_blank" rel="noopener noreferrer">EveryCat Health Foundation</a>.</p>
    </article>`;
}

function renderRoute() {
  if (!journal) return;
  if (dialog.open) dialog.close();
  const { path, params } = parseHash();
  const navKey = path.startsWith("/entry") ? "/" : path;
  markNav(navKey);

  if (path === "/" || path === "") renderHome(params);
  else if (path.startsWith("/entry/")) renderEntry(decodeURIComponent(path.slice("/entry/".length)));
  else if (path === "/corrections") renderCorrections();
  else if (path === "/figures") renderFigures();
  else if (path === "/about") renderAbout();
  else {
    setTitle("Not found");
    main.innerHTML = `<h1>That page is not in the journal</h1><p><a href="#/">Back to the journal</a></p>`;
  }

  if (path !== lastPath) {
    window.scrollTo(0, 0);
    const heading = main.querySelector("h1");
    if (heading) {
      heading.tabIndex = -1;
      heading.focus({ preventScroll: true });
    }
    lastPath = path;
  }
}

function openLightbox(src, alt, caption) {
  lightboxImg.src = src;
  lightboxImg.alt = alt || "";
  lightboxCap.textContent = caption || "";
  dialog.showModal();
}

main.addEventListener("click", (event) => {
  const topicBtn = event.target.closest("[data-topic]");
  if (topicBtn) {
    const topic = topicBtn.dataset.topic;
    location.hash = topic === "all" ? "#/" : `#/?topic=${encodeURIComponent(topic)}`;
    return;
  }
  const fig = event.target.closest(".figure");
  if (!fig) return;
  const img = fig.querySelector("img");
  const cap = fig.querySelector(".cap");
  if (img) openLightbox(img.currentSrc || img.src, img.alt, cap ? cap.textContent : "");
});

dialog.addEventListener("click", (event) => {
  if (event.target === dialog || event.target.closest("[data-close]")) dialog.close();
});
dialog.addEventListener("close", () => {
  lightboxImg.removeAttribute("src");
});

document.querySelector(".top").addEventListener("click", (event) => {
  const link = event.target.closest("a[href^='#/']");
  if (!link) return;
  if (link.getAttribute("href") === location.hash) {
    event.preventDefault();
    renderRoute();
  }
});

window.addEventListener("hashchange", renderRoute);

async function boot() {
  try {
    const res = await fetch("site/journal.json");
    if (!res.ok) throw new Error(String(res.status));
    journal = await res.json();
    renderRoute();
  } catch (err) {
    main.innerHTML = `<h1>The journal did not load</h1>
      <p class="warning">Serve this folder with a local web server, then open the site root. Opening the HTML file directly will not load the write-ups.</p>`;
  }
}

boot();
