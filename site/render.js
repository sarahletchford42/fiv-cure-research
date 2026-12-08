/** Turn lab notes and markdown write-ups into HTML. Text is escaped first. */

function esc(s) {
  return String(s).replace(/[&<>"']/g, (c) => ({
    "&": "&amp;",
    "<": "&lt;",
    ">": "&gt;",
    '"': "&quot;",
    "'": "&#39;",
  }[c]));
}

function linkify(escaped) {
  return escaped.replace(/(^|[^"'>])(https?:\/\/[^\s<)"]+)/g, (match, pre, url) => {
    const clean = url.replace(/[.,;:)]+$/, "");
    const trail = url.slice(clean.length);
    return `${pre}<a href="${clean}">${clean}</a>${trail}`;
  });
}

function inlineLab(s) {
  const t = esc(s).replace(/\*([^*<\n]{1,80})\*/g, "<em>$1</em>");
  return linkify(t);
}

function inlineMd(s) {
  let t = esc(s);
  t = t.replace(/`([^`]+)`/g, "<code>$1</code>");
  t = t.replace(/\*\*([^*]+)\*\*/g, "<strong>$1</strong>");
  t = t.replace(/(^|[\s(])\*([^*\n]+)\*/g, "$1<em>$2</em>");
  t = t.replace(/\[([^\]]+)\]\((https?:\/\/[^)\s]+)\)/g, '<a href="$2">$1</a>');
  return linkify(t);
}

function isRule(line) {
  return /^[=\-]{8,}\s*$/.test(line || "");
}

function isNumberedHeading(t) {
  const match = /^(\d+)\.\s+(\S.*)$/.exec(t);
  if (!match || t.length > 160) return false;
  const rest = match[2];
  if (/\.\s+[A-Za-z]/.test(rest)) return false;
  const head = rest.replace(/\([^)]*\)/g, "").replace(/\(.*/, "");
  const letters = head.replace(/[^A-Za-z]/g, "");
  if (letters.length < 6) return false;
  const upper = (letters.match(/[A-Z]/g) || []).length;
  return upper / letters.length >= 0.8;
}

function isHeading(line) {
  if (/^\s/.test(line)) return false;
  const t = line.trim();
  if (t.length < 2 || t.length > 160) return false;
  if (/^https?:/.test(t)) return false;
  if (/^RESULT \d+\b/.test(t)) return true;
  if (/^Run [A-Z]\b/.test(t)) return true;
  if (isNumberedHeading(t)) return true;
  const letters = t.replace(/[^A-Za-z]/g, "");
  if (letters.length >= 3 && !/[a-z]/.test(t)) return true;
  if (/^[A-Z][A-Z0-9]+(?:[ /-][A-Z0-9]+)*\s*\([^)]*\)$/.test(t)) return true;
  return false;
}

function isDataBlock(rawLines) {
  const lines = rawLines.map((l) => l.trim()).filter(Boolean);
  if (!lines.length) return false;
  const aligned = lines.filter((l) => /\S\s{2,}\S/.test(l)).length;
  if (aligned >= 1 && aligned >= lines.length / 2) return true;
  const prose = lines.filter((l) => /[a-z]{3}/.test(l) && l.length > 70).length;
  return prose < lines.length / 2;
}

function gatherIndent(lines, start) {
  const chunk = [];
  let i = start;
  while (i < lines.length) {
    if (lines[i].trim() === "") {
      let j = i + 1;
      while (j < lines.length && lines[j].trim() === "") j += 1;
      if (j < lines.length && /^\s{2,}\S/.test(lines[j])) {
        chunk.push(lines[i]);
        i += 1;
        continue;
      }
      break;
    }
    if (/^\s{2,}\S/.test(lines[i])) {
      chunk.push(lines[i]);
      i += 1;
      continue;
    }
    break;
  }
  return { chunk, next: i };
}

function proseFromIndent(chunk) {
  const text = chunk.map((l) => l.trim()).join("\n");
  const parts = text.split(/\n\s*\n/).map((p) => p.replace(/\s*\n\s*/g, " ").trim()).filter(Boolean);
  return parts.map((p) => `<p>${inlineLab(p)}</p>`).join("");
}

function dataFromIndent(chunk) {
  const body = chunk.map((l) => l.replace(/^\s{2}/, "").replace(/\s+$/, "")).join("\n");
  return `<pre class="data">${esc(body)}</pre>`;
}

export function renderLab(text) {
  const lines = String(text).replace(/\r\n/g, "\n").split("\n");
  let i = 0;
  let html = "";

  if (isRule(lines[0])) {
    i = 1;
    const title = [];
    while (i < lines.length && !isRule(lines[i])) {
      if (lines[i].trim()) title.push(lines[i].trim());
      i += 1;
    }
    if (i < lines.length && isRule(lines[i])) i += 1;
    if (title.length) {
      html += `<header class="note-banner"><p>${inlineLab(title[0])}</p>`;
      for (const line of title.slice(1)) {
        if (line.startsWith("(")) html += `<p class="banner-note">${inlineLab(line)}</p>`;
        else html += `<h2>${inlineLab(line)}</h2>`;
      }
      html += "</header>";
    }
  }

  let para = [];
  const flush = () => {
    if (!para.length) return;
    const joined = para.join(" ").replace(/\s+/g, " ").trim();
    if (joined) html += `<p>${inlineLab(joined)}</p>`;
    para = [];
  };

  while (i < lines.length) {
    const line = lines[i];
    if (!line.trim() || isRule(line)) {
      flush();
      i += 1;
      continue;
    }
    if (isHeading(line)) {
      flush();
      html += `<h2>${inlineLab(line.trim())}</h2>`;
      i += 1;
      continue;
    }
    if (/^\s{2,}\S/.test(line)) {
      flush();
      const { chunk, next } = gatherIndent(lines, i);
      html += isDataBlock(chunk) ? dataFromIndent(chunk) : proseFromIndent(chunk);
      i = next;
      continue;
    }
    para.push(line.trim());
    i += 1;
  }
  flush();
  return html;
}

function renderTable(rows) {
  const split = (line) => line.trim().replace(/^\|/, "").replace(/\|$/, "").split("|").map((c) => c.trim());
  const head = split(rows[0]);
  const body = rows.slice(2).map(split);
  let html = "<table><thead><tr>";
  head.forEach((c) => { html += `<th>${inlineMd(c)}</th>`; });
  html += "</tr></thead><tbody>";
  body.forEach((cells) => {
    html += "<tr>";
    cells.forEach((c) => { html += `<td>${inlineMd(c)}</td>`; });
    html += "</tr>";
  });
  html += "</tbody></table>";
  return html;
}

export function renderMarkdown(text) {
  const lines = String(text).replace(/\r\n/g, "\n").split("\n");
  let html = "";
  let i = 0;

  while (i < lines.length) {
    const line = lines[i];
    if (!line.trim()) {
      i += 1;
      continue;
    }

    const heading = /^(#{1,4})\s+(.+)$/.exec(line);
    if (heading) {
      const level = Math.min(heading[1].length + 1, 4);
      html += `<h${level}>${inlineMd(heading[2])}</h${level}>`;
      i += 1;
      continue;
    }

    if (/^\|.+\|$/.test(line.trim()) && i + 1 < lines.length && /^\|?\s*:?-{3,}/.test(lines[i + 1])) {
      const rows = [line];
      i += 1;
      rows.push(lines[i]);
      i += 1;
      while (i < lines.length && /^\|.+\|$/.test(lines[i].trim())) {
        rows.push(lines[i]);
        i += 1;
      }
      html += renderTable(rows);
      continue;
    }

    if (/^[-*]\s+/.test(line)) {
      html += "<ul>";
      while (i < lines.length && (/^[-*]\s+/.test(lines[i]) || (/^\s+\S/.test(lines[i]) && !/^[-*]\s+/.test(lines[i])))) {
        if (/^[-*]\s+/.test(lines[i])) {
          let item = lines[i].replace(/^[-*]\s+/, "");
          i += 1;
          while (i < lines.length && /^\s+\S/.test(lines[i]) && !/^[-*]\s+/.test(lines[i]) && !/^#{1,4}\s/.test(lines[i])) {
            item += ` ${lines[i].trim()}`;
            i += 1;
          }
          html += `<li>${inlineMd(item)}</li>`;
        } else {
          i += 1;
        }
      }
      html += "</ul>";
      continue;
    }

    const para = [line.trim()];
    i += 1;
    while (
      i < lines.length
      && lines[i].trim()
      && !/^(#{1,4})\s+/.test(lines[i])
      && !/^[-*]\s+/.test(lines[i])
      && !/^\|.+\|$/.test(lines[i].trim())
    ) {
      para.push(lines[i].trim());
      i += 1;
    }
    html += `<p>${inlineMd(para.join(" "))}</p>`;
  }
  return html;
}

export { esc };
