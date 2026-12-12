import { readFile, writeFile } from "node:fs/promises";
import { marked } from "marked";

const root = new URL("../", import.meta.url);
const pages = [["README.md", "index.html"], ["reproduction/README.md", "reproduction/index.html"]];

for (const [source, destination] of pages) {
  const home = destination === "index.html";
  const prefix = home ? "" : "../";
  const tokens = marked.lexer(await readFile(new URL(source, root), "utf8")).filter(t => t.type !== "space");
  const title = tokens.shift().text;
  let intro = "";
  if (home) {
    const lead = marked.parser([tokens.shift()]);
    const overview = marked.parser([tokens.shift()]);
    intro = `<header class="hero"><div><h1>${title}</h1>${lead}<a class="button" href="#installation">Install OmitSource</a></div><figure><a href="assets/overview.png" aria-label="Enlarge the OmitSource workflow">${overview}</a></figure></header>`;
  } else {
    intro = `<header class="subhead"><h1>${title}</h1></header>`;
  }
  let body = marked.parser(tokens).replace(/<h2>([^<]+)<\/h2>/g, (_, heading) => {
    const id = heading.toLowerCase().replace(/[^a-z0-9]+/g, "-");
    return `<h2 id="${id}">${heading}</h2>`;
  }).replace('href="reproduction/README.md"', 'href="reproduction/index.html"');
  const back = home ? "" : "../index.html";
  const html = `<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta name="description" content="OmitSource estimates microbial source proportions with incomplete reference panels. Software, examples and figure reproduction."><title>${home ? "OmitSource | Microbial source tracking" : title + " | OmitSource"}</title><link rel="stylesheet" href="${prefix}site/style.css"></head>
<body><a class="skip" href="#main">Skip to content</a><nav aria-label="Primary"><div class="nav-inner"><a class="brand" href="${prefix}index.html">OmitSource</a><div class="links"><a href="${back}#installation">Install</a><a href="${back}#run-the-example">Example</a><a href="${prefix}reproduction/index.html">Reproduction</a><a href="${prefix}README.md" id="repo-link">README</a></div></div></nav><main id="main">${intro}<article>${body}</article></main><script src="${prefix}site/repo-link.js"></script></body></html>\n`;
  await writeFile(new URL(destination, root), html);
}
