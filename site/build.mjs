import { readFile, writeFile } from "node:fs/promises";
import { marked } from "marked";

const root = new URL("../", import.meta.url);
const markdown = await readFile(new URL("README.md", root), "utf8");
const [heading, summary, figure, ...sections] = marked.lexer(markdown).filter(token => token.type !== "space");
const body = marked.parser(sections).replace(/<h2>([^<]+)<\/h2>/g, (_, text) => {
  const id = text.toLowerCase().replace(/[^a-z0-9]+/g, "-");
  return `<h2 id="${id}">${text}</h2>`;
});

const html = `<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
  <meta name="description" content="Estimate microbial source proportions with incomplete reference panels. Installation, example data and usage instructions for OmitSource.">
  <title>OmitSource | Microbial source tracking</title><link rel="stylesheet" href="site/style.css">
</head>
<body>
  <a class="skip" href="#main">Skip to content</a>
  <nav aria-label="Primary"><div class="nav-inner">
    <a class="brand" href="index.html">OmitSource</a>
    <div class="links"><a href="#installation">Install</a><a href="#run-the-example">Example</a><a href="#use-your-own-counts">Usage</a><a href="https://github.com/dyxstat/OmitSource">GitHub</a></div>
  </div></nav>
  <main id="main">
    <header class="hero"><div><h1>${heading.text}</h1>${marked.parser([summary])}<a class="button" href="#installation">Install OmitSource</a></div>
    <figure><a href="assets/overview.png" aria-label="Enlarge the OmitSource workflow">${marked.parser([figure])}</a></figure></header>
    <article>${body}</article>
  </main>
</body>
</html>\n`;
await writeFile(new URL("index.html", root), html);
