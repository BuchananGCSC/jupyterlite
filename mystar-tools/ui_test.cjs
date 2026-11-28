// Drives the app in Chromium at 1366x768 for all 19 masses.
// Writes: out/displayed.json (every number shown), out/text_<mass>.txt (all visible text),
//         screenshots for 1.2, 5, 12.5, 35, and out/print_4.pdf.
// Usage: NODE_PATH=<dir with playwright> node mystar-tools/ui_test.cjs http://localhost:8765/ <outdir>
const { chromium } = require("playwright");
const fs = require("fs");
const path = require("path");

const url = process.argv[2] || "http://localhost:8765/";
const out = process.argv[3] || "out";
fs.mkdirSync(out, { recursive: true });
const SHOTS = ["1.2", "5", "12.5", "35"];

(async () => {
  const browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width: 1366, height: 768 } });
  page.on("pageerror", (e) => { console.error("PAGE ERROR", e.message); process.exitCode = 1; });
  page.on("request", (r) => { if (!r.url().startsWith(url)) { console.error("EXTERNAL REQUEST", r.url()); process.exitCode = 1; } });
  await page.goto(url);
  const masses = await page.$$eval("#mass option", (o) => o.map((x) => x.value).filter(Boolean));
  const result = {};
  const issues = [];
  for (const m of masses) {
    await page.evaluate(() => localStorage.clear());
    await page.reload();
    await page.selectOption("#mass", m);
    // rule 1: no model values before the student types
    const pre = await page.$$eval(".model", (t) => t.map((x) => x.textContent));
    if (pre.some((t) => /\d/.test(t))) issues.push(`${m}: model value visible before reveal`);
    if (!(await page.isDisabled("#reveal"))) issues.push(`${m}: reveal enabled with empty inputs`);
    if (await page.$("#stagetable table")) issues.push(`${m}: stage table before prediction`);
    if ((await page.$$("#hr1 polyline")).length) issues.push(`${m}: track before reveal`);
    await page.fill("#in-L", "100");
    await page.fill("#in-T", "10000");
    if (!(await page.isDisabled("#reveal"))) issues.push(`${m}: reveal enabled with 2 of 3 inputs`);
    await page.fill("#in-life", "1e8");
    await page.click("#reveal");
    await page.check("#showtrack");
    if (!(await page.isDisabled("#showstages"))) issues.push(`${m}: stage table button enabled before zone guess`);
    await page.fill("#zoneguess", "my guess");
    await page.click("#showstages");
    const shown = await page.evaluate(() => {
      const cells = (id) => document.getElementById(id).childNodes[0].textContent;
      const rows = [...document.querySelectorAll("#stagetable tbody tr")].map((tr) =>
        [...tr.children].map((td) => td.childNodes[0].textContent));
      const pts = document.querySelector("#hr1 polyline.track").getAttribute("points").split(" ").length;
      const copies = [...document.querySelectorAll("button.copy")].map((b) => b.title);
      return { L: cells("m-L"), T: cells("m-T"), life: cells("m-life"), rows, trackPoints: pts, copies,
        msgs: document.querySelectorAll(".msg").length };
    });
    // visible text, excluding the SVG zone labels (allowed there)
    const text = await page.evaluate(() => {
      const clone = document.body.cloneNode(true);
      clone.querySelectorAll(".zonelabel, script").forEach((n) => n.remove());
      const titles = [...document.querySelectorAll("[title],[aria-label]")].map((e) => (e.title || "") + " " + (e.getAttribute("aria-label") || ""));
      return clone.innerText + "\n" + titles.join("\n");
    });
    fs.writeFileSync(path.join(out, `text_${m}.txt`), text);
    result[m] = shown;
    if (SHOTS.includes(m)) {
      await page.selectOption("#mass2", m === "35" ? "1.2" : "35");
      await page.screenshot({ path: path.join(out, `screen_${m}_top.png`) });
      await page.screenshot({ path: path.join(out, `screen_${m}_full.png`), fullPage: true });
      const sw = await page.evaluate(() => document.documentElement.scrollWidth);
      if (sw > 1366) issues.push(`${m}: horizontal scroll (${sw}px)`);
    }
    if (m === "4") {
      await page.emulateMedia({ media: "print" });
      await page.pdf({ path: path.join(out, "print_4.pdf"), format: "Letter", printBackground: false });
      await page.emulateMedia({ media: "screen" });
    }
  }
  // persistence check: refresh keeps inputs
  await page.reload();
  const kept = await page.inputValue("#in-L");
  if (kept !== "100") issues.push("refresh did not keep inputs");
  fs.writeFileSync(path.join(out, "displayed.json"), JSON.stringify(result, null, 1));
  console.log(masses.length, "masses driven");
  console.log(issues.length ? "ISSUES:\n" + issues.join("\n") : "UI checks passed");
  if (issues.length) process.exitCode = 1;
  await browser.close();
})();
