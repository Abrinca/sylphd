"""Several assemblies on the web page, end to end in headless Chromium against a real server.

The server has a tight rate limit; the page must keep to it (no 429 of its own making), wait out a
429 it does get, keep finished results on Cancel, continue with the rest, and export one row per
file. Skipped when node, playwright-core, Chromium or web/wasm is missing (see
test_web_about_browser.py), but a failure when the environment variable CI is set.
"""

from __future__ import annotations

import functools
import gzip
import http.server
import json
import os
import subprocess
import sys
import threading
import time
import urllib.request
from pathlib import Path

import pytest
from conftest import ECOLI_TWO_STAGE
from test_web_about_browser import CHROMIUM, MISSING, PLAYWRIGHT
from test_web_token_browser import _free_port

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / "web"
DATA = ROOT / "tests" / "data"
if not MISSING and not (WEB / "wasm" / "sylph_sketch.js").exists():
    MISSING = "web/wasm is not built (run rust/sylphd-wasm/build.sh web/wasm)"

pytestmark = pytest.mark.skipif(bool(MISSING) and not os.environ.get("CI"), reason=MISSING or "")

NODE = r"""
const fs = require('node:fs');
const pw = require('node:module').createRequire(process.env.PLAYWRIGHT_DIR + '/')('playwright-core');
(async () => {
  const { url, files } = JSON.parse(process.argv[1]);
  const browser = await pw.chromium.launch({ headless: true, executablePath: process.env.BROWSER_EXE });
  const page = await browser.newPage();
  const log = { errors: [], statuses: [] };
  page.on('pageerror', (e) => log.errors.push(String(e)));
  page.on('dialog', (d) => d.accept());
  page.on('response', (r) => { if (r.request().method() === 'POST') log.statuses.push(r.status()); });
  const rows = () => page.$$eval('table.batch tbody tr', (trs) => trs.map((tr) => [...tr.cells].map((c) => c.innerText.trim())));
  const title = () => page.textContent('.batch-title');
  const idle = () => page.waitForFunction(() => document.getElementById('cancel').hidden, null, { timeout: 60000 });
  const save = async (label) => {
    const [d] = await Promise.all([page.waitForEvent('download'), page.click(`.card[aria-label=Assemblies] button:has-text("${label}")`)]);
    return fs.readFileSync(await d.path(), 'utf8');
  };

  await page.goto(url + '#assembly');
  await page.waitForFunction(() => /online/i.test(document.querySelector('#status').className + document.querySelector('#status').textContent), null, { timeout: 15000 });

  // the whole mix, at the server's pace
  await page.setInputFiles('#file', files);
  log.button = await page.textContent('#submit');
  await page.click('#submit');
  await idle();
  log.rows = await rows();
  log.summary = await page.textContent('.card[aria-label=Assemblies] .detail');
  log.more = await page.textContent('.batch-more button');
  log.first = await title();
  await page.keyboard.press('ArrowRight');
  log.second = await title();
  log.secondCard = await page.textContent('section[aria-label="Query summary"]');
  await page.keyboard.press('ArrowLeft');
  log.back = await title();
  log.tsv = await save('Download TSV');
  log.json = JSON.parse(await save('Download JSON'));
  log.paced = log.statuses.splice(0);

  // a 429 is waited out; Cancel keeps what is finished; Continue runs the rest
  let posts = 0;
  const cors = { 'access-control-allow-origin': '*', 'access-control-expose-headers': 'Retry-After', 'retry-after': '1' };
  await page.route('**/assembly?*', async (route) => {
    if (route.request().method() !== 'POST') return route.continue();
    posts++;
    if (posts === 1) return route.fulfill({ status: 429, headers: cors, json: { error: 'rate limit exceeded' } });
    if (posts === 3) return; // hangs until cancelled
    return route.continue();
  });
  await page.setInputFiles('#file', [files[0], files[1], files[2]]);
  await page.click('#submit');
  await page.waitForFunction(() => /1 of 3 done/.test(document.querySelector('.card[aria-label=Assemblies] .detail').textContent), null, { timeout: 30000 });
  while (posts < 3) await page.waitForTimeout(50);
  await page.click('#cancel');
  await idle();
  log.cancelled = (await rows()).map((r) => r[2]);
  log.cancelledMore = await page.textContent('.batch-more button');
  await page.click('.batch-more button');
  await page.waitForFunction(() => /3 of 3 done/.test(document.querySelector('.card[aria-label=Assemblies] .detail').textContent), null, { timeout: 30000 });
  await idle();
  log.posts = posts;

  // one file behaves as before: no table (and no pacing, so let the limit's window pass)
  await page.waitForTimeout(1200);
  await page.setInputFiles('#file', files[0]);
  await page.waitForFunction(() => /k12/.test(document.getElementById('file-name').textContent) && !/Identify/.test(document.getElementById('submit').textContent));
  log.singleButton = await page.textContent('#submit');
  await page.click('#submit');
  await idle();
  log.single = await page.innerText('#results');
  log.singleTables = await page.$$eval('table.batch', (t) => t.length);
  if (process.env.SHOT) {
    await page.setInputFiles('#file', files); await page.click('#submit'); await idle();
    await page.setViewportSize({ width: 1280, height: 1100 }); await page.screenshot({ path: process.env.SHOT + '-wide.png' });
    await page.setViewportSize({ width: 390, height: 900 }); await page.screenshot({ path: process.env.SHOT + '-phone.png' });
  }
  await browser.close();
  console.log(JSON.stringify(log));
})().catch((e) => { console.error(e); process.exit(1); });
"""


@pytest.fixture(scope="module")
def log(tmp_path_factory) -> dict:
    if MISSING:
        pytest.fail(MISSING)
    directory = tmp_path_factory.mktemp("batch")
    genome = directory / "plasmid.fasta"
    genome.write_bytes(gzip.decompress((DATA / "clodf13.fna.gz").read_bytes()))
    broken = directory / "broken.fasta"
    broken.write_text("this is not a sequence file\n")
    files = [DATA / "k12.R1.fq.gz", DATA / "o157.sylsp", DATA / "k12.R2.fq.gz", genome, broken, DATA / "k12.R1.sylsp"]
    api_port, web_port = _free_port(), _free_port()
    server = subprocess.Popen(
        [sys.executable, "-m", "sylphd", "serve", "--db", str(ECOLI_TWO_STAGE), "--tcp", f"127.0.0.1:{api_port}",
         "--rate-limit", "2/s", "--cors-origin", "*", "--log-level", "warning"],
    )
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(WEB))
    web = http.server.ThreadingHTTPServer(("127.0.0.1", web_port), handler)
    threading.Thread(target=web.serve_forever, daemon=True).start()
    try:
        deadline = time.monotonic() + 120
        while True:
            try:
                urllib.request.urlopen(f"http://127.0.0.1:{api_port}/health", timeout=1).read()
                break
            except OSError:
                assert time.monotonic() < deadline, "server did not start"
                time.sleep(0.2)
        done = subprocess.run(
            ["node", "-e", NODE, json.dumps({
                "url": f"http://127.0.0.1:{web_port}/?api=http://127.0.0.1:{api_port}", "files": [str(f) for f in files]})],
            capture_output=True, text=True, timeout=180,
            env={**os.environ, "PLAYWRIGHT_DIR": str(PLAYWRIGHT), "BROWSER_EXE": str(CHROMIUM)},
        )
        assert done.returncode == 0, done.stderr
        return json.loads(done.stdout)
    finally:
        web.shutdown()
        server.terminate()
        server.wait(timeout=20)


def test_every_file_gets_a_row_at_the_servers_pace(log: dict) -> None:
    assert log["errors"] == []
    assert log["button"] == "Identify 6 assemblies"
    assert [row[1] for row in log["rows"]] == ["k12.R1.fq.gz", "o157.sylsp", "k12.R2.fq.gz", "plasmid.fasta", "broken.fasta", "k12.R1.sylsp"]
    results = [row[2] for row in log["rows"]]
    assert results[3] == "no hits"
    assert results[4].startswith("failed")
    assert log["summary"].startswith("5 of 6 done") and log["summary"].endswith("1 without hits · 1 failed")
    assert log["more"] == "Retry 1 failed"
    # one request per readable file, none refused by the limit of 2 per second
    assert log["paced"] == [200] * 5


def test_arrow_keys_step_through_the_finished_files(log: dict) -> None:
    assert log["first"] == log["back"] == "k12.R1.fq.gz (1 of 5)"
    assert log["second"] == "o157.sylsp (2 of 5)"
    assert "o157" in log["secondCard"]


def test_downloads_have_one_entry_per_file(log: dict) -> None:
    header, *lines = [line.split("\t") for line in log["tsv"].splitlines()]
    assert header[:8] == ["file", "status", "message", "records", "length", "gc", "assigned_taxon", "rank"]
    assert all(len(line) == len(header) for line in lines)
    assert [line[1] for line in lines] == ["ok", "ok", "ok", "no_hits", "failed", "ok"]
    assert lines[0][header.index("rank")] == "1" and lines[0][header.index("ani")] == log["rows"][0][3]
    assert [entry["status"] for entry in log["json"]] == [line[1] for line in lines]
    assert log["json"][0]["result"]["table"]["data"]
    assert log["json"][4]["result"] is None and log["json"][4]["message"]


def test_cancel_keeps_results_and_continue_runs_the_rest(log: dict) -> None:
    assert log["cancelled"][0] not in {"waiting", "failed"}
    assert log["cancelled"][1:] == ["waiting", "waiting"]
    assert log["cancelledMore"] == "Continue with the remaining 2"
    assert log["posts"] == 5  # 429 + its retry, the cancelled one, the remaining two


def test_a_single_file_has_no_table(log: dict) -> None:
    assert log["singleButton"] == "Find closest genomes"
    assert log["singleTables"] == 0
    assert "Closest genomes" in log["single"], log["single"]
