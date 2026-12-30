// Several assemblies in one go: each file is sketched and sent to POST /assembly on its own, one
// after the other, at the pace of the server's advertised rate limit. Shows a table with a row per
// file that fills in as results arrive, the ordinary result cards of the selected file, and
// downloads. Plain JS; the page (app.js) owns the input, the progress line and Cancel.
(() => {
  'use strict';

  const S = window.Sylphd;
  const { el, fmtInt, fmtBp, fmtPct, fmtBytes, isNum, has } = S;
  const MAX_TRIES = 5; // of one request, while the server is busy or unreachable
  const RETRY_STATUS = [429, 502, 503, 504];

  // items: { i, file, state, error?, result? (sendAssembly's), best? (the first hit), exported }
  // state: 'waiting' | 'sketching' | 'searching' | 'done' | 'failed'
  let st = null;
  const sent = []; // times of the recent requests (performance.now()), for the rate limit

  /* ------------------------------------------------------------- pacing */
  // { count, ms } of the server's limit, or null when there is none for this visitor.
  function rateLimit() {
    const limit = ((S.info() || {}).limits || {}).rate_limit;
    if (!limit || S.token.status === 'valid') return null;
    return { count: limit.count, ms: limit.window_seconds * 1000 };
  }

  function recent(limit) {
    while (sent.length && sent[0] <= performance.now() - limit.ms) sent.shift();
    return sent.length;
  }

  // Milliseconds that `n` more requests need at least because of the limit.
  const paced = (n, limit, used = 0) => (limit && n ? Math.floor((used + n - 1) / limit.count) * limit.ms : 0);
  const fmtLeft = (ms) => (ms < 60000 ? 'less than a minute' : ms < 5400000 ? `about ${Math.round(ms / 60000)} min` : `about ${(ms / 3600000).toFixed(1)} h`);

  function describe(n) {
    const limit = rateLimit();
    const ms = paced(n, limit);
    return `sketched in your browser and searched one after the other${ms >= 60000 ? `; at least ${fmtLeft(ms)} at this server's limit of ${fmtInt(limit.count)} requests per ${limit.ms === 60000 ? 'minute' : `${limit.ms / 1000} s`}` : ''}`;
  }

  function sleep(ms, signal) {
    return new Promise((resolve, reject) => {
      if (signal.aborted) { reject(S.abortError()); return; }
      const worker = new Worker('timer-worker.js');
      const onAbort = () => { worker.terminate(); reject(S.abortError()); };
      worker.onmessage = () => { worker.terminate(); signal.removeEventListener('abort', onAbort); resolve(); };
      signal.addEventListener('abort', onAbort, { once: true });
      worker.postMessage(ms);
    });
  }

  function wait(ms, why, step, signal) {
    const until = performance.now() + ms;
    step.text = () => `${why}, next request in ${Math.max(0, Math.ceil((until - performance.now()) / 1000))} s`;
    return sleep(ms, signal);
  }

  async function send(item, prepared, step, signal) {
    for (let tries = 1; ; tries++) {
      const limit = rateLimit();
      if (limit && recent(limit) >= limit.count) {
        // the margin covers a first request that took longer to arrive than this one will
        await wait(sent[0] + limit.ms - performance.now() + 500, 'Keeping to the server\'s rate limit', step, signal);
      }
      step.text = `Sending the sketch (${fmtBytes(prepared.body.size)}) and searching…`;
      setState(item, 'searching');
      sent.push(performance.now());
      try {
        return await S.sendAssembly(prepared, st.opts, signal);
      } catch (e) {
        const transient = e.network || RETRY_STATUS.includes(e.status);
        if (e.status === 401 || (transient && tries === MAX_TRIES)) e.stop = true;
        if (e.stop || !transient) throw e;
        const seconds = e.retry != null ? e.retry : e.status === 429 ? 60 : 5 * tries;
        await wait(seconds * 1000, e.network ? 'The server cannot be reached' : e.status === 429 ? 'Rate limit reached' : 'The server is busy', step, signal);
      }
    }
  }

  /* ---------------------------------------------------------------- run */
  const count = (...states) => st.items.filter((x) => states.includes(x.state)).length;

  // Runs every file without a result. With `files` a new batch replaces the last one.
  async function run({ files, opts, phase, signal, root, onStart }) {
    if (files) {
      st = { items: files.map((file, i) => ({ i, file, state: 'waiting' })), opts, selected: null, sortKey: 'i', sortDir: 'asc' };
      build(root);
      onStart();
    }
    const queue = st.items.filter((x) => x.state !== 'done');
    for (const item of queue) Object.assign(item, { state: 'waiting', error: null });
    st.running = true;
    st.stopped = null;
    const t0 = performance.now();
    try {
      for (const [n, item] of queue.entries()) {
        const step = { text: 'Preparing…' };
        phase.text = () => {
          const left = queue.length - n;
          const limit = rateLimit();
          const own = n ? ((performance.now() - t0) / n) * left : 0;
          const ms = limit ? Math.max(paced(left, limit, recent(limit)), queue.length > limit.count ? 0 : own) : own;
          return `File ${fmtInt(n + 1)} of ${fmtInt(queue.length)} · ${typeof step.text === 'function' ? step.text() : step.text}${ms ? ` · ${fmtLeft(ms)} left` : ''}`;
        };
        try {
          setState(item, 'sketching');
          const prepared = await S.prepareAssembly(item.file, item.file.name, step);
          item.result = await send(item, prepared, step, signal);
          const first = S.tableToRows(item.result.data.table)[0];
          item.best = first ? S.decorate(first) : null;
          setState(item, 'done');
          if (st.selected == null) select(item);
        } catch (e) {
          if (e.name === 'AbortError' || signal.aborted) {
            setState(item, 'waiting');
            st.stopped = 'Cancelled. Finished results are kept.';
            break;
          }
          if (e.stop) {
            setState(item, 'waiting');
            st.stopped = e.status === 401 ? 'The server asks for an access token: use the key button at the top of the page, then continue.'
              : `Stopped after ${MAX_TRIES} attempts: ${e.message}`;
            break;
          }
          item.error = e.message || String(e);
          setState(item, 'failed');
        }
      }
    } finally {
      st.running = false;
      render();
    }
  }

  function setState(item, state) {
    item.state = state;
    render();
  }

  // Closing the tab loses a running batch and results that were not downloaded.
  window.addEventListener('beforeunload', (ev) => {
    if (st && st.root.contains(st.card) && (st.running || st.items.some((x) => x.state === 'done' && !x.exported))) ev.preventDefault();
  });

  /* --------------------------------------------------------------- table */
  const threshold = (item) => (item.result.data.thresholds || {}).species || 95;
  const assigned = (item) => item.result && item.result.data.assignment;
  const query = (item) => (item.result && item.result.data.query) || {};

  // [sort order (what needs a look comes first), text, relation colour]
  function outcome(item) {
    if (item.state === 'failed') return [0, 'failed', 'class'];
    if (item.state !== 'done') return [item.state === 'waiting' ? 5 : 4, item.state === 'waiting' ? 'waiting' : `${item.state}…`, null];
    if (!item.best) return [1, 'no hits', 'none'];
    return assigned(item) ? [3, 'species match', 'species'] : [2, `below ${threshold(item)} %`, 'order'];
  }

  const taxonOf = (item) => (item.best ? (assigned(item) || {}).taxon || item.best._species : '');
  const genomeOf = (item) => (item.best ? item.best.accession || item.best.genome_id || S.genomeFileId(item.best) : '');
  const COLS = [
    { key: 'i', label: '#', hint: 'the order of the files', get: (x) => x.i, dir: 'asc' },
    { key: 'file', label: 'File', get: (x) => x.file.name, dir: 'asc' },
    { key: 'result', label: 'Result', hint: 'result (failed and unmatched files first)', get: (x) => outcome(x)[0], dir: 'asc' },
    { key: 'ani', label: 'ANI %', get: (x) => x.best && x.best.ani, dir: 'asc' },
    { key: 'taxon', label: 'Closest taxon', get: taxonOf, dir: 'asc' },
    { key: 'genome', label: 'Closest genome', get: genomeOf, dir: 'asc' },
    { key: 'length', label: 'Length', get: (x) => query(x).length, dir: 'desc' },
    { key: 'gc', label: 'GC', get: (x) => query(x).gc, dir: 'desc' },
  ];

  function row(item) {
    const [, text, colour] = outcome(item);
    const done = item.state === 'done';
    const dash = done ? '–' : '';
    const open = () => select(item, true);
    return el('tr', { class: item.i === st.selected ? 'top-row' : null, 'data-clickable': done, onclick: done ? open : null },
      S.cellTd('#', 'num rank', String(item.i + 1)),
      S.cellTd('File', 'batch-file', done
        ? el('button', { type: 'button', class: 'link-btn', 'data-i': item.i, 'aria-pressed': String(item.i === st.selected), text: item.file.name })
        : item.file.name),
      S.cellTd('Result', null, el('span', { class: colour ? `badge badge-rel rel-${colour}` : 'badge badge-plain', text }),
        item.error ? el('div', { class: 'sub', text: item.error }) : null),
      S.cellTd('ANI %', 'num', item.best ? item.best.ani.toFixed(2) : dash),
      S.cellTd('Closest taxon', null, taxonOf(item) ? el('i', { text: taxonOf(item) }) : dash),
      S.cellTd('Closest genome', null, genomeOf(item) ? el('span', { class: 'mono', text: genomeOf(item) }) : dash),
      S.cellTd('Length', 'num', isNum(query(item).length) ? fmtBp(query(item).length) : dash),
      S.cellTd('GC', 'num', isNum(query(item).gc) ? fmtPct(query(item).gc, 1) : dash));
  }

  function build(root) {
    const button = (text, onclick) => el('button', { type: 'button', class: 'btn', text, onclick });
    st.root = root;
    st.count = el('p', { class: 'detail', role: 'status' });
    st.note = el('p', { class: 'input-msg', hidden: true });
    st.more = button('', () => S.runBatch());
    st.export = S.exportButtons(downloadTsv, downloadJson);
    st.table = S.sortableTable({ cols: COLS, state: st, items: () => st.items, tiebreak: (x, y) => x.i - y.i, row, cls: 'hits batch', id: 'batch-sort', noun: 'files' });
    // the live region around the results would read out every change of the table
    st.card = el('section', { class: 'card', 'aria-label': 'Assemblies', 'aria-live': 'off' },
      el('div', { class: 'card-head' }, el('h2', { text: `Your assemblies (${fmtInt(st.items.length)})` }), st.export),
      st.count, st.note, el('div', { class: 'batch-more' }, st.more), ...st.table.nodes);
    st.prev = button('← Previous', () => go(-1));
    st.next = button('Next →', () => go(1));
    st.title = el('strong', { class: 'batch-title' });
    st.pager = el('nav', { class: 'batch-pager', 'aria-label': 'Results by file', hidden: true }, st.prev, st.title, st.next);
    st.detail = el('div', { class: 'results' });
    root.replaceChildren(st.card, st.pager, st.detail);
    render();
  }

  function render() {
    const focused = document.activeElement && st.card.contains(document.activeElement) ? document.activeElement.dataset.i : null;
    st.table.update();
    if (focused != null) {
      const again = st.card.querySelector(`button[data-i="${focused}"]`);
      if (again) again.focus({ preventScroll: true });
    }
    const failed = count('failed');
    const waiting = count('waiting');
    const done = st.items.filter((x) => x.state === 'done');
    const matched = done.filter(assigned).length;
    const nohit = done.filter((x) => !x.best).length;
    st.count.textContent = [`${fmtInt(done.length)} of ${fmtInt(st.items.length)} done`, `${fmtInt(matched)} with a species match`,
      nohit && `${fmtInt(nohit)} without hits`, failed && `${fmtInt(failed)} failed`].filter(Boolean).join(' · ');
    st.note.textContent = st.stopped || '';
    st.note.hidden = !st.stopped;
    st.more.hidden = st.running || !(failed + waiting);
    st.more.textContent = waiting ? `Continue with the remaining ${fmtInt(failed + waiting)}` : `Retry ${fmtInt(failed)} failed`;
    for (const b of st.export.children) b.disabled = !done.length;
    renderPager();
  }

  /* ----------------------------------------------- the selected result */
  // Finished files in the order of the table, so Previous/Next follow its sorting.
  const finished = () => st.table.sorted().filter((x) => x.state === 'done');

  function renderPager() {
    st.pager.hidden = st.selected == null;
    if (st.selected == null) return;
    const list = finished();
    const at = list.findIndex((x) => x.i === st.selected);
    st.prev.disabled = at <= 0;
    st.next.disabled = at === list.length - 1;
    st.title.textContent = `${st.items[st.selected].file.name} (${fmtInt(at + 1)} of ${fmtInt(list.length)})`;
  }

  function select(item, reveal) {
    st.selected = item.i;
    const { data, raw, local, clientMs } = item.result;
    S.renderResults(data, clientMs, local, raw, st.detail);
    render();
    if (reveal) st.pager.scrollIntoView({ block: 'nearest' });
  }

  function go(by) {
    const list = finished();
    const next = list[list.findIndex((x) => x.i === st.selected) + by];
    if (!next) return;
    select(next);
    const tr = st.card.querySelector('tr.top-row');
    const box = st.card.querySelector('.table-wrap');
    // scroll the table's own box only, so the page stays on the result
    if (tr && box) box.scrollTop = tr.offsetTop - box.clientHeight / 2;
  }

  document.addEventListener('keydown', (ev) => {
    if (ev.key !== 'ArrowLeft' && ev.key !== 'ArrowRight') return;
    if (ev.defaultPrevented || ev.altKey || ev.ctrlKey || ev.metaKey || ev.shiftKey) return;
    if (!st || st.selected == null || S.mode() !== 'assembly' || !st.root.contains(st.card)) return;
    if (document.querySelector('.pc-modal-backdrop') || ev.target.closest('input, textarea, select')) return;
    ev.preventDefault();
    go(ev.key === 'ArrowLeft' ? -1 : 1);
  });

  /* ----------------------------------------------------------- downloads */
  const clean = (v) => (has(v) ? String(v).replace(/[\t\r\n]+/g, ' ') : '');
  const status = (item) => (item.state === 'done' ? (item.best ? 'ok' : 'no_hits') : item.state === 'failed' ? 'failed' : 'not_run');

  // One row per file: what is known of the file, then its best hit as `sylphd assembly` prints it.
  async function downloadTsv() {
    const items = st.items.slice();
    const wasm = await window.SylphdSketch.loadWasm();
    const tables = items.map((x) => (x.result ? wasm.render_assembly_tsv(x.result.raw).split('\n') : null));
    const columns = tables.find(Boolean)[0].split('\t');
    const lines = [['file', 'status', 'message', 'records', 'length', 'gc', 'assigned_taxon', ...columns]];
    items.forEach((x, n) => {
      const q = query(x);
      const best = x.best ? tables[n][1].split('\t') : columns.map(() => '');
      lines.push([x.file.name, status(x), x.error, q.records, q.length, q.gc, (assigned(x) || {}).taxon].map(clean).concat(best));
    });
    S.download('sylphd_assemblies.tsv', `${lines.map((l) => l.join('\t')).join('\n')}\n`, 'text/tab-separated-values');
    markExported(items);
  }

  // Every file with its complete /assembly response (all hits).
  function downloadJson() {
    const items = st.items.slice();
    S.downloadJson('sylphd_assemblies.json', items.map((x) => ({
      file: x.file.name, status: status(x), message: x.error || null, result: x.result ? x.result.data : null,
    })));
    markExported(items);
  }

  const markExported = (items) => { for (const x of items) if (x.result) x.exported = true; };

  window.SylphdBatch = { run, describe };
})();
