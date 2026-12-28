// Attune cruise results dashboard. Reads the per-cruise exports written by
// dashboard_export.m (samples.parquet, sizehist.parquet, meta.json) through the
// index cruises.json (dashboard_index.m). Page lives in <root>/dashboard/; export
// paths in the index are relative to <root>. Dec 2026.
import { parquetRead } from 'https://cdn.jsdelivr.net/npm/hyparquet@1.32.0/src/index.js'

const $ = id => document.getElementById(id)
const INDEX = new URL(new URLSearchParams(location.search).get('index') || 'cruises.json', location.href)
const ROOT = new URL('../', INDEX)
const RUNS = ['CHL', 'PE', 'pro', 'hbac']
const DEFAULT_GROUPS = ['c1', 'c2', 'c7']
const SAL_MIN = 20   // underway salinity below this is a TSG dropout and is left off the overlay

const S = { exports: [], cruise: null, uw: null, pr: null, groups: [], tab: 'underway', hist: {}, uwRange: null }

// ---------- data loading ----------
async function readParquet(url, columns) {
  const res = await fetch(url, { cache: 'no-cache' })
  if (!res.ok) throw new Error(`${res.status} ${url}`)
  const file = await res.arrayBuffer()
  const chunks = {}
  await parquetRead({ file, columns, onChunk: c => { (chunks[c.columnName] ||= []).push(c) } })
  const out = {}
  for (const [name, list] of Object.entries(chunks)) {
    list.sort((a, b) => a.rowStart - b.rowStart)
    const arr = []
    for (const c of list) for (const v of c.columnData) arr.push(norm(v))
    out[name] = arr
  }
  return out
}
function norm(v) {
  if (v instanceof Date) return v.getTime()
  if (typeof v === 'bigint') return Number(v)
  return v
}
function toRows(cols) {
  const names = Object.keys(cols), n = names.length ? cols[names[0]].length : 0
  const rows = new Array(n)
  for (let i = 0; i < n; i++) { const r = {}; for (const k of names) r[k] = cols[k][i]; rows[i] = r }
  return rows
}
async function loadExport(e) {
  const base = new URL(e.path.replace(/\/?$/, '/'), ROOT)
  const meta = await fetch(new URL('meta.json', base), { cache: 'no-cache' }).then(r => r.json())
  // exports made before the crypto renaming (Dec 2026) carry the old class names
  const rename = s => typeof s === 'string' ? s.replace(/^dim crypto/, 'low-PE crypto').replace(/^bright crypto/, 'high-PE crypto') : s
  for (const g of [].concat(meta.groups || [], meta.classes || [])) { g.label = rename(g.label); g.name = rename(g.name) }
  const rows = toRows(await readParquet(new URL('samples.parquet', base)))
  for (const r of rows) {
    r.t_mid = (r.t_start + r.t_stop) / 2
    if (r.date_sampled == null || Number.isNaN(r.date_sampled)) r.date_sampled = r.t_start
    r.lb = r.pro_lower_bound === 1 || (r.sample === 'underway' && r.pro_measured === 0)
  }
  rows.sort((a, b) => a.t_mid - b.t_mid)
  // review decisions are read live, so ones saved after the export count too
  const dec = await reviewDecisions(new URL('../review_decisions.csv', base))
  if (dec) for (const r of rows) r.review_status = dec.get(r.file) || ''
  return { meta, rows, base }
}
async function reviewDecisions(url) {
  try {
    const res = await fetch(url, { cache: 'no-cache' })
    if (res.status === 404) return new Map() // no decisions saved yet
    if (!res.ok) return null // keep the statuses in the export
    const recs = parseCsv((await res.text()).replace(/^﻿/, ''))
    const h = recs.shift() || [], fi = h.indexOf('file'), si = h.indexOf('status')
    if (fi < 0 || si < 0) return null
    const m = new Map()
    for (const rec of recs) if (rec[fi]) m.set(rec[fi], rec[si] || '') // later rows win
    return m
  } catch { return null }
}
function parseCsv(text) { // RFC 4180: quoted fields may hold commas, quotes ("") and newlines
  const out = []; let rec = [], f = '', q = false
  for (let i = 0; i < text.length; i++) {
    const c = text[i]
    if (q) { if (c === '"') { if (text[i + 1] === '"') { f += '"'; i++ } else q = false } else f += c }
    else if (c === '"') q = true
    else if (c === ',') { rec.push(f); f = '' }
    else if (c === '\n' || c === '\r') { if (c === '\r' && text[i + 1] === '\n') i++; rec.push(f); f = ''; if (rec.length > 1 || rec[0]) out.push(rec); rec = [] }
    else f += c
  }
  if (f || rec.length) { rec.push(f); out.push(rec) }
  return out
}
async function loadHist(which) {
  const key = S.cruise + '|' + which
  if (S.hist[key]) return S.hist[key]
  const d = which === 'underway' ? S.uw : S.pr
  setStatus('loading size distributions…')
  const c = await readParquet(new URL('sizehist.parquet', d.base))
  const byGroup = {}
  const nb = d.meta.bin_edges_log10_um3.length - 1
  for (let i = 0; i < c.id.length; i++) {
    const g = c.group[i]; const m = (byGroup[g] ||= new Map())
    let a = m.get(c.id[i]); if (!a) { a = new Float64Array(nb); m.set(c.id[i], a) }
    a[c.bin[i]] += c.count[i]
  }
  setStatus('')
  return (S.hist[key] = byGroup)
}

// ---------- values ----------
const measureLabel = () => ({ n: 'cells per ml', bv: 'µm³ per ml', pc: 'µg C per L' })[$('measure').value]
function value(r, gids) {
  const m = $('measure').value
  let s = 0
  for (const g of gids) { const v = r[`${m}_${g}`]; if (v == null || Number.isNaN(v)) return NaN; s += v }
  if (!(r.vol_ml > 0)) return NaN
  return m === 'pc' ? s / r.vol_ml / 1000 : s / r.vol_ml
}
function pooled(rows, gids) { // sum over files / summed volume
  const m = $('measure').value
  let s = 0, v = 0
  for (const r of rows) {
    let x = 0, ok = true
    for (const g of gids) { const y = r[`${m}_${g}`]; if (y == null || Number.isNaN(y)) ok = false; else x += y }
    if (ok && r.vol_ml > 0) { s += x; v += r.vol_ml }
  }
  if (!v) return NaN
  return m === 'pc' ? s / v / 1000 : s / v
}
const keep = r => !(($('dropExcluded').checked && r.review_status === 'exclude') ||
  ($('dropQC').checked && !r.review_status && defaultExcluded(r)) || (r.export_error && r.export_error !== ''))
// excluded by default unless reviewed (as AttuneTable Review_exclude): flow faults or a record break
// (default_exclude, exports from 24 Dec 2026); older exports: the old flow QC, underway files
function defaultExcluded(r) {
  if (r.default_exclude !== undefined && r.default_exclude !== null && !Number.isNaN(r.default_exclude)) return r.default_exclude === 1
  return r.sample === 'underway' && r.qc_flag === 0
}
const hasPro = s => s.gids.some(g => g === 'c7' || g.startsWith('c7_'))
const groupById = id => S.groups.find(g => g.id === id)

function series() {
  const ticked = [...document.querySelectorAll('#groups input:checked')].map(i => i.value)
  if (!ticked.length) return []
  if ($('sumGroups').checked && ticked.length > 1)
    return [{ id: ticked.join('+'), label: ticked.map(g => groupById(g).label).join(' + '), gids: ticked, colour: groupById(ticked[0]).colour }]
  return ticked.map(g => ({ id: g, label: groupById(g).label, gids: [g], colour: groupById(g).colour }))
}

// discrete samples: one entry per bottle (sample label + size fraction) with its runs
function bottles() {
  if (!S.pr) return []
  const m = new Map()
  for (const r of S.pr.rows) {
    if (!keep(r)) continue
    const k = r.sample_label + '|' + (r.sizefrac || '')
    let b = m.get(k)
    if (!b) m.set(k, b = { key: k, label: r.sample_label + (r.sizefrac ? ' ' + r.sizefrac : ''), cast: r.cast, niskin: r.niskin,
      depth: r.depth_m, lat: r.lat, lon: r.lon, date: r.date_sampled, station: r.station, runs: {} })
    const cur = b.runs[r.runtype]
    if (!cur || r.repeat > cur.repeat) b.runs[r.runtype] = r // last repeat
  }
  return [...m.values()].sort((a, b) => a.cast - b.cast || a.depth - b.depth)
}
// which run reports a group (as preserved_table): Syn-bearing PE else CHL; Euk-like CHL else PE;
// Pro pro run, else CHL (a lower bound when flagged); bacteria SYBR
function bestRun(b, gids) {
  const cls = gids.map(g => groupById(g)?.class ?? 0)
  const R = b.runs
  if (cls.some(c => c === 9)) return R.hbac
  if (cls.some(c => c === 7)) return R.pro || R.CHL
  if (cls.every(c => [2, 8, 11].includes(c))) return R.PE || R.CHL
  return R.CHL || R.PE
}
const runFor = (b, gids, choice) => choice === 'best' ? bestRun(b, gids) : b.runs[choice]

// ---------- plotting helpers ----------
function css(v) { return getComputedStyle(document.documentElement).getPropertyValue(v).trim() }
function baseLayout(extra = {}) {
  const ink = css('--ink'), grid = css('--grid')
  const ax = { gridcolor: grid, zerolinecolor: grid, linecolor: css('--line'), automargin: true }
  return Object.assign({ paper_bgcolor: 'rgba(0,0,0,0)', plot_bgcolor: 'rgba(0,0,0,0)', font: { color: ink, size: 12 },
    margin: { l: 60, r: 20, t: 30, b: 45 }, legend: { orientation: 'h', y: -0.18 }, hovermode: 'closest',
    xaxis: { ...ax, ...(extra.xaxis || {}) }, yaxis: { ...ax, ...(extra.yaxis || {}) } },
    Object.fromEntries(Object.entries(extra).filter(([k]) => k !== 'xaxis' && k !== 'yaxis')))
}
const cfg = { responsive: true, displaylogo: false }
function geoLayout(lat, lon) {
  const f = a => a.filter(Number.isFinite)
  const la = f(lat), lo = f(lon)
  const pad = 0.4
  const lr = la.length ? [Math.min(...la) - pad, Math.max(...la) + pad] : [38, 44]
  const or = lo.length ? [Math.min(...lo) - pad, Math.max(...lo) + pad] : [-72, -68]
  return { projection: { type: 'mercator' }, resolution: 50, lataxis: { range: lr }, lonaxis: { range: or },
    showland: true, landcolor: css('--grid'), showocean: true, oceancolor: css('--panel'), coastlinecolor: css('--muted'),
    showcountries: false, bgcolor: 'rgba(0,0,0,0)' }
}
const log10 = x => x > 0 ? Math.log10(x) : NaN
function runningMedian(y, w) {
  if (w <= 1) return y
  const h = Math.floor(w / 2), out = new Array(y.length)
  for (let i = 0; i < y.length; i++) {
    const a = y.slice(Math.max(0, i - h), i + h + 1).filter(Number.isFinite).sort((p, q) => p - q)
    out[i] = a.length ? a[Math.floor(a.length / 2)] : NaN
  }
  return out
}
const fmt = x => !Number.isFinite(x) ? '' : Math.abs(x) >= 1000 ? x.toExponential(2) : x.toPrecision(3)
const fmtDate = t => new Date(t).toISOString().slice(0, 16).replace('T', ' ')
// Plotly shows a JS Date in the browser's local time; hand it UTC strings instead
const utc = t => new Date(t).toISOString().replace('T', ' ').replace('Z', '')
const fromUtc = s => Date.parse(String(s).trim().replace(' ', 'T') + 'Z')
function empty(el, msg) { Plotly.react(el, [], baseLayout({ annotations: [{ text: msg, showarrow: false, xref: 'paper', yref: 'paper', x: .5, y: .5, font: { color: css('--muted') } }], xaxis: { visible: false }, yaxis: { visible: false } }), cfg) }

// ---------- underway ----------
function drawUnderway() {
  const el = $('uwSeries'), map = $('uwMap')
  if (!S.uw) { empty(el, 'no underway export for this cruise'); Plotly.purge(map); return }
  const rows = S.uw.rows.filter(keep), xs = $('uwX').value, w = +$('uwSmooth').value
  const xv = r => xs === 'time' ? utc(r.t_mid) : xs === 'lat' ? r.lat : r.lon
  const traces = []
  for (const s of series()) {
    const y = runningMedian(rows.map(r => value(r, s.gids)), w)
    const split = hasPro(s) && $('markLB').checked
    const parts = split ? [[false, 'circle'], [true, 'circle-open']] : [[null, 'circle']]
    for (const [lb, sym] of parts) {
      const idx = rows.map((r, i) => i).filter(i => lb === null || rows[i].lb === lb)
      if (!idx.length) continue
      traces.push({ type: 'scattergl', mode: xs === 'time' ? 'lines+markers' : 'markers', name: s.label + (lb ? ' (lower bound)' : ''),
        x: idx.map(i => xv(rows[i])), y: idx.map(i => y[i]), text: idx.map(i => rows[i].file),
        marker: { color: s.colour, size: 4, symbol: sym }, line: { color: s.colour, width: 1 },
        hovertemplate: '%{text}<br>%{y:.3s}<extra>' + s.label + '</extra>' })
    }
  }
  if (!traces.length) { empty(el, 'tick one or more groups'); return }
  // optional overlay of surface temperature or salinity on a right-hand axis
  const ov = $('uwOverlay').value, ovInfo = { temperature: ['temperature (°C)', '#c0392b'], salinity: ['salinity', '#2c7fb8'] }[ov]
  let y2 = null
  if (ovInfo) {
    // TSG salinity dropouts (e.g. 0.1 on AR104) would squash the axis; shelf water is far above 20
    const fin = rows.filter(r => Number.isFinite(r[ov]))
    const pts = ov === 'salinity' ? fin.filter(r => r[ov] >= SAL_MIN) : fin
    const nHid = fin.length - pts.length
    if (pts.length) {
      traces.push({ type: 'scattergl', mode: xs === 'time' ? 'lines' : 'markers', yaxis: 'y2',
        name: ovInfo[0] + (nHid ? ` (${nHid} below ${SAL_MIN} hidden)` : ''),
        x: pts.map(xv), y: pts.map(r => r[ov]), text: pts.map(r => r.file),
        line: { color: ovInfo[1], width: 1.5, dash: 'dot' }, marker: { color: ovInfo[1], size: 3 },
        hovertemplate: '%{y:.2f}<extra>' + ovInfo[0] + '</extra>' })
      y2 = { overlaying: 'y', side: 'right', showgrid: false, zeroline: false, automargin: true, linecolor: css('--line'), title: { text: ovInfo[0], font: { color: ovInfo[1] } }, tickfont: { color: ovInfo[1] } }
    }
  }
  const lay = baseLayout({ yaxis: { type: $('logy').checked ? 'log' : 'linear', title: { text: measureLabel() } },
    xaxis: { autorange: xs === 'lat' ? 'reversed' : true, title: { text: { time: 'time (UTC)', lat: 'latitude', lon: 'longitude' }[xs] } },
    title: { text: `${S.cruise} underway` + (ovInfo && !y2 ? ` (no ${ov} for this cruise)` : ''), font: { size: 13 } } })
  if (y2) { lay.yaxis2 = y2; lay.margin = { ...(lay.margin || {}), r: 70 } }
  Plotly.react(el, traces, lay, cfg)
  if (!el._bound) {
    el.on('plotly_relayout', ev => {
      if (ev['xaxis.range[0]'] !== undefined) S.uwRange = [ev['xaxis.range[0]'], ev['xaxis.range[1]']]
      else if (ev['xaxis.autorange']) S.uwRange = null
      else return
      drawUnderwayMap()
    })
    el.on('plotly_hover', ev => { S.hoverFile = ev.points[0].text })
    el.on('plotly_unhover', () => { S.hoverFile = null })
    // a tap or click shows the file's links in a line under the plot: a floating menu over
    // the plot would sit under the finger on a tablet and catch the next drag-to-zoom
    el.on('plotly_click', ev => { const p = ev.points && ev.points[0]; if (p && p.text) pickFile(p.text) })
    el.addEventListener('contextmenu', ev => {
      if (!S.hoverFile) return
      ev.preventDefault()
      reviewMenu(S.hoverFile, ev.clientX, ev.clientY)
    })
    el._bound = true
  }
  drawUnderwayMap()
}

// ---------- tap, click or right-click a point: links to a file's class review frame ----------
const nasDrive = () => ($('nasDrive').value.trim().toUpperCase().match(/^[A-Z]$/) || ['Z'])[0]
const reviewChecked = {} // folder -> Promise<boolean>: does the cruise have a review page?
// it: { file, sample ('underway' default or 'preserved'), runtype (preserved SYBR runs, 'hbac',
// have their own page in review\hbac), role (label shown before the file name, optional) }
function reviewTarget(it) {
  if (typeof it === 'string') it = { file: it }
  const sample = it.sample || 'underway'
  const e = S.exports.find(e => e.cruise === S.cruise && e.sample === sample)
  if (!e) return null
  const rel = `${e.folder}/${sample === 'preserved' ? 'preserved/' : ''}bead_calibrated/review/${sample === 'preserved' && it.runtype === 'hbac' ? 'hbac/' : ''}index.html`
  const hash = '#f=' + encodeURIComponent(it.file)
  reviewChecked[rel] ??= fetch(new URL(rel, ROOT), { method: 'HEAD', cache: 'no-cache' }).then(r => r.ok, () => false)
  return { httpUrl: new URL(rel, ROOT).href + hash, fileUrl: `file:///${nasDrive()}:/Attune/cruise_data/${rel}${hash}`, ok: reviewChecked[rel] }
}
async function copyLink(url, msg, done) {
  msg.hidden = false
  try { await navigator.clipboard.writeText(url); msg.textContent = 'copied: paste into the address bar'; if (done) setTimeout(done, 1500) }
  catch { msg.textContent = url; msg.style.userSelect = 'all' } // no clipboard access: show it to copy by hand
}
const one = (n, label) => n === 1 ? label.replace(/\b(runs|files)\b/, w => w.slice(0, -1)) : label // "1 other run"
// the links line under a plot: one or more files (a comparison point has a file per axis)
function pickFiles(barId, items) {
  const bar = $(barId), its = items.map(it => typeof it === 'string' ? { file: it } : it).filter(it => it.file)
  if (!its.length) return
  bar.innerHTML = ''
  const msg = document.createElement('span'); msg.className = 'msg'; msg.hidden = true
  its.forEach((it, i) => {
    const t = reviewTarget(it); if (!t) return
    const row = document.createElement('span'); row.className = 'pickrow'
    row.innerHTML = `<span class="muted">${it.role || (i ? '' : 'selected')}</span> <a target="_blank" rel="noopener"></a> <button>Copy ${nasDrive()}: link</button>`
    const a = row.querySelector('a'); a.textContent = it.file; a.href = t.httpUrl; a.title = 'open this file in the class review page'
    row.querySelector('button').onclick = () => copyLink(t.fileUrl, msg)
    t.ok.then(ok => { if (!ok) { a.removeAttribute('href'); a.classList.add('off'); a.title = 'no review page for this cruise' } })
    if (!it.extra) bar.appendChild(row)
    else {
      let det = bar.querySelector('details')
      if (!det) { det = document.createElement('details'); det.innerHTML = '<summary></summary>'; bar.appendChild(det) }
      det.appendChild(row)
      const n = det.querySelectorAll('.pickrow').length
      det.querySelector('summary').textContent = `${n} ${one(n, typeof it.extra === 'string' ? it.extra : 'more files')}`
    }
  })
  const clear = document.createElement('button'); clear.title = 'clear'; clear.textContent = '✕'; clear.onclick = () => { bar.hidden = true }
  bar.append(clear, msg)
  bar.hidden = false
}
const pickFile = file => pickFiles('uwPick', [{ file, sample: 'underway' }])
function reviewMenu(items, x, y) { // right-click
  closeMenu()
  const all = [].concat(items).map(it => typeof it === 'string' ? { file: it } : it).filter(it => it.file && reviewTarget(it))
  const its = all.filter(it => !it.extra), nmore = all.length - its.length, moreLabel = (all.find(it => typeof it.extra === 'string') || {}).extra || 'more files'
  if (!its.length) return
  const m = document.createElement('div')
  m.id = 'ctxmenu'
  const msg = document.createElement('div'); msg.className = 'msg'; msg.hidden = true
  its.forEach((it, i) => {
    const t = reviewTarget(it), g = document.createElement('div')
    if (i) g.className = 'sep'
    g.innerHTML = '<a class="hd" target="_blank" rel="noopener"></a><a class="item" data-a="open" target="_blank" rel="noopener">Open class view</a>' +
      '<button class="item" data-a="copy">Copy ' + nasDrive() + ': link</button>'
    const hd = g.querySelector('.hd'), open = g.querySelector('[data-a=open]')
    hd.textContent = (it.role ? it.role + ': ' : '') + it.file
    hd.href = open.href = t.httpUrl
    hd.title = 'open this file in the class review page'
    for (const a of [hd, open]) a.addEventListener('click', () => setTimeout(closeMenu, 0))
    t.ok.then(ok => {
      if (ok) return
      for (const a of [hd, open]) { a.removeAttribute('href'); a.classList.add('off') }
      open.textContent = 'no review page for this cruise'
    })
    g.querySelector('[data-a=copy]').onclick = () => copyLink(t.fileUrl, msg, closeMenu)
    m.appendChild(g)
  })
  if (nmore) { const n = document.createElement('div'); n.className = 'msg sep'; n.textContent = `${nmore} ${one(nmore, moreLabel)}: tap or click the point to list them`; m.appendChild(n) }
  m.appendChild(msg)
  document.body.appendChild(m)
  const r = m.getBoundingClientRect()
  m.style.left = Math.max(4, Math.min(x, innerWidth - r.width - 4)) + 'px'
  m.style.top = Math.max(4, Math.min(y, innerHeight - r.height - 4)) + 'px'
}
function closeMenu() { const m = $('ctxmenu'); if (m) m.remove() }
document.addEventListener('pointerdown', ev => { if (!ev.target.closest('#ctxmenu')) closeMenu() })
document.addEventListener('keydown', ev => { if (ev.key === 'Escape') closeMenu() })
addEventListener('scroll', closeMenu, true)
function drawUnderwayMap() {
  const map = $('uwMap'), s = series()[0]
  if (!S.uw || !s) { Plotly.purge(map); return }
  let rows = S.uw.rows.filter(keep).filter(r => Number.isFinite(r.lat))
  const all = rows
  if (S.uwRange) {
    const xs = $('uwX').value
    const a = xs === 'time' ? fromUtc(S.uwRange[0]) : +S.uwRange[0], b = xs === 'time' ? fromUtc(S.uwRange[1]) : +S.uwRange[1]
    const lo = Math.min(a, b), hi = Math.max(a, b) // a reversed (latitude) axis zooms high to low
    const xv = r => xs === 'time' ? r.t_mid : xs === 'lat' ? r.lat : r.lon
    rows = rows.filter(r => xv(r) >= lo && xv(r) <= hi)
  }
  const z = rows.map(r => value(r, s.gids)), logc = $('logy').checked
  const traces = [
    { type: 'scattergeo', mode: 'lines', lat: all.map(r => r.lat), lon: all.map(r => r.lon), line: { color: css('--line'), width: 1 }, hoverinfo: 'skip', showlegend: false },
    { type: 'scattergeo', mode: 'markers', lat: rows.map(r => r.lat), lon: rows.map(r => r.lon),
      text: rows.map((r, i) => `${fmtDate(r.t_mid)}<br>${fmt(z[i])} ${measureLabel()}`),
      marker: { size: 6, color: z.map(v => logc ? log10(v) : v), colorscale: 'Viridis', showscale: true,
        colorbar: { title: { text: (logc ? 'log10 ' : '') + s.label, side: 'right' }, thickness: 12 } },
      hovertemplate: '%{text}<extra></extra>', showlegend: false }]
  Plotly.react(map, traces, baseLayout({ geo: geoLayout(all.map(r => r.lat), all.map(r => r.lon)), margin: { l: 0, r: 0, t: 30, b: 0 },
    title: { text: `map: ${s.label}` + (S.uwRange ? ' (zoomed stretch)' : ''), font: { size: 13 } } }), cfg)
}

// ---------- discrete ----------
function drawDiscrete() {
  const sec = $('dSection'), map = $('dMap'), prof = $('dProfiles')
  const B = bottles()
  if (!B.length) { empty(sec, 'no preserved export for this cruise'); Plotly.purge(map); Plotly.purge(prof); return }
  const ser = series(); fillColorGroup(ser)
  const s = ser.find(x => x.id === $('dColorGroup').value) || ser[0]
  if (!s) { empty(sec, 'tick one or more groups'); return }
  const choice = $('dRun').value, xs = $('dX').value, logc = $('logy').checked
  const pts = B.map(b => { const r = runFor(b, s.gids, choice); return { b, r, v: r ? value(r, s.gids) : NaN } }).filter(p => p.r)
  const xv = p => xs === 'time' ? utc(p.b.date) : xs === 'lat' ? p.b.lat : xs === 'lon' ? p.b.lon : p.b.cast
  const lbs = p => hasPro(s) && p.r.lb && $('markLB').checked
  // review links of a point: the run plotted, then the bottle's other runs (folded)
  const links = p => [revItem(p.r, p.b.label + ' ' + p.r.runtype, 'preserved'),
    ...Object.values(p.b.runs).filter(r => r !== p.r).map(r => ({ ...revItem(r, p.b.label + ' ' + r.runtype, 'preserved'), extra: 'other runs of this bottle' }))]
  $('dPick').hidden = true
  Plotly.react(sec, [{ type: 'scatter', mode: 'markers', x: pts.map(xv), y: pts.map(p => p.b.depth),
    text: pts.map(p => `${p.b.label} ${fmt(p.b.depth)} m<br>${p.r.runtype}: ${fmt(p.v)} ${measureLabel()}${lbs(p) ? ' (lower bound)' : ''}`),
    marker: { size: 10, symbol: pts.map(p => lbs(p) ? 'circle-open' : 'circle'), color: pts.map(p => logc ? log10(p.v) : p.v), colorscale: 'Viridis', showscale: true,
      line: { width: 0.5, color: css('--line') }, colorbar: { title: { text: (logc ? 'log10 ' : '') + measureLabel(), side: 'right' }, thickness: 12 } },
    customdata: pts.map((p, i) => i), hovertemplate: '%{text}<extra></extra>' }],
    baseLayout({ title: { text: `${s.label}: section (${choice === 'best' ? 'run per group' : choice + ' runs'})`, font: { size: 13 } },
      yaxis: { autorange: 'reversed', title: { text: 'depth (m)' } }, xaxis: { autorange: xs === 'lat' ? 'reversed' : true, title: { text: { time: 'time sampled', lat: 'latitude', lon: 'longitude', cast: 'cast' }[xs] } } }), cfg)
  S.discLinks = { sec: [pts.map(links)] }
  bindLinks(sec, 'dPick', () => S.discLinks.sec)
  // stations
  const casts = [...new Map(B.map(b => [b.cast, b])).values()].filter(b => Number.isFinite(b.lat))
  Plotly.react(map, [{ type: 'scattergeo', mode: 'markers+text', lat: casts.map(b => b.lat), lon: casts.map(b => b.lon),
    text: casts.map(b => 'C' + b.cast), textposition: 'top right', textfont: { size: 10, color: css('--ink') },
    customdata: casts.map(b => `cast ${b.cast} ${b.station || ''}<br>${fmtDate(b.date)}`),
    marker: { size: 7, color: css('--accent') }, hovertemplate: '%{customdata}<extra></extra>' }],
    baseLayout({ geo: geoLayout(casts.map(b => b.lat), casts.map(b => b.lon)), margin: { l: 0, r: 0, t: 30, b: 0 }, title: { text: 'casts', font: { size: 13 } } }), cfg)
  // profiles, one line per cast
  const byCast = new Map()
  for (const p of pts) { if (!byCast.has(p.b.cast)) byCast.set(p.b.cast, []); byCast.get(p.b.cast).push(p) }
  const tr = [...byCast.entries()].map(([c, ps]) => {
    ps.sort((a, b) => a.b.depth - b.b.depth)
    ps.links = ps.map(links)
    return { type: 'scatter', mode: 'lines+markers', name: 'C' + c + (ps[0].b.station ? ' ' + ps[0].b.station : ''), x: ps.map(p => p.v), y: ps.map(p => p.b.depth),
      marker: { size: 6, symbol: ps.map(p => lbs(p) ? 'circle-open' : 'circle') },
      text: ps.map(p => `${p.b.label} ${p.r.runtype}`), hovertemplate: '%{text}<br>%{x:.3s} at %{y:.0f} m<extra></extra>' }
  })
  Plotly.react(prof, tr, baseLayout({ title: { text: `${s.label}: profiles by cast (click legend to hide)`, font: { size: 13 } },
    yaxis: { autorange: 'reversed', title: { text: 'depth (m)' } }, xaxis: { type: logc ? 'log' : 'linear', title: { text: measureLabel() } },
    legend: { orientation: 'v', x: 1.02, y: 1 } }), cfg)
  S.discLinks.prof = [...byCast.values()].map(ps => ps.links)
  bindLinks(prof, 'dPick', () => S.discLinks.prof)
}
// tap or click a point: its files' review links in the line barId; right-click: the same in a
// menu. get() returns the links per trace and point (read when the event comes, after redraws)
function bindLinks(el, barId, get) {
  if (el._linksBound) return
  const at = ev => { const p = ev.points && ev.points[0]; return p ? ((get() || [])[p.curveNumber] || [])[p.pointNumber] : null }
  let hover = null
  el.on('plotly_click', ev => { const f = at(ev); if (f && f.length) pickFiles(barId, f) })
  el.on('plotly_hover', ev => { hover = at(ev) })
  el.on('plotly_unhover', () => { hover = null })
  el.addEventListener('contextmenu', ev => { if (!hover || !hover.length) return; ev.preventDefault(); reviewMenu(hover, ev.clientX, ev.clientY) })
  el._linksBound = true
}
function fillColorGroup(ser) {
  const sel = $('dColorGroup'), cur = sel.value
  sel.innerHTML = ser.map(s => `<option value="${s.id}">${s.label}</option>`).join('')
  if (ser.some(s => s.id === cur)) sel.value = cur
}

// ---------- compare ----------
const revItem = (r, role, sample) => ({ file: r.file, sample, runtype: r.runtype, role })
function comparePairs(s) {
  const mode = $('cmpMode').value, pairs = []
  if (mode === 'uwbottle') {
    if (!S.uw || !S.pr) return { pairs, xl: 'underway', yl: 'preserved', msg: 'needs both underway and preserved exports' }
    const D = +$('cmpDepth').value, W = +$('cmpWin').value * 60000, choice = $('cmpRunP').value
    const uw = S.uw.rows.filter(keep)
    for (const b of bottles()) {
      if (!(b.depth <= D) || !Number.isFinite(b.date)) continue
      const r = runFor(b, s.gids, choice); if (!r) continue
      let m = uw.filter(u => Math.abs(u.t_mid - b.date) <= W)
      if (!m.length) continue
      let xlb = false
      if (hasPro(s)) { const good = m.filter(u => !u.lb); if (good.length) m = good; else xlb = true }
      pairs.push({ label: b.label, info: `${fmt(b.depth)} m, ${m.length} uw files, ${r.runtype}`, x: pooled(m, s.gids), y: value(r, s.gids), xlb, ylb: r.lb,
        files: [revItem(r, 'y: bottle ' + r.runtype, 'preserved'),
          ...[...m].sort((p, q) => Math.abs(p.t_mid - b.date) - Math.abs(q.t_mid - b.date))
            .map((u, i) => ({ ...revItem(u, i ? 'x: underway' : 'x: nearest underway', 'underway'), extra: i > 0 && 'more underway files in the window' }))] })
    }
    return { pairs, xl: 'underway (files within window, pooled)', yl: 'preserved bottle' }
  }
  if (mode === 'runs') {
    const a = $('cmpRunA').value, bb = $('cmpRunB').value
    if (!S.pr) return { pairs, xl: a, yl: bb, msg: 'no preserved export' }
    for (const b of bottles()) {
      const ra = b.runs[a], rb = b.runs[bb]; if (!ra || !rb) continue
      pairs.push({ label: b.label, info: `${fmt(b.depth)} m`, x: value(ra, s.gids), y: value(rb, s.gids), xlb: ra.lb, ylb: rb.lb,
        files: [revItem(ra, 'x: ' + a, 'preserved'), revItem(rb, 'y: ' + bb, 'preserved')] })
    }
    return { pairs, xl: a + ' run', yl: bb + ' run' }
  }
  // underway Pro-setting files vs the nearest non-Pro file
  if (!S.uw) return { pairs, xl: '', yl: '', msg: 'no underway export' }
  const W = +$('cmpWinPro').value * 60000
  const uw = S.uw.rows.filter(keep), np = uw.filter(r => r.pro_measured === 0)
  for (const r of uw.filter(r => r.pro_measured === 1)) {
    let best = null, d = Infinity
    for (const q of np) { const dd = Math.abs(q.t_mid - r.t_mid); if (dd < d) { d = dd; best = q } }
    if (best && d <= W) pairs.push({ label: fmtDate(r.t_mid), info: `${Math.round(d / 60000)} min apart`, x: value(best, s.gids), y: value(r, s.gids), xlb: best.lb, ylb: r.lb,
      files: [revItem(best, 'x: non-Pro', 'underway'), revItem(r, 'y: Pro', 'underway')] })
  }
  return { pairs, xl: 'non-Pro-setting file', yl: 'Pro-setting file' }
}
function quant(a, q) { const s = a.filter(Number.isFinite).sort((x, y) => x - y); if (!s.length) return NaN; const i = (s.length - 1) * q, lo = Math.floor(i); return s[lo] + (s[Math.min(lo + 1, s.length - 1)] - s[lo]) * (i - lo) }
function drawCompare() {
  const ser = series(), sc = $('cScatter'), rh = $('cRatio')
  if (!ser.length) { empty(sc, 'tick one or more groups'); Plotly.purge(rh); $('cTable').innerHTML = ''; $('cSummary').textContent = ''; return }
  const logs = $('logy').checked, tr = [], hist = [], summary = [], all = []
  let xl = '', yl = '', msg = ''
  const res = ser.map(s => ({ s, ...comparePairs(s) }))
  S.cmpFiles = res.map(x => x.pairs.map(p => p.files || [])) // trace -> point -> review links
  $('cPick').hidden = true
  for (const { s, pairs, xl: a, yl: b, msg: m } of res) {
    xl = a; yl = b; msg = m || msg
    const mark = p => $('markLB').checked && hasPro(s) && (p.xlb || p.ylb)
    tr.push({ type: 'scatter', mode: 'markers', name: s.label, x: pairs.map(p => p.x), y: pairs.map(p => p.y),
      text: pairs.map(p => `${p.label} (${p.info})${mark(p) ? '<br>lower bound' : ''}`),
      marker: { color: s.colour, size: 8, symbol: pairs.map(p => mark(p) ? 'circle-open' : 'circle'), line: { width: 1, color: s.colour } },
      hovertemplate: '%{text}<br>x %{x:.3s}, y %{y:.3s}<extra>' + s.label + '</extra>' })
    const r = pairs.filter(p => p.x > 0 && p.y > 0 && !mark(p)).map(p => Math.log10(p.y / p.x))
    hist.push({ type: 'histogram', x: r, name: s.label, marker: { color: s.colour }, opacity: 0.6, xbins: { size: 0.05 } })
    summary.push(`${s.label}: ${pairs.length} pairs, median y/x ${fmt(10 ** quant(r, .5))} (10–90%: ${fmt(10 ** quant(r, .1))}–${fmt(10 ** quant(r, .9))}, n ${r.length})`)
    for (const p of pairs) all.push(...[p.x, p.y].filter(v => v > 0))
  }
  if (!all.length) { empty(sc, msg || 'no matched pairs'); Plotly.purge(rh); $('cTable').innerHTML = ''; $('cSummary').textContent = msg; return }
  const lo = Math.min(...all), hi = Math.max(...all)
  tr.push({ type: 'scatter', mode: 'lines', x: [lo, hi], y: [lo, hi], line: { color: css('--muted'), dash: 'dot', width: 1 }, name: '1:1', hoverinfo: 'skip' })
  const ax = t => ({ type: logs ? 'log' : 'linear', title: { text: `${t} (${measureLabel()})` } })
  Plotly.react(sc, tr, baseLayout({ xaxis: ax(xl), yaxis: ax(yl), title: { text: $('cmpMode').selectedOptions[0].text, font: { size: 13 } } }), cfg)
  if (!sc._bound) {
    // tap or click a point: its files' review links under the plot; right-click: the same in a menu
    const at = ev => { const p = ev.points && ev.points[0]; return p ? (S.cmpFiles[p.curveNumber] || [])[p.pointNumber] : null }
    sc.on('plotly_click', ev => { const f = at(ev); if (f && f.length) pickFiles('cPick', f) })
    sc.on('plotly_hover', ev => { S.cmpHover = at(ev) })
    sc.on('plotly_unhover', () => { S.cmpHover = null })
    sc.addEventListener('contextmenu', ev => { if (!S.cmpHover || !S.cmpHover.length) return; ev.preventDefault(); reviewMenu(S.cmpHover, ev.clientX, ev.clientY) })
    sc._bound = true
  }
  Plotly.react(rh, hist, baseLayout({ barmode: 'overlay', xaxis: { title: { text: 'log10(y / x)' }, zeroline: true }, yaxis: { title: { text: 'pairs' } },
    shapes: [{ type: 'line', x0: 0, x1: 0, yref: 'paper', y0: 0, y1: 1, line: { color: css('--muted'), dash: 'dot' } }],
    title: { text: 'ratio (lower bounds left out)', font: { size: 13 } } }), cfg)
  $('cSummary').textContent = summary.join(' · ')
  // table: one row per pair label
  const labels = [...new Set(res.flatMap(x => x.pairs.map(p => p.label)))]
  let h = '<table><tr><th>sample</th><th>info</th>' + res.map(x => `<th>${x.s.label} x</th><th>y</th><th>y/x</th>`).join('') + '</tr>'
  for (const L of labels) {
    const first = res.map(x => x.pairs.find(p => p.label === L)).find(Boolean)
    h += `<tr><td>${L}</td><td>${first.info}</td>` + res.map(x => { const p = x.pairs.find(q => q.label === L); if (!p) return '<td></td><td></td><td></td>'
      const lb = v => v ? ' <span class="muted">lb</span>' : ''
      return `<td>${fmt(p.x)}${lb(p.xlb && hasPro(x.s))}</td><td>${fmt(p.y)}${lb(p.ylb && hasPro(x.s))}</td><td>${fmt(p.y / p.x)}</td>` }).join('') + '</tr>'
  }
  $('cTable').innerHTML = h + '</table>'
}

// ---------- size distributions ----------
async function drawSize() {
  const el = $('sHeat'), mean = $('sMean'), which = $('sSample').value
  const d = which === 'underway' ? S.uw : S.pr
  if (!d) { empty(el, `no ${which} export for this cruise`); Plotly.purge(mean); return }
  const H = await loadHist(which), g = $('sGroup').value, M = H[g] || new Map()
  const edges = d.meta.bin_edges_log10_um3, nb = edges.length - 1, width = edges[1] - edges[0]
  let rows = d.rows.filter(keep)
  const preserved = which === 'preserved'
  if (preserved) {
    rows = rows.filter(r => r.runtype === $('sRun').value)
    rows.sort($('sX').value === 'time' ? (a, b) => a.date_sampled - b.date_sampled : (a, b) => a.cast - b.cast || a.depth_m - b.depth_m)
  }
  // Pro in files without Pro settings (and preserved CHL runs flagged pro.lower_bound) is only
  // the part above the chl trigger: its size distribution is cut off, so leave those files out
  const isPro = g === 'c7' || g.startsWith('c7_'), nLB = isPro ? rows.filter(r => r.lb).length : 0
  if (nLB) rows = rows.filter(r => !r.lb)
  if (!rows.length) { empty(el, nLB ? `only Pro lower bounds here (${nLB} files${preserved ? "" : " without Pro settings"}): no full Pro size distributions` : 'no samples'); Plotly.purge(mean); return }
  const norm = $('sNorm').value
  const cols = rows.map(r => {
    const a = M.get(r.id) || new Float64Array(nb), tot = a.reduce((p, q) => p + q, 0)
    return { r, a, tot, z: Array.from(a, c => norm === 'frac' ? (tot ? c / tot : NaN) : (r.vol_ml > 0 ? c / r.vol_ml / width : NaN)) }
  })
  let b0 = nb, b1 = 0
  for (const c of cols) c.a.forEach((v, i) => { if (v) { b0 = Math.min(b0, i); b1 = Math.max(b1, i) } })
  if (b1 < b0) { empty(el, `no ${groupById(g)?.label || g} events with volumes`); Plotly.purge(mean); return }
  b0 = Math.max(0, b0 - 2); b1 = Math.min(nb - 1, b1 + 2)
  const yc = []; for (let i = b0; i <= b1; i++) yc.push(edges[i] + width / 2)
  const x = preserved && $('sX').value === 'sample' ? cols.map(c => `${c.r.sample_label} ${fmt(c.r.depth_m)}m` + (c.r.repeat ? ` (${c.r.repeat})` : ''))
    : cols.map(c => utc(preserved ? c.r.date_sampled : c.r.t_mid))
  const z = yc.map((_, j) => cols.map(c => { const v = c.z[b0 + j]; return norm === 'frac' ? (v || null) : (v > 0 ? Math.log10(v) : null) }))
  const med = cols.map(c => { if (!c.tot) return null; let s = 0; for (let i = 0; i < nb; i++) { s += c.a[i]; if (s >= c.tot / 2) return edges[i] + width / 2 } return null })
  const tickv = []; for (let k = Math.ceil(yc[0]); k <= yc[yc.length - 1]; k++) tickv.push(k)
  const label = groupById(g)?.label || g
  const tr = [{ type: 'heatmap', x, y: yc, z, colorscale: 'Viridis', hoverongaps: false,
    colorbar: { title: { text: norm === 'frac' ? 'fraction' : 'log10 cells ml⁻¹ dec⁻¹', side: 'right' }, thickness: 12 },
    hovertemplate: 'volume 10^%{y:.2f} µm³<br>%{z:.3g}<extra>%{x}</extra>' }]
  if ($('sMedian').checked) tr.push({ type: 'scatter', mode: 'lines', x, y: med, name: 'median', line: { color: '#ffffff', width: 1.2 }, hovertemplate: 'median 10^%{y:.2f} µm³<extra></extra>' })
  Plotly.react(el, tr, baseLayout({ title: { text: `${S.cruise} ${which}${preserved ? ' ' + $('sRun').value + ' runs' : ''}: ${label} cell volume` + (nLB ? ` (${nLB} Pro lower-bound files left out)` : ''), font: { size: 13 } },
    yaxis: { title: { text: 'cell volume (µm³)' }, tickvals: tickv, ticktext: tickv.map(k => k === 0 ? '1' : '10' + sup(k)) },
    xaxis: preserved && $('sX').value === 'sample' ? { type: 'category', tickangle: -60, tickfont: { size: 9 } } : {}, showlegend: false }), cfg)
  // mean distribution over the samples shown
  const mz = yc.map((_, j) => { const v = cols.map(c => c.z[b0 + j]).filter(Number.isFinite); return v.length ? v.reduce((p, q) => p + q, 0) / v.length : NaN })
  Plotly.react(mean, [{ type: 'scatter', mode: 'lines', x: yc.map(v => 10 ** v), y: mz, line: { color: groupById(g)?.colour || css('--accent'), width: 2 }, name: label }],
    baseLayout({ title: { text: `mean over the ${cols.length} samples shown`, font: { size: 13 } }, xaxis: { type: 'log', title: { text: 'cell volume (µm³)' } },
      yaxis: { type: norm === 'frac' ? 'linear' : 'log', title: { text: norm === 'frac' ? 'fraction per bin' : 'cells ml⁻¹ dec⁻¹' } } }), cfg)
}
const sup = k => String(k).split('').map(ch => '⁰¹²³⁴⁵⁶⁷⁸⁹'['0123456789'.indexOf(ch)] ?? (ch === '-' ? '⁻' : ch)).join('')

// ---------- controls ----------
function buildGroups() {
  const meta = (S.uw || S.pr).meta
  S.groups = meta.groups
  const totals = {}
  for (const d of [S.uw, S.pr]) if (d) for (const r of d.rows) for (const g of S.groups) totals[g.id] = (totals[g.id] || 0) + (r['n_' + g.id] || 0)
  const prev = new Set([...document.querySelectorAll('#groups input:checked')].map(i => i.value))
  const ticked = prev.size ? prev : new Set(DEFAULT_GROUPS)
  const types = $('showTypes').checked
  $('groups').innerHTML = S.groups.filter(g => g.kind === 'class' || g.kind === 'subset' || types).filter(g => g.kind === 'class' || totals[g.id] > 0).map(g =>
    `<label class="${g.kind === 'class' ? '' : 'sub'} ${totals[g.id] ? '' : 'zero'}" title="${(totals[g.id] || 0).toLocaleString()} events in this cruise">` +
    `<input type="checkbox" value="${g.id}" ${ticked.has(g.id) ? 'checked' : ''}><span class="sw" style="background:${g.colour}"></span>${g.label}</label>`).join('')
  const hg = meta.hist_groups
  const cur = $('sGroup').value
  $('sGroup').innerHTML = hg.map(id => `<option value="${id}">${groupById(id)?.label || id}</option>`).join('')
  $('sGroup').value = hg.includes(cur) ? cur : 'c2'
}
function buildRunSelects() {
  const present = new Set(S.pr ? S.pr.rows.map(r => r.runtype) : [])
  for (const sel of document.querySelectorAll('.runsel')) {
    const cur = sel.value
    const opts = (sel.classList.contains('runonly') ? [] : ['best']).concat(RUNS.filter(r => present.has(r)))
    sel.innerHTML = opts.map(o => `<option value="${o}">${o === 'best' ? 'run per group (as DiscreteTable)' : o}</option>`).join('')
    if (opts.includes(cur)) sel.value = cur
  }
  if (!$('cmpRunA').dataset.init && present.has('CHL')) { $('cmpRunA').value = 'CHL'; $('cmpRunB').value = present.has('pro') ? 'pro' : 'PE'; $('cmpRunA').dataset.init = 1 }
  if (!$('sRun').dataset.init && present.has('CHL')) { $('sRun').value = 'CHL'; $('sRun').dataset.init = 1 }
}
function redraw() {
  const f = { underway: drawUnderway, discrete: drawDiscrete, compare: drawCompare, size: drawSize }[S.tab]
  Promise.resolve(f()).catch(e => { console.error(e); setStatus('error: ' + e.message) })
}
function setStatus(t) { $('status').textContent = t }
async function selectCruise(c) {
  S.cruise = c; S.uw = S.pr = null; S.uwRange = null; $('uwPick').hidden = true; $('cPick').hidden = true; $('dPick').hidden = true
  setStatus('loading ' + c + '…')
  const ex = S.exports.filter(e => e.cruise === c)
  const [uw, pr] = await Promise.all(['underway', 'preserved'].map(s => { const e = ex.find(x => x.sample === s); return e ? loadExport(e) : null }))
  S.uw = uw; S.pr = pr
  buildGroups(); buildRunSelects()
  const m = (uw || pr).meta
  $('footer').textContent = ex.map(e => `${e.sample}: ${e.n_samples} samples, exported ${e.exported}`).join(' · ') +
    ` · classifier ${[...new Set([uw, pr].filter(Boolean).flatMap(d => d.rows.map(r => r.classifier_tag)))].join(', ')} · format v${m.format_version}`
  beadLinks(ex)
  setStatus('')
  history.replaceState(null, '', '#' + c)
  redraw()
}
// footer: a link to each sample's bead review page (shown only where the page exists)
function beadLinks(ex) {
  const box = document.createElement('div')
  for (const e of ex) {
    const rel = `${e.folder}/${e.sample === 'preserved' ? 'preserved/' : ''}bead_calibrated/bead_review/index.html`
    const a = document.createElement('a'); a.href = new URL(rel, ROOT).href; a.target = '_blank'; a.rel = 'noopener'
    a.textContent = `Bead review (${e.sample})`; a.title = 'open the bead review page for this cruise'
    a.hidden = true; box.append(a, ' ')
    fetch(a.href, { method: 'HEAD', cache: 'no-cache' }).then(r => { a.hidden = !r.ok }, () => {})
  }
  $('footer').append(box)
}
function showTab(t) {
  S.tab = t
  for (const b of document.querySelectorAll('#tabs button')) b.classList.toggle('on', b.dataset.tab === t)
  for (const s of document.querySelectorAll('.tab')) s.hidden = s.id !== 'tab-' + t
  for (const s of document.querySelectorAll('.tabctl')) s.hidden = s.id !== 'ctl-' + t
  redraw()
}
async function init() {
  document.querySelectorAll('#tabs button').forEach(b => b.onclick = () => showTab(b.dataset.tab))
  $('controls').addEventListener('change', e => {
    if (e.target.id === 'showTypes') buildGroups()
    if (e.target.id === 'cmpMode') for (const m of ['uwbottle', 'runs', 'uwpro']) $('cmp-' + m).hidden = m !== e.target.value
    if (e.target.id === 'uwX') S.uwRange = null
    redraw()
  })
  $('cruise').onchange = e => selectCruise(e.target.value)
  try { const d = localStorage.getItem('nas_drive'); if (d) $('nasDrive').value = d } catch { }
  $('nasDrive').addEventListener('change', () => { $('nasDrive').value = nasDrive(); try { localStorage.setItem('nas_drive', nasDrive()) } catch { } })
  try {
    const idx = await fetch(INDEX, { cache: 'no-cache' }).then(r => { if (!r.ok) throw new Error(r.status + ' ' + INDEX); return r.json() })
    S.exports = [].concat(idx.exports || [])
  } catch (e) { setStatus('cannot read the cruise index: ' + e.message); return }
  const cruises = [...new Set(S.exports.map(e => e.cruise))]
  if (!cruises.length) { setStatus('no exports yet: run dashboard_export(cruise) in MATLAB'); return }
  $('cruise').innerHTML = cruises.map(c => `<option>${c}</option>`).join('')
  const want = decodeURIComponent(location.hash.slice(1))
  const c = cruises.includes(want) ? want : cruises[cruises.length - 1]
  $('cruise').value = c
  await selectCruise(c)
}
init()
