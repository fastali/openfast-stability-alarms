import { compare, encodeCSV } from './data.mjs';

const $ = selector => document.querySelector(selector);
export const blank = value => value == null || value === '';
export const number = (value, places = 3) => blank(value) ? '—' : Number(value).toFixed(places);
export const percent = value => blank(value) ? '—' : `${number(value * 100, 1)}%`;
export const integer = value => Number(value).toLocaleString('en');
const labels = {
  '*': 'All',
  natural_n: 'Natural SMOOTH, neutral', natural_u: 'Natural SMOOTH, unstable', natural_s: 'Natural SMOOTH, stable',
  matched_n: 'Matched SMOOTH, neutral', matched_u: 'Matched SMOOTH, unstable', matched_s: 'Matched SMOOTH, stable',
  iec_n: 'IEC, neutral', smooth_natural: 'Natural SMOOTH', smooth_matched: 'Matched SMOOTH', iec_transfer: 'IEC → natural neutral',
  fixed: 'Fixed (pooled speeds)', by_speed: 'By wind speed', rpm: 'RPM-adjusted',
  nacelle: 'Nacelle', tower_top: 'Tower top', mid_tower: 'Mid-tower', nacelle_plus_tower_top: 'Nacelle + tower top',
  high: '40 Hz, full band', band40: '40 Hz, filtered', ideal10: '10 Hz, ideal', mems10: '10 Hz, emulated MEMS',
  avg4: 'Mean of 4 MEMS', avg16: 'Mean of 16 MEMS',
  rms: 'RMS, three-axis mean', rms_x: 'RMS, fore–aft', rms_y: 'RMS, lateral', rms_z: 'RMS, vertical',
  one_p_oracle: 'Lateral 1P, exact azimuth', one_p_speed: 'Lateral 1P, simulator RPM',
  one_p_rpm1hz: 'Lateral 1P, 1 Hz RPM', one_p_cross: 'Lateral 1P, cross-power',
  test: 'Held-out test', calibration: 'Healthy calibration',
};
export function label(value, key) {
  if (value === '*') return labels[value];
  if (key === 'speed') return `${value} m/s`;
  if (key === 'mass_kg') return value === '0' ? '0 kg (healthy)' : `${value} kg`;
  return labels[value] ?? value;
}

export async function start(loader) {
  const status = $('#status'), retry = $('#retry');
  status.textContent = 'Loading archived data…';
  retry.hidden = true;
  try {
    await loader();
    status.textContent = '';
    $('#explorer').hidden = false;
  } catch (error) {
    status.textContent = `Could not display the data. ${error.message}`;
    retry.hidden = false;
    retry.onclick = () => location.reload();
  }
}

export function explorer({ filters, select, columns, defaultSort, rowName, file, chart, filteredCSV }) {
  const fieldset = $('#controls');
  const controls = new Map();
  const pager = $('#pagination'), prev = $('#previous'), next = $('#next');
  const download = $('#download');
  const thead = $('thead'), tbody = $('tbody');
  const pageSize = 25;
  let page = 0, sortKey = defaultSort, direction = 1, currentRows = [], selection = {};
  const headers = new Map();
  const head = document.createElement('tr');
  for (const [key, title, numeric] of columns) {
    const th = document.createElement('th');
    th.scope = 'col';
    if (numeric) th.className = 'num';
    const button = document.createElement('button');
    button.type = 'button';
    button.append(title, ' ');
    const mark = document.createElement('span');
    mark.className = 'sort-mark';
    mark.setAttribute('aria-hidden', 'true');
    button.append(mark);
    th.append(button);
    head.append(th);
    headers.set(key, { th, mark });
    button.onclick = () => {
      direction = key === sortKey ? -direction : 1;
      sortKey = key;
      page = 0;
      renderTable();
    };
  }
  thead.replaceChildren(head);

  for (const [key, title] of filters) {
    const wrapper = document.createElement('label');
    const menu = document.createElement('select');
    menu.name = key;
    wrapper.append(title, menu);
    fieldset.append(wrapper);
    controls.set(key, menu);
    menu.onchange = () => update(new URLSearchParams([...controls].map(([id, input]) => [id, input.value])), true);
  }

  function renderTable() {
    const numeric = columns.find(([key]) => key === sortKey)?.[2];
    currentRows.sort((a, b) => compare(a[sortKey], b[sortKey], numeric, direction));
    for (const [key, { th, mark }] of headers) {
      if (key !== sortKey) th.removeAttribute('aria-sort');
      else th.setAttribute('aria-sort', direction > 0 ? 'ascending' : 'descending');
      mark.textContent = key !== sortKey ? '' : direction > 0 ? '↑' : '↓';
    }
    const count = currentRows.length;
    const pageRows = currentRows.slice(page * pageSize, (page + 1) * pageSize);
    const pages = Math.ceil(count / pageSize);
    pager.hidden = pages < 2;
    prev.disabled = page === 0;
    next.disabled = page + 1 >= pages;
    $('#page-count').textContent = `Page ${page + 1} of ${pages}`;
    const fragment = document.createDocumentFragment();
    if (!count) {
      const tr = document.createElement('tr'), td = document.createElement('td');
      td.colSpan = columns.length;
      td.textContent = 'No rows match these filters.';
      tr.append(td);
      fragment.append(tr);
    }
    for (const row of pageRows) {
      const tr = document.createElement('tr');
      for (const [key, , numeric, format] of columns) {
        const td = document.createElement('td');
        if (numeric) td.className = 'num';
        const value = row[key];
        td.textContent = format ? format(value, row) : blank(value) ? '—' : label(value, key);
        tr.append(td);
      }
      fragment.append(tr);
    }
    tbody.replaceChildren(fragment);
    if (chart) chart($('#plot'), currentRows, selection, pageRows);
  }

  function update(query, writeURL) {
    const { options, selected, rows } = select(query);
    for (const [key, menu] of controls) {
      menu.replaceChildren(...options[key].map(value => new Option(label(value, key), value)));
      menu.value = selected[key];
      menu.title = label(selected[key], key);
    }
    if (writeURL) {
      const href = new URL(location.href);
      href.search = [...query].length ? new URLSearchParams(selected).toString() : '';
      history.replaceState(null, '', href);
    }
    selection = selected;
    currentRows = rows.slice();
    page = 0;
    $('#count').textContent = `${integer(rows.length)} ${rowName}${rows.length === 1 ? '' : 's'}`;
    if (download) download.disabled = !rows.length;
    renderTable();
  }

  $('#reset').onclick = () => {
    sortKey = defaultSort;
    direction = 1;
    update(new URLSearchParams(), true);
  };
  prev.onclick = () => { if (page > 0) { page--; renderTable(); } };
  next.onclick = () => { if ((page + 1) * pageSize < currentRows.length) { page++; renderTable(); } };
  if (download) download.onclick = () => {
    const blob = new Blob([encodeCSV(filteredCSV, currentRows)], { type: 'text/csv;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const anchor = document.createElement('a');
    anchor.href = url;
    anchor.download = file;
    anchor.click();
    setTimeout(() => URL.revokeObjectURL(url), 2000);
  };
  update(new URLSearchParams(location.search), false);
}

export function svgEl(parent, tag, attributes = {}, text) {
  const node = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const [key, value] of Object.entries(attributes)) node.setAttribute(key, value);
  if (text != null) node.textContent = text;
  parent.append(node);
  return node;
}

export function svgPlot(root, width, height, description) {
  root.replaceChildren();
  const svg = svgEl(root, 'svg', { viewBox: `0 0 ${width} ${height}`, class: 'chart', role: 'img', 'aria-label': description });
  return svg;
}

export function noPlot(root, message) {
  const p = document.createElement('p');
  p.className = 'note';
  p.textContent = message;
  root.replaceChildren(p);
}
