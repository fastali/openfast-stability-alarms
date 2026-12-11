/* Parsing, filtering and frozen-threshold arithmetic shared with the tests. */
export function parseCSV(text) {
  const lines = text.replace(/^\uFEFF/, '').trimEnd();
  // The large archived CSVs contain no quoted fields. Keep their parsing path cheap.
  const records = lines.includes('"')
    ? lines.match(/(?:"(?:[^"]|"")*"|[^"\r\n])+/g).map(line =>
      line.split(/,(?=(?:[^"]*"[^"]*")*[^"]*$)/).map(field =>
        field.startsWith('"') ? field.slice(1, -1).replaceAll('""', '"') : field))
    : lines.split(/\r\n|\n|\r/).map(line => line.split(','));
  const columns = records.shift();
  if (columns.length < 2) throw new Error('Expected a CSV header.');
  const rows = records.map(fields => {
    if (fields.length !== columns.length) throw new Error('Unexpected CSV row width.');
    const row = {};
    for (let i = 0; i < columns.length; i++) row[columns[i]] = fields[i];
    return row;
  });
  return { columns, rows };
}

export function encodeCSV(columns, rows) {
  const line = fields => fields.map(value => {
    const text = String(value ?? '');
    return /[,"\r\n]/.test(text) ? `"${text.replaceAll('"', '""')}"` : text;
  }).join(',');
  return [line(columns), ...rows.map(row => line(columns.map(key => row[key])))].join('\r\n') + '\r\n';
}

export async function get(url, request = fetch) {
  const response = await request(url);
  if (!response.ok) throw new Error(`Failed to load ${url} (HTTP ${response.status}).`);
  return response;
}

export async function readCSV(url, request = fetch) {
  const response = await get(url, request);
  if (!url.endsWith('.gz')) return parseCSV(await response.text());
  const bytes = new Uint8Array(await response.arrayBuffer());
  if (bytes[0] !== 0x1f || bytes[1] !== 0x8b) return parseCSV(new TextDecoder().decode(bytes));
  if (!globalThis.DecompressionStream) throw new Error('This browser cannot decompress the scores. Try a newer browser or download the archive below.');
  const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
  return parseCSV(await new Response(stream).text());
}

const order = new Intl.Collator('en', { numeric: true });
export function compare(a, b, numeric = false, direction = 1) {
  if (a === b) return 0;
  if (a == null || a === '') return 1;
  if (b == null || b === '') return -1;
  return direction * (numeric ? Number(a) - Number(b) : order.compare(a, b));
}

// A downstream option is enabled only if an archived row matches upstream choices.
export function populate(source, specs, query) {
  const options = {}, selected = {};
  let rows = source;
  for (const [key, fallback, allowAll] of specs) {
    const values = [...new Set(rows.map(row => row[key]))].sort((a, b) => compare(a, b));
    if (allowAll) values.unshift('*');
    options[key] = values;
    const requested = query.get(key);
    const value = values.includes(requested) ? requested : values.includes(fallback) ? fallback : values[0];
    selected[key] = value;
    if (value !== '*') rows = rows.filter(row => row[key] === value);
  }
  return { options, selected, rows };
}

const fitKey = (row, feature, mode, contrast) => [contrast, row.place, row.chain, feature, mode].join('/');
export const thresholdIndex = fits => new Map(fits.map(fit => [fitKey(fit, fit.feature, fit.mode, fit.contrast), fit.params]));
export const regimeContrast = regime => ({ natural: 'smooth_natural', matched: 'smooth_matched', iec: 'iec_transfer' })[regime.split('_')[0]];

export function evaluate(index, row, feature, mode, contrast = regimeContrast(row.regime)) {
  const fit = index.get(fitKey(row, feature, mode, contrast))?.[mode === 'by_speed' ? row.speed : '0'];
  if (!fit || row[feature] == null || row[feature] === '') return null;
  const threshold = fit.threshold + fit.slope * (+row.mean_rpm - fit.rpm_center);
  return { threshold, above: +row[feature] > threshold };
}
