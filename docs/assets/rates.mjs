import { populate, readCSV } from './data.mjs';
import { explorer, label, noPlot, number, percent, start, svgEl, svgPlot } from './ui.mjs';

const filters = [
  ['contrast', 'Inflow family', 'smooth_natural', true], ['place', 'Sensor position', 'nacelle', true],
  ['chain', 'Sensor chain', 'mems10', true], ['detector', 'Score', 'rms', true],
  ['mode', 'Threshold mode', 'fixed', true], ['speed', 'Wind speed', '14', true],
  ['mass_kg', 'Tip mass', '0', true], ['regime', 'Inflow regime', '*', true],
];
const interval = (a, b) => a === '' || b === '' ? '—' : `${percent(a)} – ${percent(b)}`;

function bars(root, rows, selection, pageRows) {
  if (!pageRows.length) return noPlot(root, 'No matching rows to plot.');
  const order = { u: 0, n: 1, s: 2 };
  const data = rows.length === 3 && selection.regime === '*' && !Object.keys(selection).some(key => key !== 'regime' && selection[key] === '*')
    ? pageRows.slice().sort((a, b) => order[a.regime.at(-1)] - order[b.regime.at(-1)]) : pageRows;
  const fields = ['speed', 'mass_kg', 'detector', 'mode', 'chain', 'place', 'contrast'].filter(key => selection[key] === '*');
  const y0 = 35, step = fields.length ? 45 : 31, height = y0 + (data.length - 1) * step + 28;
  const width = 910, x = 266, chartWidth = 570;
  const svg = svgPlot(root, width, height, 'Bar chart of selected error rates. Exact rates are in the table below.');
  for (const mark of [0, 25, 50, 75, 100]) {
    const xx = x + chartWidth * mark / 100;
    svgEl(svg, 'line', { x1: xx, x2: xx, y1: 17, y2: height - 9, class: 'grid' });
    svgEl(svg, 'text', { x: xx, y: 13, 'text-anchor': 'middle' }, `${mark}%`);
  }
  data.forEach((row, i) => {
    const y = y0 + step * i;
    const size = chartWidth * Number(row.estimate);
    svgEl(svg, 'text', { x: x - 9, y: y + 4, 'text-anchor': 'end' }, `${label(row.regime)} · ${row.metric}`);
    if (fields.length) {
      const detail = fields.map(key => label(row[key], key)).join(' · ');
      const description = svgEl(svg, 'text', { x: x - 9, y: y + 18, 'text-anchor': 'end', class: 'bar-detail' }, detail.length > 42 ? `${detail.slice(0, 41)}…` : detail);
      svgEl(description, 'title', {}, detail);
    }
    svgEl(svg, 'rect', { x, y: y - 8, width: size, height: 16, class: 'bar' });
    svgEl(svg, 'text', { x: x + size + 7, y: y + 4 }, percent(row.estimate));
  });
}

start(async () => {
  const { columns, rows } = await readCSV('data/alarm_rates.csv');
  explorer({
    filters, select: query => populate(rows, filters.map(([key, , fallback, all]) => [key, fallback, all]), query),
    columns: [
      ['regime', 'Inflow regime'], ['speed', 'Wind speed', true], ['mass_kg', 'Tip mass', true],
      ['metric', 'Metric'], ['estimate', 'Error rate', true, percent], ['error_windows', 'Error windows', true, (v, r) => `${v} / ${r.windows}`],
      ['ci_low', '95% bootstrap interval', true, (v, r) => interval(v, r.ci_high)],
      ['bound_low', 'One-sided 95% bound', true, (v, r) => interval(v, r.bound_high)],
      ['detector', 'Score'], ['mode', 'Threshold mode'], ['chain', 'Sensor chain'], ['place', 'Position'], ['contrast', 'Transfer family'],
      ['runs_with_alarm', 'Runs with alarm', true, (v, r) => `${v} / ${r.seeds}`], ['alarm_events', 'Episodes', true],
      ['alarms_per_healthy_hour', 'Episodes / healthy hour', true, v => number(v, 1)],
      ['detected_delay_median_s', 'Median delay (s, detected only)', true, v => number(v, 0)],
    ],
    chart: bars, defaultSort: 'regime', rowName: 'rate estimate', file: 'filtered-alarm-rates.csv', filteredCSV: columns,
  });
});
