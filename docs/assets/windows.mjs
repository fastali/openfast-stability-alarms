import { evaluate, get, populate, readCSV, regimeContrast, thresholdIndex } from './data.mjs';
import { explorer, noPlot, number, start, svgEl, svgPlot } from './ui.mjs';

const filters = [
  ['split', 'Study split', 'test'], ['speed', 'Wind speed', '14'], ['regime', 'Inflow regime', 'natural_s'],
  ['mass_kg', 'Tip mass', '0'], ['place', 'Sensor position', 'nacelle'], ['chain', 'Sensor chain', 'mems10'],
  ['seed', 'Seed', '*', true], ['score', 'Score', 'rms'], ['mode', 'Threshold mode', 'fixed'],
];
const fmt = value => number(value, 6);
const end = row => Number(row.start_s) + 60;

function scatter(root, rows, selection) {
  const rpmMode = selection.mode === 'rpm';
  const xValue = rpmMode ? row => +row.mean_rpm : end;
  const points = rows.filter(row => row.above_threshold !== '' && Number.isFinite(xValue(row)));
  if (!points.length) return noPlot(root, 'No archived scores and thresholds match this selection.');
  const xs = points.map(xValue);
  const rawMin = Math.min(...xs), rawMax = Math.max(...xs);
  const xMin = rpmMode ? Math.floor(rawMin * 10) / 10 - 0.1 : Math.max(80, rawMin - 30);
  const xMax = rpmMode ? Math.ceil(rawMax * 10) / 10 + 0.1 : rawMax + 30;
  const yMax = 1.07 * (Math.max(...points.flatMap(row => [row.score_value, row.frozen_threshold])) || 1);
  const left = 76, right = 584, top = 14, bottom = 211;
  const x = value => left + (value - xMin) / (xMax - xMin) * (right - left);
  const y = value => bottom - value / yMax * (bottom - top);
  const svg = svgPlot(root, 604, 267, 'Scatter plot of scores and the frozen threshold. The table below has the score and threshold for every point.');
  for (let i = 0; i <= 4; i++) {
    const yy = y(yMax * i / 4);
    svgEl(svg, 'line', { x1: left, x2: right, y1: yy, y2: yy, class: 'grid' });
    svgEl(svg, 'text', { x: left - 6, y: yy + 4, 'text-anchor': 'end' }, number(yMax * i / 4, yMax < 0.01 ? 5 : 3));
  }
  const ticks = rpmMode ? Array.from({ length: 5 }, (_, i) => xMin + i * (xMax - xMin) / 4) : [...new Set(xs)].sort((a, b) => a - b);
  for (const value of ticks) {
    const xx = x(value);
    svgEl(svg, 'line', { x1: xx, x2: xx, y1: top, y2: bottom, class: 'grid' });
    svgEl(svg, 'text', { x: xx, y: bottom + 18, 'text-anchor': 'middle' }, rpmMode ? number(value, 2) : value);
  }
  svgEl(svg, 'line', { x1: left, x2: right, y1: bottom, y2: bottom, class: 'axis' });
  svgEl(svg, 'line', { x1: left, x2: left, y1: top, y2: bottom, class: 'axis' });
  svgEl(svg, 'text', { x: (left + right) / 2, y: 253, 'text-anchor': 'middle' }, rpmMode ? 'Mean rotor speed (RPM)' : 'Window end (seconds from simulation start)');
  svgEl(svg, 'text', { x: -112, y: 17, transform: 'rotate(-90)', 'text-anchor': 'middle' }, 'Score (m/s²)');
  const ordered = points.slice().sort((a, b) => xValue(a) - xValue(b));
  const first = ordered[0], last = ordered.at(-1);
  // In RPM mode show the fitted line over the observed RPM span; otherwise the fit is constant.
  const variable = rpmMode && rawMin !== rawMax;
  svgEl(svg, 'line', { x1: variable ? x(rawMin) : left, x2: variable ? x(rawMax) : right,
    y1: y(first.frozen_threshold), y2: y(last.frozen_threshold), class: 'threshold' });
  for (const row of points) {
    const cx = x(xValue(row)), cy = y(row.score_value);
    const mark = row.above_threshold === 'Yes'
      ? svgEl(svg, 'rect', { x: cx - 2.75, y: cy - 2.75, width: 5.5, height: 5.5, class: 'point alarm' })
      : svgEl(svg, 'circle', { cx, cy, r: 2.75, class: 'point' });
    svgEl(mark, 'title', {}, `Seed ${row.seed}; ${end(row)} s; score ${fmt(row.score_value)}; threshold ${fmt(row.frozen_threshold)}`);
  }
}

start(async () => {
  const [data, response] = await Promise.all([readCSV('data/window_scores.csv.gz'), get('data/frozen_thresholds.json')]);
  const fits = thresholdIndex(await response.json());
  const scores = data.columns.filter(key => key.startsWith('rms') || key.startsWith('one_p_'));
  const baseline = { iec_transfer: 'IEC neutral', smooth_matched: 'matched neutral', smooth_natural: 'natural neutral' };
  const additions = ['score', 'score_value', 'mode', 'calibration_contrast', 'frozen_threshold', 'above_threshold'];
  explorer({
    filters,
    select(query) {
      const { options, selected, rows } = populate(data.rows, filters.slice(0, -2).map(([key, , fallback, all]) => [key, fallback, all]), query);
      const contrast = regimeContrast(selected.regime);
      options.score = scores.filter(key => rows.some(row => row[key] !== ''));
      selected.score = options.score.includes(query.get('score')) ? query.get('score') : 'rms';
      options.mode = ['fixed', 'by_speed', 'rpm'].filter(mode => rows.some(row => evaluate(fits, row, selected.score, mode, contrast)));
      selected.mode = options.mode.includes(query.get('mode')) ? query.get('mode') : 'fixed';
      document.querySelector('#plot-note').textContent = `Circles are at or below the frozen threshold; squares exceed it. The dashed line uses the archived ${baseline[contrast]} fit${selected.mode === 'rpm' ? ' and varies with mean RPM' : ''}. No fit is recalculated here.`;
      return { options, selected, rows: rows.map(row => {
        const result = evaluate(fits, row, selected.score, selected.mode, contrast);
        return { ...row, score: selected.score, mode: selected.mode, calibration_contrast: contrast,
          score_value: row[selected.score], frozen_threshold: result?.threshold ?? '', above_threshold: result ? (result.above ? 'Yes' : 'No') : '' };
      }) };
    },
    columns: [
      ['seed', 'Seed', true], ['window', 'Window index', true], ['start_s', 'Start (s)', true],
      ['mean_rpm', 'Mean RPM', true, v => number(v, 3)], ['score_value', 'Score (m/s²)', true, fmt],
      ['frozen_threshold', 'Threshold (m/s²)', true, fmt], ['above_threshold', 'Above threshold?'],
      ['mean_hub_u', 'Mean hub wind (m/s)', true, v => number(v, 3)], ['field_id', 'Field ID'],
    ],
    chart: scatter, defaultSort: 'seed', rowName: 'window', file: 'filtered-window-scores.csv', filteredCSV: [...data.columns, ...additions],
  });
});
