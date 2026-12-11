import { populate, readCSV } from './data.mjs';
import { explorer, number, percent, start } from './ui.mjs';

const filters = [['split', 'Study split', '*', true], ['speed', 'Wind speed', '*', true], ['regime', 'Inflow regime', '*', true]];

start(async () => {
  const { rows } = await readCSV('data/inflow_summary.csv');
  explorer({
    filters, select: query => populate(rows, filters.map(([key, , fallback, all]) => [key, fallback, all]), query),
    columns: [
      ['split', 'Study split'], ['speed', 'Wind speed', true], ['regime', 'Inflow regime'], ['seeds', 'Seeds', true],
      ['hub_mean_mean', 'Hub wind (m/s)', true, v => number(v, 2)], ['hub_ti_mean', 'Hub TI', true, percent],
      ['case_hub_ti_mean', 'Case hub TI', true, percent], ['shear_exp_mean', 'Shear exponent', true, v => number(v)],
      ['veer_deg_mean', 'Veer (°)', true, v => number(v, 2)],
      ['u_band_variance_0p05_0p5_mean', 'Variance 0.05–0.5 Hz (m²/s²)', true, v => number(v)],
      ['u_band_coherence_0p05_0p5_mean', 'Coherence 0.05–0.5 Hz', true, v => number(v)],
    ],
    defaultSort: 'split', rowName: 'inflow summary row',
  });
});
