import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { test } from 'node:test';
import { evaluate, parseCSV, encodeCSV, compare, populate, readCSV, thresholdIndex } from '../docs/assets/data.mjs';
import { label } from '../docs/assets/ui.mjs';

test('mass labels are not applied to other numeric fields', () => {
  assert.equal(label('0', 'mass_kg'), '0 kg (healthy)');
  assert.equal(label('0', 'window'), '0');
  assert.equal(label('80', 'start_s'), '80');
  assert.equal(label('20', 'alarm_events'), '20');
});

const asset = name => new URL(`../results/${name}`, import.meta.url);
const fits = thresholdIndex(JSON.parse(readFileSync(asset('frozen_thresholds.json'), 'utf8')));
const sample = { place: 'nacelle', chain: 'mems10', speed: '14', regime: 'natural_s', mean_rpm: '12' };

test('CSV preserves null cells, quoted values, quotes and newlines', () => {
  const rows = [{ seed: '123', label: '"hey", there\nagain', estimate: '' }];
  assert.deepEqual(parseCSV(encodeCSV(Object.keys(rows[0]), rows)).rows, rows);
  assert.throws(() => parseCSV('a,b\n1,2,3\n'));
});

test('gzip download works whether served as bytes or decoded by HTTP', async () => {
  const compressed = readFileSync(asset('window_scores.csv.gz'));
  const get = async data => () => Promise.resolve(new Response(data));
  const result = await readCSV('test.gz', await get(compressed));
  assert.equal(result.rows.length, 82800);
  const decoded = await readCSV('test.gz', await get('a,b\n1,2\n'));
  assert.deepEqual(decoded.rows, [{ a: '1', b: '2' }]);
});

test('sorting missing numeric values last does not treat blank as zero', () => {
  assert.deepEqual(['', '2', '0', '10'].sort((a, b) => compare(a, b, true, -1)), ['10', '2', '0', '']);
});

test('conditional options use real combinations and recover invalid deep links', () => {
  const rows = [{ speed: '8', mass: '0' }, { speed: '14', mass: '20' }, { speed: '14', mass: '80' }];
  const result = populate(rows, [['speed', '14'], ['mass', '*', true]], new URLSearchParams('speed=14&mass=0'));
  assert.deepEqual(result.options, { speed: ['8', '14'], mass: ['*', '20', '80'] });
  assert.equal(result.rows.length, 2);
});

test('threshold uses the correct calibration family, mode, speed and RPM', () => {
  const fixed = evaluate(fits, { ...sample, rms: '0.09545967781234431' }, 'rms', 'fixed');
  assert.equal(fixed.above, false, 'score equal to threshold does not alarm');
  assert.equal(evaluate(fits, { ...sample, rms: '0.096' }, 'rms', 'fixed').above, true);
  assert.equal(evaluate(fits, { ...sample, rms: '0.096' }, 'rms', 'by_speed').above, false);
  assert.equal(evaluate(fits, { ...sample, rms: '0.096' }, 'rms', 'rpm').above, true);
  assert.equal(evaluate(fits, { ...sample, rms: '0.096', regime: 'matched_n' }, 'rms', 'fixed').above, false);
  assert.equal(evaluate(fits, { ...sample, one_p_cross: '' }, 'one_p_cross', 'fixed'), null);
});

test('window thresholds reproduce archived rate counts for every supported cell', async () => {
  const rates = parseCSV(readFileSync(asset('alarm_rates.csv'), 'utf8')).rows;
  const { rows } = await readCSV('test.gz', async () => new Response(readFileSync(asset('window_scores.csv.gz'))));
  const key = ({ place, chain, speed, regime, mass_kg }) => [place, chain, speed, regime, mass_kg].join('/');
  const groups = Map.groupBy(rows.filter(row => row.split === 'test'), key);
  for (const rate of rates) {
    let errors = 0;
    const windows = groups.get(key(rate));
    assert.equal(windows.length, +rate.windows);
    for (const row of windows) {
      const { above } = evaluate(fits, row, rate.detector, rate.mode, rate.contrast);
      errors += rate.metric === 'FPR' ? +above : +!above;
    }
    assert.equal(errors, +rate.error_windows, `${rate.contrast} ${key(rate)} ${rate.detector} ${rate.mode}`);
  }
});
