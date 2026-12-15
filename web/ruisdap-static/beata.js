import init from './pkg/guisdap_web.js';
import {fieldPanel, renderField, curve, edges, setViewportBounds} from './scientific-plots.js?v=20261215-5';

const byId = id => document.getElementById(id);
const query = new URLSearchParams(location.search);
const date = query.get('date');
const product = query.get('product');
const status = byId('beata-status');

async function get(url) {
  const response = await fetch(url);
  if (!response.ok) throw Error(`Could not load ${url} (HTTP ${response.status})`);
  return response;
}

try {
  if (!['2026-12-03', '2026-12-04'].includes(date)) throw Error('No CARES data for this date');
  const data = `data/cares/${date}/web-native-v2/`;
  const [index] = await Promise.all([get(data + 'index.json').then(r => r.json()), init()]);
  const binary = async name => new Float32Array(await (await get(data + name)).arrayBuffer());
  const start = Date.parse(date + 'T00:00:00Z') / 1000;
  const xEdges = Float32Array.from({length: index.minutes + 1}, (_, i) => i * 60);
  const plots = [];
  const timeAt = fraction => fraction >= 1 ? '24:00' :
    new Date((start + fraction * 86400) * 1000).toISOString().slice(11, 16);
  let updateDiagnostics = () => {};
  const diagnosticRanges = new Map();
  const updateWindow = plot => {
    const bounds = plot.viewport.bounds();
    byId('time-window').textContent = `${timeAt(bounds[0])}–${timeAt(bounds[2])} UTC`;
    updateDiagnostics(bounds);
  };
  const common = {dataOriginX: start, timeGroup: 'beata', timeBounds: [start, start + 86400],
    dragZoom: true, onView: updateWindow};
  const redraw = () => {
    for (const plot of plots) plot.redraw();
    if (plots.length) updateWindow(plots[0]);
  };
  byId('time-controls').hidden = false;
  byId('zoom-help').hidden = false;
  const timeZoom = factor => {
    if (!plots.length) return;
    const [left,,right] = plots[0].viewport.bounds();
    const center = (left + right) / 2;
    const halfWidth = Math.max(5 / 1440, Math.min(1, (right - left) * factor)) / 2;
    for (const plot of plots) {
      const [,bottom,,top] = plot.viewport.bounds();
      setViewportBounds(plot.viewport, [center - halfWidth, bottom, center + halfWidth, top]);
    }
    redraw();
  };
  byId('time-in').onclick = () => timeZoom(0.5);
  byId('time-out').onclick = () => timeZoom(2);
  byId('view-reset').onclick = () => {
    diagnosticRanges.clear();
    for (const plot of plots) plot.viewport.reset();
    redraw();
  };
  const ion = [
    ['ne', 'log₁₀ Nₑ (m⁻³)', [8, 12], [6, 13]],
    ['te', 'Tₑ (K)', [0, 5000], [0, 12000]],
    ['ti', 'Tᵢ (K)', [0, 3500], [0, 6000]],
    ['vi', 'LOS velocity (m s⁻¹)', [-1000, 1000], [-2500, 2500]]
  ];
  const times = Array.from({length: index.minutes}, (_, i) => i * 60 + 30);
  if (product === 'ion') {
    const arrays = await Promise.all(ion.map(([file]) => binary(file + '.f32')));
    for (const [i, [file, title, limits, colorDomain]] of ion.entries()) {
      const id = 'beata-' + file;
      const options = {...common, rangeGroup: 'beata-ion-altitude', limits, colorDomain, ylabel: 'Altitude / km', sharedTime: true,
        sharedTimeLast: i === ion.length - 1, colormap: file === 'vi' ? 'diverging' : 'storm',
        rgb:Float32Array.from(index.palettes[file === 'vi' ? 'diverging' : 'storm'], value => value / 255)};
      fieldPanel('beata-plots', id, title, times, index.altitude_km, arrays[i], {
        ...options, timeBounds: common.timeBounds, rangeBounds: [50, index.altitude_edges_km.at(-1)]
      });
      plots.push(renderField(id, arrays[i], index.minutes, index.altitude_km.length, {
        ...options, title, defaultLimits: limits, x_edges: xEdges, y_edges: new Float32Array(index.altitude_edges_km),
        bounds: [...common.timeBounds, 50, index.altitude_edges_km.at(-1)]
      }));
    }
    byId('ion-controls').hidden = false;
    const zoom = (top) => {
      for (const plot of plots) {
        const old = plot.viewport.bounds();
        const height = index.altitude_edges_km.at(-1) - 50;
        setViewportBounds(plot.viewport, [old[0], 0, old[2], Math.min(1, (top - 50) / height)]);
        plot.redraw();
      }
      redraw();
    };
    byId('beata-low').onclick = () => zoom(150.5);
    byId('beata-full').onclick = () => zoom(index.altitude_edges_km.at(-1));
    if (index.diagnostics) {
      const data = await binary(index.diagnostics);
      const channels = [
        ['tsys', 'Tsys / K', [0, 1000], '#007c91'],
        ['az', 'Azimuth / °', [0, 360], '#275c8d'],
        ['el', 'Elevation / °', [0, 100], '#a34a29']
      ].map(([key,label,limits,color], row) => ({
        key,label,limits,color,xy:times.flatMap((seconds,i) =>
          [start + seconds, Number.isFinite(data[row * index.minutes + i]) ?
            data[row * index.minutes + i] : null])
      }));
      byId('beata-diagnostics').hidden = false;
      updateDiagnostics = ([left,,right]) => {
        const time = [start + left * 86400, start + right * 86400];
        for (const [i, channel] of channels.entries()) {
          curve('beata-' + channel.key, {height: i === 2 ? 138 : 103,
            margins: [160,8,180,i === 2 ? 48 : 12],
            bounds: [...common.timeBounds, ...channel.limits],
            viewBounds: [...time, ...(diagnosticRanges.get(channel.key) || channel.limits)],
            dragZoom: true,
            onView: ([left, right], range) => {
              diagnosticRanges.set(channel.key, range);
              for (const plot of plots) {
                const [, bottom,, top] = plot.viewport.bounds();
                setViewportBounds(plot.viewport, [
                  (left - start) / 86400, bottom, (right - start) / 86400, top
                ]);
              }
              redraw();
            },
            xformat: i === 2 ? 'utc' : 'none', ylabel: channel.label,
            series: [{xy:channel.xy,color:channel.color}]
          });
        }
      };
    }
    redraw();
  } else {
    const gate = byId('plasma-gate');
    byId('plasma-controls').hidden = false;
    byId('beata-calibration').hidden = false;
    index.spectra.forEach((spectrum, i) => gate.add(new Option(spectrum.range_km.toFixed(0) + ' km', String(i))));
    const calibrations = new Map();
    const spectra = new Map();
    function loadSpectrum(spectrum) {
      if (!spectra.has(spectrum.file)) {
        spectra.set(spectrum.file, binary(spectrum.file).catch(error => {
          spectra.delete(spectrum.file);
          throw error;
        }));
      }
      return spectra.get(spectrum.file);
    }
    let sliceGeneration = 0;
    async function showSlice(minute, time) {
      const generation = ++sliceGeneration;
      if (minute < 0 || minute >= index.minutes) return;
      const arrays = await Promise.all(index.spectra.map(loadSpectrum));
      if (generation !== sliceGeneration) return;
      const values = Float32Array.from(arrays.flatMap(a =>
        index.frequency_mhz.map((_, i) => a[i * index.minutes + minute])));
      const label = new Date(time * 1000).toISOString().slice(11, 16);
      fieldPanel('beata-plots', 'beata-plasma-slice', `Range-resolved spectrum · ${label} UTC`,
        index.frequency_mhz, index.spectra.map(spectrum => spectrum.range_km), values, {
          time: false, ylabel: 'Slant range / km', limits: [-6, 12], colormap: 'plasma',
          colorbarTitle: 'Relative power (dB)'
        });
    }
    const selection = async (time, frequency, spectrum) => {
      try {
        const minute = Math.floor((time - start) / 60);
        await showSlice(minute, time);
        const channel = index.frequency_mhz.reduce((best, x, i) =>
          Math.abs(x - frequency) < Math.abs(index.frequency_mhz[best] - frequency) ? i : best, 0);
        if (!calibrations.has(spectrum.calibration)) {
          calibrations.set(spectrum.calibration, binary(spectrum.calibration).catch(error => {
            calibrations.delete(spectrum.calibration);
            throw error;
          }));
        }
        const values = await calibrations.get(spectrum.calibration);
        const offset = 3 * (channel * index.minutes + minute);
        const [plasmaNe, ionNe, gain] = values.subarray(offset, offset + 3);
        if (!Number.isFinite(gain) || gain <= 0 || minute < 0 || minute >= index.minutes) {
          byId('beata-result').textContent = 'No calibration estimate at this time, frequency and range.';
          return;
        }
        const nominal = index.nominal_magic_constant;
        byId('beata-result').textContent =
          `${new Date(time * 1000).toISOString().slice(11, 16)} UTC · ${spectrum.range_km.toFixed(0)} km · ${index.frequency_mhz[channel].toFixed(3)} MHz\n` +
          `Plasma-line density ${plasmaNe.toExponential(3)} m⁻³ · ion-line density ${ionNe.toExponential(3)} m⁻³\n` +
          `Candidate magic constant ${(nominal * gain).toFixed(3)} · nominal ${nominal.toFixed(2)}\n` +
          'Candidate uses Bohm–Gross and finite-Debye ion-line power. Confirm the feature and frequency mapping before applying a correction.';
      } catch (error) {
        byId('beata-result').textContent = error.message;
      }
    };
    let request = 0;
    const showGate = async () => {
      const generation = ++request;
      const spectrum = index.spectra[Number(gate.value)];
      const values = await loadSpectrum(spectrum);
      if (generation !== request) return;
      const title = `Plasma spectrum · ${spectrum.range_km.toFixed(0)} km`;
      const options = {...common, ylabel: 'Frequency offset / MHz', colorbarTitle: 'Relative power (dB)',
        limits: [-6, 12], colorDomain: [-20, 30], colormap: 'plasma', pick: (t, f) => selection(t, f, spectrum)};
      fieldPanel('beata-plots', 'beata-spectrum', title, times, index.frequency_mhz, values, options);
      const yEdges = edges(index.frequency_mhz);
      plots[0] = renderField('beata-spectrum', values, index.minutes, index.frequency_mhz.length, {
        ...options, title, defaultLimits: options.limits, x_edges: xEdges, y_edges: yEdges,
        bounds: [...common.timeBounds, yEdges[0], yEdges.at(-1)]
      });
      redraw();
    };
    gate.value = '2';
    gate.addEventListener('change', () => showGate().catch(error => {status.textContent = error.message || String(error);}));
    await showGate();
  }
  status.textContent = '';
  parent.postMessage({type: 'ruisdap-ready'}, location.origin);
} catch (error) {
  status.textContent = error.message || String(error);
  parent.postMessage({type: 'ruisdap-error', message: error.message || String(error)}, location.origin);
}
