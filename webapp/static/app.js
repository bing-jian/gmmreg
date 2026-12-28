import { DISC, PLUS, RING, Viewer } from './viewer.js';

const $ = (id) => document.getElementById(id);
const state = {
  model: null, scene: null, control: null,  // {name, points}
  levels: [],
  job: null,       // id of the running job
  result: null,    // {transformed, control, matrix, ...} of the last run on these points
  animation: 0,
};
let viewer = null;

// ── Server ──────────────────────────────────────────────────────────────────

async function api(path, options) {
  let response;
  try {
    response = await fetch(path, options);
  } catch {
    throw new Error('Cannot reach the server. Is webapp/server.py still running?');
  }
  const reply = await response.json();
  if (!response.ok) throw new Error(reply.error);
  return reply;
}

function say(text, isError = false) {
  $('message').textContent = text;
  $('message').className = isError ? 'error' : '';
}

const attempt = (f) => async (...args) => {
  try { await f(...args); } catch (e) { say(e.message, true); }
};

// ── Point sets ──────────────────────────────────────────────────────────────

const dimOf = (cloud) => cloud.points[0].length;
const markerSize = (n) => (n < 600 ? 9 : n < 3000 ? 5 : 3);

function pointsChanged() {
  cancelAnimationFrame(state.animation);
  $('play').textContent = 'Play';
  state.result = null;
  $('result').hidden = true;
  for (const name of ['model', 'scene']) {
    const cloud = state[name];
    $(`${name}-info`).textContent = cloud
      ? `${cloud.name}, ${cloud.points.length.toLocaleString()} points, ${dimOf(cloud)}D` : 'None';
  }
  const option = $('control-points-option');
  option.hidden = option.disabled = !state.control;
  if (state.control) option.textContent = `${state.control.name} (${state.control.points.length} points)`;
  if (!state.control && $('control').value !== 'grid') $('control').value = 'model';
  if (state.model && state.scene && viewer) {
    viewer.fit([state.model.points, state.scene.points]);
    drawScene();
    drawModel(state.model.points);
    drawControl();
    $('view-help').textContent = viewer.dim === 3
      ? 'Drag to turn, Shift-drag to move, scroll to zoom' : 'Drag to move, scroll to zoom';
  }
  updateForm();
}

function drawScene() {
  const { points } = state.scene;
  viewer.setLayer('scene', points, { color: '--scene', shape: DISC, size: markerSize(points.length) * 0.75 });
}

function drawModel(points) {
  const size = markerSize(points.length);
  viewer.setLayer('model', points, { color: '--model', shape: size > 6 ? RING : DISC, size: size > 6 ? size + 2 : size });
}

// The control points in use, where the browser knows them: a grid is made by
// the server, so it appears with the result.
function drawControl() {
  if (!viewer) return;
  const kind = $('control').value;
  const points = $('method').value === 'rigid' ? [] : state.result?.control
    ?? (kind === 'points' ? state.control?.points : null) ?? [];
  viewer.setLayer('control', points, { color: '--control', shape: PLUS, size: 11 });
  $('show-control-row').hidden = !points.length;
  viewer.show('control', $('show-control').checked);
}

const openFile = (name) => attempt(async (event) => {
  const [file] = event.target.files;
  event.target.value = '';  // so the same file can be opened again
  if (!file) return;
  say(`Reading ${file.name}…`);
  const cloud = await api(`api/parse?name=${encodeURIComponent(file.name)}`, { method: 'POST', body: file });
  stopJob();
  state[name] = cloud;
  if (name === 'control') {
    pointsChanged();
    $('control').value = 'points';
    drawControl();
    updateForm();
  } else {
    if (name === 'model') state.control = null;  // they belonged to the old model
    $('example').value = '';
    pointsChanged();
  }
  if (!mismatch()) say('');
});

const loadExample = attempt(async () => {
  const id = $('example').value;
  if (!id) return;
  stopJob();
  const example = await api(`api/examples/${id}`);
  if ($('example').value !== id) return;  // another was picked meanwhile
  Object.assign(state, { model: example.model, scene: example.scene, control: example.control });
  $('method').value = example.method;
  $('normalize').checked = Boolean(example.options.normalize);
  state.levels = example.options.levels;
  $('control').value = example.control ? 'points' : 'model';
  renderLevels();
  say('');
  pointsChanged();
  if (example.control) {  // the option was enabled only now
    $('control').value = 'points';
    drawControl();
    updateForm();
  }
});

function mismatch() {
  if (!state.model || !state.scene || dimOf(state.model) === dimOf(state.scene)) return false;
  say(`The model is ${dimOf(state.model)}D but the scene is ${dimOf(state.scene)}D. Open a matching file.`, true);
  return true;
}

// ── Settings ────────────────────────────────────────────────────────────────

function updateForm() {
  const method = $('method').value;
  const em = method.startsWith('em_'), rigid = method === 'rigid';
  $('opt-settings').hidden = em;
  $('em-settings').hidden = !em;
  $('control-row').hidden = rigid;
  $('grid-row').hidden = $('control').value !== 'grid';
  for (const [selector, visible] of [['.nonrigid', !rigid], ['.tps', method.startsWith('tps_')],
    ['.grbf', method.startsWith('grbf_')], ['.em-grbf', method === 'em_grbf']]) {
    for (const element of document.querySelectorAll(selector)) element.hidden = !visible;
  }
  $('sigma-hint').textContent = $('normalize').checked
    ? 'Runs from coarse to fine. Sigma is relative to the size of the shape.'
    : 'Runs from coarse to fine. Sigma is in the units of your data.';
  $('run').disabled = !state.model || !state.scene || dimOf(state.model) !== dimOf(state.scene);
}

function renderLevels() {
  const field = (level, key, label, cls = '') => {
    const cell = document.createElement('td');
    cell.className = cls;
    const input = document.createElement('input');
    input.setAttribute('aria-label', label);
    if (key === 'fix_affine') {
      input.type = 'checkbox';
      input.checked = Boolean(level[key]);
      input.onchange = () => { level[key] = Number(input.checked); };
    } else {
      input.type = 'number';
      input.step = 'any';
      input.value = level[key] ?? '';
      input.oninput = () => { level[key] = input.value === '' ? null : Number(input.value); };
    }
    cell.append(input);
    return cell;
  };
  $('levels').replaceChildren(...state.levels.map((level, i) => {
    const row = document.createElement('tr');
    const last = document.createElement('td');
    const remove = document.createElement('button');
    remove.type = 'button';
    remove.textContent = '×';
    remove.setAttribute('aria-label', `Remove level ${i + 1}`);
    remove.disabled = state.levels.length === 1;
    remove.onclick = () => { state.levels.splice(i, 1); renderLevels(); };
    last.append(remove);
    row.append(field(level, 'sigma', `Sigma, level ${i + 1}`),
      field(level, 'lambda', `Lambda, level ${i + 1}`, 'nonrigid'),
      field(level, 'max_function_evals', `Max evaluations, level ${i + 1}`),
      field(level, 'fix_affine', `Fix affine, level ${i + 1}`, 'tps'), last);
    return row;
  }));
  $('add-level').disabled = state.levels.length >= 10;
  updateForm();
}

function options() {
  const number = (id) => ($(id).value === '' ? null : Number($(id).value));
  const common = { normalize: Number($('normalize').checked) };
  if (!$('method').value.startsWith('em_')) return { ...common, levels: state.levels, beta: number('beta') };
  const em = { ...common, outliers: Number($('em-outliers').checked) };
  for (const key of ['sigma', 'beta', 'lambda', 'anneal', 'max_iter', 'max_em_iter']) em[key] = number(`em-${key}`);
  return em;
}

function control() {
  const type = $('control').value;
  if (type === 'grid') return { type, per_axis: Number($('per-axis').value) };
  if (type === 'points') return { type, points: state.control.points };
  return { type: 'model' };
}

// ── Running ─────────────────────────────────────────────────────────────────

function setRunning(id) {
  state.job = id;
  $('run').hidden = id !== null;
  $('cancel').hidden = id === null;
}

// Forgets the running job, if any, and asks the server to stop it.
function stopJob() {
  const id = state.job;
  if (id === null) return;
  setRunning(null);
  if (id) api(`api/jobs/${id}`, { method: 'DELETE' }).catch(() => {});
}

const run = attempt(async (event) => {
  event.preventDefault();
  if ($('run').disabled || state.job !== null || mismatch()) return;
  setRunning('');  // submitted, but no id yet
  let id = null;
  try {
    say('Registering…');
    const started = performance.now();
    ({ id } = await api('api/jobs', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({
        method: $('method').value, options: options(), control: control(),
        model: state.model.points, scene: state.scene.points,
      }),
    }));
    if (state.job !== '') {  // cancelled meanwhile
      api(`api/jobs/${id}`, { method: 'DELETE' }).catch(() => {});
      return;
    }
    setRunning(id);
    for (let wait = 100; ; wait = Math.min(wait * 1.3, 1000)) {
      await new Promise((resolve) => { setTimeout(resolve, wait); });
      const job = await api(`api/jobs/${id}`);
      if (state.job !== id) return;
      if (job.state === 'done') {
        say('');
        showResult(id, job);
        return;
      }
      if (job.state === 'cancelled') return say('Cancelled.');
      if (job.state === 'failed') {
        const lines = job.log.trim().split('\n').slice(-3).join('\n');
        throw new Error(lines ? `${job.error} It printed: ${lines}` : job.error);
      }
      say(`${job.state === 'queued' ? 'Waiting for another registration' : 'Registering'}… ${Math.round((performance.now() - started) / 1000)} s`);
    }
  } finally {
    if (state.job === id || (state.job === '' && id === null)) setRunning(null);
  }
});

// ── Result ──────────────────────────────────────────────────────────────────

// Median distance from (up to 1000 of) the points to their nearest scene point.
function medianDistance(points, scene) {
  const step = Math.max(1, points.length / 1000);
  const distances = [];
  for (let i = 0; i < points.length; i += step) {
    const p = points[Math.floor(i)];
    let best = Infinity;
    for (const q of scene) {
      const x = p[0] - q[0], y = p[1] - q[1], z = p.length > 2 ? p[2] - q[2] : 0;
      const d = x * x + y * y + z * z;
      if (d < best) best = d;
    }
    distances.push(Math.sqrt(best));
  }
  distances.sort((a, b) => a - b);
  return distances[distances.length >> 1];
}

// Unit quaternion [w, x, y, z] of the rotation part of a rigid matrix (2D or 3D).
function quaternion(m) {
  if (m.length === 3) {
    const half = Math.atan2(m[1][0], m[0][0]) / 2;
    return [Math.cos(half), 0, 0, Math.sin(half)];
  }
  const q = [1 + m[0][0] + m[1][1] + m[2][2], 1 + m[0][0] - m[1][1] - m[2][2],
    1 - m[0][0] + m[1][1] - m[2][2], 1 - m[0][0] - m[1][1] + m[2][2]].map((v) => Math.sqrt(Math.max(0, v)) / 2);
  const k = q.indexOf(Math.max(...q)), f = 1 / (4 * q[k]);  // divide by the largest
  const [wx, wy, wz] = [m[2][1] - m[1][2], m[0][2] - m[2][0], m[1][0] - m[0][1]];
  const [xy, xz, yz] = [m[0][1] + m[1][0], m[0][2] + m[2][0], m[1][2] + m[2][1]];
  const r = [[q[0], wx * f, wy * f, wz * f], [wx * f, q[1], xy * f, xz * f],
    [wy * f, xy * f, q[2], yz * f], [wz * f, xz * f, yz * f, q[3]]][k];
  return r[0] < 0 ? r.map((v) => -v) : r;
}

function rotationAngle(q) {
  return 2 * Math.atan2(Math.hypot(q[1], q[2], q[3]), q[0]);
}

// The model at t in [0, 1] between its start and its registered position:
// turning about the centroid if rigid, otherwise along straight lines.
function between(t) {
  const start = state.model.points, end = state.result.transformed;
  if (t <= 0) return start;
  if (t >= 1) return end;
  if (!state.result.matrix) return start.map((p, i) => p.map((v, k) => v + t * (end[i][k] - v)));
  const q = quaternion(state.result.matrix);
  const angle = t * rotationAngle(q), norm = Math.hypot(q[1], q[2], q[3]) || 1;
  const [x, y, z] = [q[1] / norm, q[2] / norm, q[3] / norm];
  const c = Math.cos(angle), s = Math.sin(angle), d = 1 - c;
  const R = [[c + x * x * d, x * y * d - z * s, x * z * d + y * s],
    [y * x * d + z * s, c + y * y * d, y * z * d - x * s],
    [z * x * d - y * s, z * y * d + x * s, c + z * z * d]];
  const { from, to } = state.result;
  return start.map((p) => p.map((_, i) => {
    let v = from[i] + t * (to[i] - from[i]);
    for (let j = 0; j < p.length; ++j) v += R[i][j] * (p[j] - from[j]);
    return v;
  }));
}

const centroid = (points) => points[0].map((_, k) => points.reduce((s, p) => s + p[k], 0) / points.length);

function showResult(id, job) {
  const result = state.result = job.result;
  result.from = centroid(state.model.points);
  result.to = centroid(result.transformed);
  const digits = (v) => Number(v.toPrecision(3)).toString();
  const before = medianDistance(state.model.points, state.scene.points);
  const after = medianDistance(result.transformed, state.scene.points);
  const stats = [
    ['Median distance to nearest scene point', `${digits(before)} before, ${digits(after)} after`],
    ['Registration time', result.elapsed_ms < 1000 ? `${digits(result.elapsed_ms)} ms` : `${(result.elapsed_ms / 1000).toFixed(1)} s`],
  ];
  if (result.matrix) stats.push(['Rotation', `${(rotationAngle(quaternion(result.matrix)) * 180 / Math.PI).toFixed(1)}°`]);
  $('stats').replaceChildren(...stats.map(([name, value]) => {
    const group = document.createElement('div');
    const dt = document.createElement('dt'), dd = document.createElement('dd');
    dt.textContent = name;
    dd.textContent = value;
    group.append(dt, dd);
    return group;
  }));
  $('log').textContent = job.log;
  $('archive').href = `api/jobs/${id}/archive.zip`;
  $('result').hidden = false;
  drawControl();
  play();
}

function setProgress(t) {
  $('progress').value = t;
  if (viewer) drawModel(between(t));
}

function play() {
  cancelAnimationFrame(state.animation);
  if (matchMedia('(prefers-reduced-motion: reduce)').matches) return setProgress(1);
  $('play').textContent = 'Pause';
  let from = Number($('progress').value);
  if (from >= 1) from = 0;
  const start = performance.now();
  const step = (now) => {
    const t = Math.min(1, from + Math.max(0, now - start) / 1600);
    setProgress(t);
    if (t < 1) state.animation = requestAnimationFrame(step);
    else $('play').textContent = 'Play';
  };
  state.animation = requestAnimationFrame(step);
}

function pause() {
  cancelAnimationFrame(state.animation);
  $('play').textContent = 'Play';
}

function save(blob, name) {
  const link = document.createElement('a');
  link.href = URL.createObjectURL(blob);
  link.download = name;
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 10000);
}

// ── Start ───────────────────────────────────────────────────────────────────

$('panel').addEventListener('submit', run);
$('cancel').onclick = () => { stopJob(); say('Cancelled.'); };
$('example').onchange = loadExample;
for (const name of ['model', 'scene', 'control']) $(`${name}-file`).onchange = openFile(name);
$('swap').onclick = () => {
  stopJob();
  [state.model, state.scene] = [state.scene, state.model];
  state.control = null;
  $('example').value = '';
  say('');
  pointsChanged();
  mismatch();
};
$('method').onchange = $('control').onchange = () => { updateForm(); drawControl(); };
$('normalize').onchange = updateForm;
$('add-level').onclick = () => {
  const last = state.levels[state.levels.length - 1];
  state.levels.push({ ...last, sigma: last.sigma ? Number((last.sigma / 2).toPrecision(3)) : last.sigma });
  renderLevels();
};
$('progress').oninput = () => { pause(); setProgress(Number($('progress').value)); };
$('play').onclick = () => ($('play').textContent === 'Pause' ? pause() : play());
for (const name of ['model', 'scene', 'control']) {
  $(`show-${name}`).onchange = () => viewer?.show(name, $(`show-${name}`).checked);
}
$('reset-view').onclick = () => viewer?.resetView();
$('save-image').onclick = () => {
  if (!viewer) return;
  viewer.draw();  // WebGL keeps the image only until the frame ends
  $('canvas').toBlob((blob) => save(blob, 'registration.png'));
};
$('save-points').onclick = () => save(
  new Blob([state.result.transformed.map((p) => `${p.join(' ')}\n`).join('')], { type: 'text/plain' }),
  'transformed_model.txt');

await attempt(async () => {
  try {
    viewer = new Viewer($('canvas'));
  } catch (e) {
    $('view-help').textContent = e.message;
  }
  const info = await api('api/info');
  $('server-error').textContent = info.error ?? '';
  $('server-error').hidden = !info.error;
  $('example').append(new Option('Your own files', ''), ...info.examples.map((e) => new Option(e.label, e.id)));
  $('example').value = info.examples[0].id;
  await loadExample();
})();
