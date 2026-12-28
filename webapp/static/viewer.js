// Draws point sets: orthographic, with pan and zoom, and rotation in 3D.
// Uses WebGL, or a plain 2D canvas (slower for large sets) where WebGL is off.

const VERTEX = `
attribute vec3 position;
uniform mat3 rotation;
uniform vec2 scale, offset;
uniform mediump float size;  // shared with the fragment shader, so the same precision
varying float depth;
void main() {
  vec3 p = rotation * position;
  depth = clamp(p.z * 0.5, -1.0, 1.0);
  gl_Position = vec4(p.xy * scale + offset, -depth * 0.9, 1.0);
  gl_PointSize = size;
}`;

const FRAGMENT = `
precision mediump float;
uniform vec3 color, background;
uniform float shape, size, fade;
varying float depth;
void main() {
  vec2 q = abs(gl_PointCoord - 0.5) * size;
  float r = length(q), edge = size * 0.5;
  if (shape < 0.5 && r > edge) discard;                               // disc
  if (shape > 0.5 && shape < 1.5 && (r > edge || r < edge - max(1.5, size * 0.2))) discard;  // ring
  if (shape > 1.5 && min(q.x, q.y) > max(0.8, size * 0.09)) discard;  // plus
  // In 3D, farther points fade towards the background.
  gl_FragColor = vec4(mix(color, background, fade * (0.5 - 0.5 * depth)), 1.0);
}`;

export const DISC = 0, RING = 1, PLUS = 2;

const multiply = (a, b) => a.map((row) => b[0].map((_, j) => row.reduce((s, v, k) => s + v * b[k][j], 0)));
const turn = (dx, dy) => {
  const [cx, sx, cy, sy] = [Math.cos(dy), Math.sin(dy), Math.cos(dx), Math.sin(dx)];
  return multiply([[1, 0, 0], [0, cx, -sx], [0, sx, cx]], [[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]]);
};

export class Viewer {
  constructor(canvas) {
    this.canvas = canvas;
    this.layers = new Map();
    this.dim = 2;
    this.center = [0, 0, 0];
    this.radius = 1;
    this.gl = canvas.getContext('webgl', { antialias: true });
    if (this.gl) this.setUpWebGL(); else this.flat = canvas.getContext('2d');
    this.resetView();
    this.listen();
    new ResizeObserver(() => this.redraw()).observe(canvas);
    matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => this.redraw());
  }

  setUpWebGL() {
    const { gl } = this;
    const program = gl.createProgram();
    for (const [type, source] of [[gl.VERTEX_SHADER, VERTEX], [gl.FRAGMENT_SHADER, FRAGMENT]]) {
      const shader = gl.createShader(type);
      gl.shaderSource(shader, source);
      gl.compileShader(shader);
      gl.attachShader(program, shader);
    }
    gl.linkProgram(program);
    if (!gl.getProgramParameter(program, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(program));
    gl.useProgram(program);
    gl.enableVertexAttribArray(gl.getAttribLocation(program, 'position'));
    this.position = gl.getAttribLocation(program, 'position');
    this.uniform = (name) => gl.getUniformLocation(program, name);
  }

  // Centers the view on these point sets (arrays of points).
  fit(clouds) {
    const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
    for (const cloud of clouds) for (const p of cloud) for (let k = 0; k < 3; ++k) {
      const v = p[k] ?? 0;
      if (v < lo[k]) lo[k] = v;
      if (v > hi[k]) hi[k] = v;
    }
    this.dim = Math.max(...clouds.map((c) => c[0].length));
    this.center = lo.map((v, k) => (v + hi[k]) / 2);
    this.half = lo.map((v, k) => (hi[k] - v) / 2);
    this.radius = Math.hypot(...this.half) || 1;
    this.resetView();
  }

  resetView() {
    this.rotation = this.dim === 3 ? turn(-0.45, 0.3) : [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
    this.zoom = 1;
    this.pan = [0, 0];  // in units of half the canvas's shorter side
    this.redraw();
  }

  setLayer(name, points, style) {
    const { gl } = this;
    let layer = this.layers.get(name);
    if (!layer) this.layers.set(name, layer = { buffer: gl?.createBuffer(), visible: true });
    Object.assign(layer, style);
    const data = new Float32Array(points.length * 3);
    for (let i = 0; i < points.length; ++i) for (let k = 0; k < 3; ++k) {
      data[3 * i + k] = ((points[i][k] ?? 0) - this.center[k]) / this.radius;
    }
    layer.count = points.length;
    if (gl) {
      gl.bindBuffer(gl.ARRAY_BUFFER, layer.buffer);
      gl.bufferData(gl.ARRAY_BUFFER, data, gl.DYNAMIC_DRAW);
    } else {
      layer.data = data;
    }
    this.redraw();
  }

  show(name, visible) {
    const layer = this.layers.get(name);
    if (layer) layer.visible = visible;
    this.redraw();
  }

  redraw() {
    this.pending ??= requestAnimationFrame(() => this.draw());
  }

  color(name) {
    const hex = getComputedStyle(document.documentElement).getPropertyValue(name).trim();
    return [1, 3, 5].map((i) => parseInt(hex.slice(i, i + 2), 16) / 255);
  }

  draw() {
    this.pending = undefined;
    const { gl, canvas } = this;
    const ratio = devicePixelRatio || 1;
    const width = Math.round(canvas.clientWidth * ratio), height = Math.round(canvas.clientHeight * ratio);
    if (canvas.width !== width || canvas.height !== height) Object.assign(canvas, { width, height });
    const background = this.color('--view');
    // 2D fits the bounding box, 3D the bounding sphere (so turning never clips).
    const short = Math.min(width, height) || 1;
    let fitted = 0.86;
    if (this.dim === 2 && this.half) {
      const [x, y] = this.half.map((v) => v / this.radius);
      fitted *= Math.min(width / short / (x || 1e-9), height / short / (y || 1e-9));
    }
    const s = fitted * this.zoom;
    this.unit = short / 2 / ratio;  // CSS pixels per pan unit
    if (!gl) return this.drawFlat(width, height, s * short / 2, short / 2, ratio, background);
    gl.viewport(0, 0, width, height);
    gl.clearColor(...background, 1);
    gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    if (this.dim === 3) gl.enable(gl.DEPTH_TEST); else gl.disable(gl.DEPTH_TEST);
    const u = this.uniform, r = this.rotation;
    gl.uniformMatrix3fv(u('rotation'), false, [0, 1, 2].flatMap((j) => [0, 1, 2].map((i) => r[i][j])));
    gl.uniform2f(u('scale'), s * short / width, s * short / height);
    gl.uniform2f(u('offset'), this.pan[0] * short / width, this.pan[1] * short / height);
    gl.uniform3f(u('background'), ...background);
    gl.uniform1f(u('fade'), this.dim === 3 ? 0.55 : 0);
    for (const layer of this.layers.values()) {
      if (!layer.visible || !layer.count) continue;
      gl.bindBuffer(gl.ARRAY_BUFFER, layer.buffer);
      gl.vertexAttribPointer(this.position, 3, gl.FLOAT, false, 0, 0);
      gl.uniform3f(u('color'), ...this.color(layer.color));
      gl.uniform1f(u('shape'), layer.shape);
      gl.uniform1f(u('size'), layer.size * ratio);
      gl.drawArrays(gl.POINTS, 0, layer.count);
    }
  }

  // The same picture on a 2D canvas: points are drawn from far to near.
  drawFlat(width, height, scale, panScale, ratio, background) {
    const { flat, rotation: r } = this;
    const css = (c) => `rgb(${c.map((v) => Math.round(v * 255)).join(' ')})`;
    flat.fillStyle = css(background);
    flat.fillRect(0, 0, width, height);
    const x0 = width / 2 + this.pan[0] * panScale, y0 = height / 2 - this.pan[1] * panScale;
    const steps = this.dim === 3 ? 32 : 1;  // depth slices, each in one shade
    const slices = Array.from({ length: steps }, () => []);
    for (const layer of this.layers.values()) {
      if (!layer.visible || !layer.count) continue;
      const parts = Array.from({ length: steps }, () => []);
      for (let i = 0; i < layer.data.length; i += 3) {
        const x = layer.data[i], y = layer.data[i + 1], z = layer.data[i + 2];
        const depth = (r[2][0] * x + r[2][1] * y + r[2][2] * z) * 0.25 + 0.5;
        parts[Math.min(steps - 1, Math.max(0, Math.floor(depth * steps)))].push(
          x0 + scale * (r[0][0] * x + r[0][1] * y + r[0][2] * z),
          y0 - scale * (r[1][0] * x + r[1][1] * y + r[1][2] * z));
      }
      const color = this.color(layer.color);
      parts.forEach((points, k) => {
        const fade = steps > 1 ? 0.55 * (1 - (k + 0.5) / steps) : 0;
        if (points.length) slices[k].push({ layer, points, color: css(color.map((v, j) => v + fade * (background[j] - v))) });
      });
    }
    for (const { layer, points, color } of slices.flat()) {
      const size = layer.size * ratio, half = size / 2;
      flat.fillStyle = flat.strokeStyle = color;
      if (size <= 6 * ratio && layer.shape === DISC) {  // too small for the shape to show
        for (let i = 0; i < points.length; i += 2) flat.fillRect(points[i] - half, points[i + 1] - half, size, size);
        continue;
      }
      const line = layer.shape === RING ? Math.max(1.5, size * 0.2) : Math.max(1.6, size * 0.18);
      flat.lineWidth = line;
      flat.beginPath();
      for (let i = 0; i < points.length; i += 2) {
        const x = points[i], y = points[i + 1];
        if (layer.shape === PLUS) {
          flat.moveTo(x - half, y); flat.lineTo(x + half, y);
          flat.moveTo(x, y - half); flat.lineTo(x, y + half);
        } else {
          const radius = layer.shape === RING ? half - line / 2 : half;
          flat.moveTo(x + radius, y);
          flat.arc(x, y, radius, 0, 2 * Math.PI);
        }
      }
      if (layer.shape === DISC) flat.fill(); else flat.stroke();
    }
  }

  listen() {
    const { canvas } = this;
    const move = (dx, dy, panning) => {
      if (this.dim === 3 && !panning) {
        this.rotation = multiply(turn(dx * 0.008, dy * 0.008), this.rotation);
      } else {
        this.pan = [this.pan[0] + dx / this.unit, this.pan[1] - dy / this.unit];
      }
      this.redraw();
    };
    const zoomBy = (factor, x = 0, y = 0) => {
      const zoom = Math.min(200, Math.max(0.1, this.zoom * factor));
      const f = zoom / this.zoom;
      this.pan = [x - (x - this.pan[0]) * f, y - (y - this.pan[1]) * f];  // keep (x, y) in place
      this.zoom = zoom;
      this.redraw();
    };
    canvas.addEventListener('pointerdown', (e) => canvas.setPointerCapture(e.pointerId));
    canvas.addEventListener('pointermove', (e) => {
      if (canvas.hasPointerCapture(e.pointerId)) move(e.movementX, e.movementY, e.shiftKey || e.buttons & 2);
    });
    canvas.addEventListener('contextmenu', (e) => e.preventDefault());
    canvas.addEventListener('wheel', (e) => {
      e.preventDefault();
      const box = canvas.getBoundingClientRect();
      zoomBy(Math.exp(-e.deltaY * (e.deltaMode ? 0.03 : 0.0015)),
        (e.clientX - box.left - box.width / 2) / this.unit, (box.top + box.height / 2 - e.clientY) / this.unit);
    }, { passive: false });
    canvas.addEventListener('keydown', (e) => {
      const arrow = { ArrowLeft: [-20, 0], ArrowRight: [20, 0], ArrowUp: [0, -20], ArrowDown: [0, 20] }[e.key];
      if (arrow) move(...arrow, e.shiftKey);
      else if (e.key === '+' || e.key === '=') zoomBy(1.2);
      else if (e.key === '-') zoomBy(1 / 1.2);
      else return;
      e.preventDefault();
    });
  }
}
