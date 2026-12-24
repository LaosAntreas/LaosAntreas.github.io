// Draws the solver in sim-worker.js as a grid of characters behind the page.
// The parameters are fixed. Visitors can only stir the fluid: move to drag it, hold to add noise.
const RAMP = " .'`^\",:;Il!i><~+_-?][}{1)(|\\/tfjrxnuvczXYUJCLQ0OZmwqpdbkhao*#MW&8%B@$";
const CFG = { size: 14, exposure: 1.08, gamma: 1.25, eddies: 2, speed: 0.5, brush: 0.4 };
const SIM = { nu: 10 ** -3.05, eps: 1, kf: 5, alpha: 0.15, stream: 2 /* shear */, U: 3, sx: 0.1, sy: 0.5, sR: 0.07 };
const FRAME_MS = 1000 / 30;

const canvas = document.getElementById('turbulence');
const ctx = canvas.getContext('2d');
const still = matchMedia('(prefers-reduced-motion: reduce)').matches;
const worker = new Worker(new URL('./sim-worker.js', import.meta.url), { type: 'module' });

let Nx = 0, Ny = 0, latest = null, inflight = false, rms = 0;
let FONT = '', adv = 8, lh = 16, cols = 0, rows = 0, x0 = 0, y0 = 0, W = 0, H = 0, dpr = 1;
let glyphs = 2, codes, dither, sx0, sx1, swx, sy0, sy1, swy;
const lut = new Uint16Array(256);

worker.onmessage = ({ data }) => {
  if (data.type !== 'frame' || data.Nx !== Nx || data.Ny !== Ny) return;
  latest = data; inflight = false;
  rms = rms ? rms * 0.85 + data.rms * 0.15 : data.rms;
  if (still) { draw(); worker.postMessage({ type: 'pause', paused: true }); }
};

// Order the glyphs by how much ink each one puts in its cell.
function buildRamp() {
  const cw = Math.ceil(adv * dpr), ch = Math.ceil(lh * dpr);
  const oc = document.createElement('canvas'); oc.width = cw; oc.height = ch;
  const o = oc.getContext('2d', { willReadFrequently: true });
  const cov = [{ c: ' ', v: 0 }];
  for (const c of new Set(RAMP.replace(/ /g, ''))) {
    o.setTransform(1, 0, 0, 1, 0, 0); o.clearRect(0, 0, cw, ch); o.setTransform(dpr, 0, 0, dpr, 0, 0);
    o.font = FONT; o.textBaseline = 'middle'; o.fillText(c, 0, lh / 2);
    const d = o.getImageData(0, 0, cw, ch).data; let s = 0;
    for (let i = 3; i < d.length; i += 4) s += d[i];
    cov.push({ c, v: s / (255 * cw * ch) });
  }
  cov.sort((a, b) => a.v - b.v);
  glyphs = cov.length;
  const vmax = cov[glyphs - 1].v || 1;
  for (let i = 0; i < 256; i++) {
    const t = (i / 255) * vmax;
    lut[i] = cov.reduce((a, b) => (Math.abs(b.v - t) < Math.abs(a.v - t) ? b : a)).c.charCodeAt(0);
  }
}

function layout() {
  dpr = Math.min(2, devicePixelRatio || 1); W = innerWidth; H = innerHeight;
  canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
  FONT = `400 ${CFG.size}px "JetBrains Mono", ui-monospace, Menlo, Consolas, monospace`;
  ctx.font = FONT;
  adv = ctx.measureText('M'.repeat(100)).width / 100;
  lh = Math.round(CFG.size * 1.18);
  cols = Math.ceil(W / adv); rows = Math.ceil(H / lh);
  x0 = (W - cols * adv) / 2; y0 = Math.round((H - rows * lh) / 2);
  buildRamp();
  codes = new Uint16Array(cols * rows);
  dither = Float32Array.from(codes, (_, i) => ((52.9829189 * ((0.06711056 * (i % cols) + 0.00583715 * ((i / cols) | 0)) % 1)) % 1) - 0.5);

  let nx = 32; while (nx < cols * 1.2 / CFG.eddies && nx < 256) nx *= 2;
  const r = Math.round(Math.log2(W / H));
  const ny = Math.min(256, r >= 1 ? nx / 2 : r <= -1 ? nx * 2 : nx);
  if (nx !== Nx || ny !== Ny) {
    Nx = nx; Ny = ny; latest = null; inflight = false; rms = 0;
    worker.postMessage({ type: 'init', Nx, Ny, p: SIM, view: 'absw', speed: CFG.speed, paused: document.hidden });
    if (still) setTimeout(requestFrame, 1500); // let the flow develop, then freeze it
  }
  // bilinear sampling: cell centre → simulation grid
  sx0 = new Int32Array(cols); sx1 = new Int32Array(cols); swx = new Float32Array(cols);
  sy0 = new Int32Array(rows); sy1 = new Int32Array(rows); swy = new Float32Array(rows);
  for (let c = 0; c < cols; c++) { const f = (x0 + (c + 0.5) * adv) / W * Nx - 0.5, i = Math.floor(f); swx[c] = f - i; sx0[c] = (i + Nx) % Nx; sx1[c] = (i + 1 + Nx) % Nx; }
  for (let q = 0; q < rows; q++) { const f = (y0 + (q + 0.5) * lh) / H * Ny - 0.5, j = Math.floor(f); swy[q] = f - j; sy0[q] = ((j + Ny) % Ny) * Nx; sy1[q] = ((j + 1 + Ny) % Ny) * Nx; }
  if (latest) draw();
}

function requestFrame() { if (!inflight) { inflight = true; worker.postMessage({ type: 'frame' }); } }

function draw() {
  if (!latest) return;
  const f = latest.field, inv = 1 / (CFG.exposure * 3.2 * (rms || 1e-6)), amp = 1 / glyphs;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, W, H);
  ctx.font = FONT; ctx.textBaseline = 'middle'; ctx.fillStyle = '#e9e5d8';
  for (let r = 0; r < rows; r++) {
    const a = sy0[r], b = sy1[r], wy = swy[r], o = r * cols;
    for (let c = 0; c < cols; c++) {
      const i = sx0[c], j = sx1[c], wx = swx[c];
      const q = (1 - wy) * ((1 - wx) * f[a + i] + wx * f[a + j]) + wy * ((1 - wx) * f[b + i] + wx * f[b + j]);
      const v = Math.pow(Math.min(1, q * inv), CFG.gamma) + dither[o + c] * amp;
      codes[o + c] = lut[Math.max(0, Math.min(255, (v * 255) | 0))];
    }
    ctx.fillText(String.fromCharCode.apply(null, codes.subarray(o, o + cols)), x0, y0 + r * lh + lh / 2);
  }
}

// ───────── pointer stirs the fluid, including over text ─────────
const P = { x: 0, y: 0, vx: 0, vy: 0, t: 0, inside: false, held: 0 };
const release = () => { P.held = 0; };
const leave = () => { P.inside = false; release(); };
function move(x, y) {
  const t = performance.now(), dt = Math.max(1, t - P.t) / 1000;
  if (P.inside) { P.vx = 0.6 * P.vx + 0.4 * (x - P.x) / dt; P.vy = 0.6 * P.vy + 0.4 * (y - P.y) / dt; }
  else P.vx = P.vy = 0;
  P.x = x; P.y = y; P.t = t; P.inside = true;
}
function press(x, y, target) {
  if (!P.inside) P.vx = P.vy = 0;
  P.x = x; P.y = y; P.t = performance.now(); P.inside = true;
  // holding on text or a link keeps its normal meaning (select, click)
  if (!target.closest?.('.intro, .sheet')) P.held = performance.now();
}
if (!still) {
  const notTouch = (fn) => (e) => { if (e.pointerType !== 'touch') fn(e); };
  addEventListener('pointermove', notTouch((e) => move(e.clientX, e.clientY)), { passive: true });
  addEventListener('pointerdown', notTouch((e) => { if (e.button === 0) press(e.clientX, e.clientY, e.target); }));
  addEventListener('mousedown', (e) => { if (P.held) e.preventDefault(); }); // no text selection while stirring
  addEventListener('pointerup', release);
  addEventListener('pointercancel', notTouch(leave));
  document.documentElement.addEventListener('pointerleave', notTouch(leave));
  addEventListener('blur', release);
  // Touch events keep coming while the page scrolls (pointer events are cancelled), so a finger can do both.
  const finger = (fn) => (e) => { const f = e.touches[0]; fn(f.clientX, f.clientY, e.target); };
  addEventListener('touchstart', (e) => { if (e.touches.length === 1) { P.inside = false; finger(press)(e); } }, { passive: true });
  addEventListener('touchmove', finger(move), { passive: true });
  addEventListener('touchend', (e) => { if (!e.touches.length) leave(); });
  addEventListener('touchcancel', leave);
}
function sendPointer() {
  const t = performance.now(), moving = t - P.t < 80;
  if (!moving) { P.vx *= 0.64; P.vy *= 0.64; }
  worker.postMessage({ type: 'mouse', mouse: P.inside && (moving || P.held) ? {
    x: P.x / W * 2 * Math.PI, y: P.y / H * 2 * Math.PI * Ny / Nx,
    vx: P.vx / W * 2 * Math.PI, vy: P.vy / H * 2 * Math.PI * Ny / Nx,
    R: CFG.brush, push: moving ? 1 : 0, heat: P.held ? 3 + 9 * Math.min(1, (t - P.held) / 1500) : 0, calm: 0,
  } : null });
}

let last = 0;
function frame(now) {
  requestAnimationFrame(frame);
  if (now - last < FRAME_MS - 4) return;
  last = now;
  sendPointer(); draw(); requestFrame();
}

if (!still) document.addEventListener('visibilitychange', () => worker.postMessage({ type: 'pause', paused: document.hidden }));
let timer; addEventListener('resize', () => { clearTimeout(timer); timer = setTimeout(layout, 120); });

const font = document.fonts.load(`400 ${CFG.size}px "JetBrains Mono"`).catch(() => {});
Promise.race([font, new Promise((r) => setTimeout(r, 2500))]).then(() => { layout(); if (!still) requestAnimationFrame(frame); });
