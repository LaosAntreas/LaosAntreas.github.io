// Stochastically forced 2D Navier–Stokes (vorticity form), pseudo-spectral, periodic.
//   dω = [ −u·∇ω − αω − ν(−Δ/kc²)^4 ω + M(x,t) ] dt + σ dW_ring + σ_m(x) dW_local
//   dθ = [ −u·∇θ − G v − κ(−Δ/kc²)^4 θ ] dt          (passive dye, mean gradient G)
// Itô SDE with additive noise → Euler–Maruyama for the noise, Heun (RK2) for the drift,
// implicit integrating factor for the linear damping.

function makeFFT(n) {
  const levels = Math.log2(n) | 0;
  if (1 << levels !== n) throw new Error('pow2 only');
  const rev = new Uint32Array(n);
  for (let i = 0; i < n; i++) {
    let r = 0;
    for (let b = 0; b < levels; b++) r |= ((i >> b) & 1) << (levels - 1 - b);
    rev[i] = r;
  }
  const cos = new Float64Array(n / 2), sin = new Float64Array(n / 2);
  for (let i = 0; i < n / 2; i++) { cos[i] = Math.cos(2 * Math.PI * i / n); sin[i] = Math.sin(2 * Math.PI * i / n); }
  // contiguous, in place; sign=-1 forward, +1 inverse (unscaled)
  return function fft(re, im, off, sign) {
    for (let i = 0; i < n; i++) {
      const j = rev[i];
      if (j > i) {
        const a = off + i, b = off + j;
        let t = re[a]; re[a] = re[b]; re[b] = t;
        t = im[a]; im[a] = im[b]; im[b] = t;
      }
    }
    // size-2 butterflies
    for (let s = off, e = off + n; s < e; s += 2) {
      const ar = re[s], ai = im[s], br = re[s + 1], bi = im[s + 1];
      re[s] = ar + br; im[s] = ai + bi; re[s + 1] = ar - br; im[s + 1] = ai - bi;
    }
    for (let size = 4; size <= n; size <<= 1) {
      const half = size >> 1, step = n / size;
      for (let k = 0; k < half; k++) {
        const wr = cos[k * step], wi = sign * sin[k * step];
        for (let s = off + k, e = off + n; s < e; s += size) {
          const b = s + half;
          const xr = re[b] * wr - im[b] * wi, xi = re[b] * wi + im[b] * wr;
          re[b] = re[s] - xr; im[b] = im[s] - xi;
          re[s] += xr; im[s] += xi;
        }
      }
    }
  };
}

function gauss() {
  let u = 0, v = 0;
  while (u === 0) u = Math.random();
  v = Math.random();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}

class TurbulenceSDE {
  constructor(Nx, Ny) {
    this.Nx = Nx; this.Ny = Ny; const N = this.N = Nx * Ny;
    this.Lx = 2 * Math.PI; this.Ly = 2 * Math.PI * Ny / Nx; this.dx = this.Lx / Nx;
    this.fftX = makeFFT(Nx); this.fftY = makeFFT(Ny);
    const F = () => new Float64Array(N);
    this.kx = F(); this.ky = F(); this.k2 = F(); this.ik2 = F(); this.mask = new Uint8Array(N); this.neg = new Uint32Array(N);
    const kmaxX = Nx / 2, kmaxY = (Ny / 2) * (Nx / Ny);
    this.kc = (2 / 3) * Math.min(kmaxX, kmaxY);
    for (let j = 0; j < Ny; j++) for (let i = 0; i < Nx; i++) {
      const m = i < Nx / 2 ? i : i - Nx, n = j < Ny / 2 ? j : j - Ny;
      const id = j * Nx + i, kx = m, ky = n * (Nx / Ny);
      this.kx[id] = kx; this.ky[id] = ky; this.k2[id] = kx * kx + ky * ky;
      this.ik2[id] = id === 0 ? 0 : 1 / this.k2[id];
      this.mask[id] = (Math.abs(m) < (2 / 3) * kmaxX && Math.abs(n) < (2 / 3) * (Ny / 2)) ? 1 : 0;
      this.neg[id] = ((Ny - j) % Ny) * Nx + ((Nx - i) % Nx);
    }
    // state (spectral)
    this.wr = F(); this.wi = F(); this.tr = F(); this.ti = F();
    // work
    this.ar = F(); this.ai = F(); this.br = F(); this.bi = F(); this.cr = F(); this.ci = F();
    this.n1wr = F(); this.n1wi = F(); this.n1tr = F(); this.n1ti = F();
    this.n2wr = F(); this.n2wi = F(); this.n2tr = F(); this.n2ti = F();
    this.swr = F(); this.swi = F(); this.str = F(); this.sti = F();
    this.Lw = F(); this.Lt = F(); this.P = { wr: F(), wi: F(), tr: F(), ti: F() };
    this.xr = F(); this.xi = F();             // ring noise (spectral)
    // physical fields for display / mouse
    this.u = F(); this.v = F(); this.w = F(); this.th = F();
    this.Tr = F(); this.Ti = F();
    // params
    this.p = { eps: 1.0, kf: 14, dk: 1.5, alpha: 0.2, nuh: 30, G: 1.0, cfl: 0.3, dtMax: 0.02,
      nu: 0, stream: 0, U: 3, sx: 0.1, sy: 0.5, sR: 0.07 }; // stream: 0 off · 1 jet · 2 shear · 3 wake
    this.t = 0; this.dt = 0.002; this.havePrev = false; this.dye = true; this.umax = 1;
    this.mouse = null; // {x,y,vx,vy,R,push,heat,calm}
    this.buildRing();
    this.stats = { E: 0, Z: 0 };
  }

  buildRing() {
    const { kf, dk } = this.p; this.ring = [];
    for (let id = 0; id < this.N; id++) {
      const k = Math.sqrt(this.k2[id]);
      if (k > kf - dk && k < kf + dk && this.mask[id]) this.ring.push(id);
    }
    this.ringM = this.ring.length;
  }

  fft2(re, im, sign) {
    const { Nx, Ny, fftX, fftY, Tr, Ti } = this;
    for (let j = 0; j < Ny; j++) fftX(re, im, j * Nx, sign);
    // transpose → contiguous columns
    for (let j = 0; j < Ny; j++) { const r = j * Nx; for (let i = 0; i < Nx; i++) { const t = i * Ny + j; Tr[t] = re[r + i]; Ti[t] = im[r + i]; } }
    for (let i = 0; i < Nx; i++) fftY(Tr, Ti, i * Ny, sign);
    const s = sign > 0 ? 1 / this.N : 1;
    for (let i = 0; i < Nx; i++) { const c = i * Ny; for (let j = 0; j < Ny; j++) { const q = j * Nx + i; re[q] = Tr[c + j] * s; im[q] = Ti[c + j] * s; } }
  }

  // nonlinear terms for state (wr,wi,tr,ti) → out arrays; also fills physical u,v
  nonlinear(wr, wi, tr, ti, owr, owi, otr, oti, keepPhys) {
    const dye = this.dye;
    const { N, kx, ky, ik2, ar, ai, br, bi, cr, ci, mask } = this;
    // A = û + i v̂ ;  û = i ky ω̂/k², v̂ = −i kx ω̂/k²
    // B = ω̂x + i ω̂y ; ω̂x = i kx ω̂ , ω̂y = i ky ω̂
    // C = θ̂x + i θ̂y
    for (let q = 0; q < N; q++) {
      const s = ik2[q], Wr = wr[q], Wi = wi[q], Tr = tr[q], Ti = ti[q], KX = kx[q], KY = ky[q];
      const ur = -KY * Wi * s, ui = KY * Wr * s;      // i ky W s
      const vr = KX * Wi * s, vi = -KX * Wr * s;      // −i kx W s
      ar[q] = ur - vi; ai[q] = ui + vr;
      const xr = -KX * Wi, xi = KX * Wr, yr = -KY * Wi, yi = KY * Wr;
      br[q] = xr - yi; bi[q] = xi + yr;
      if (dye) {
        const txr = -KX * Ti, txi = KX * Tr, tyr = -KY * Ti, tyi = KY * Tr;
        cr[q] = txr - tyi; ci[q] = txi + tyr;
      }
    }
    this.fft2(ar, ai, 1); this.fft2(br, bi, 1); if (dye) this.fft2(cr, ci, 1);
    let um = 0;
    const U0 = this.p.stream === 3 ? this.p.U : 0;   // background stream (wake mode): u_total = u + U0 x̂
    for (let q = 0; q < N; q++) {
      const U = ar[q] + U0, V = ai[q];
      const nw = U * br[q] + V * bi[q];
      const nt = dye ? U * cr[q] + V * ci[q] : 0;
      const sp = U * U + V * V; if (sp > um) um = sp;
      if (keepPhys) { this.u[q] = U - U0; this.v[q] = V; }
      ar[q] = nw; ai[q] = nt;              // pack two real fields
    }
    this.umax = Math.sqrt(um);
    this.fft2(ar, ai, -1);
    const neg = this.neg, G = this.p.G;
    for (let q = 0; q < N; q++) {
      if (!mask[q]) { owr[q] = owi[q] = otr[q] = oti[q] = 0; continue; }
      const p = neg[q];
      const zr = ar[q], zi = ai[q], cr_ = ar[p], ci_ = -ai[p];
      // X = (Z + conj Z(-k))/2 ; Y = (Z − conj Z(-k))/(2i)
      const Xr = 0.5 * (zr + cr_), Xi = 0.5 * (zi + ci_);
      const Yr = 0.5 * (zi - ci_), Yi = -0.5 * (zr - cr_);
      owr[q] = -Xr; owi[q] = -Xi;
      // −G v̂ , v̂ = −i kx ω̂/k²  →  −G(−i kx W s) = i G kx W s
      const s = ik2[q], KX = kx[q];
      otr[q] = -Yr + (-G * KX * wi[q] * s);
      oti[q] = -Yi + (G * KX * wr[q] * s);
    }
  }

  // Constant stream, written as a body force f (physical, × dt) into ar (+= fx) / ai (+= fy).
  //  jet   : nozzle relaxes u → U x̂ inside a slot; fringe upstream relaxes u → 0 (quiet inflow)
  //  shear : Kolmogorov forcing f_x = F0 sin(2·2πy/Ly) — the shear layers go Kelvin–Helmholtz unstable
  //  wake  : background stream U x̂ past a cylinder (Brinkman penalisation u_total → 0 inside);
  //          fringe upstream relaxes the perturbation → 0 so the inflow stays clean
  streamForce(dt) {
    const P = this.p, { Nx, Ny, dx, Lx, Ly, ar, ai, u, v } = this;
    const U = P.U, xs = P.sx * Lx, ys = P.sy * Ly, hw = Math.max(2 * dx, P.sR * Ly);
    const pd = (a, L) => { a = a % L; if (a < -L / 2) a += L; else if (a > L / 2) a -= L; return a; };
    if (P.stream === 2) {
      const F0 = U * (P.alpha + 0.25), kk = 2 * 2 * Math.PI / Ly;
      for (let j = 0; j < Ny; j++) { const f = F0 * Math.sin(kk * j * dx) * dt, o = j * Nx; for (let i = 0; i < Nx; i++) ar[o + i] += f; }
      return;
    }
    const jet = P.stream === 1;
    const tauF = Math.max(0.12, 2.5 * dt), cF = dt / tauF;
    const xf = xs - (jet ? 0.08 : 0.14) * Lx, wf = 0.035 * Lx;           // fringe centre & width
    const tauS = Math.max(jet ? 0.02 : 0.01, 2.5 * dt), cS = dt / tauS;
    const ln = Math.max(2 * dx, 0.6 * hw), edge = 1.2 * dx;
    for (let i = 0; i < Nx; i++) {
      const X = i * dx, rxf = pd(X - xf, Lx) / wf, mfx = rxf * rxf < 9 ? Math.exp(-rxf * rxf) : 0;
      const rxs = pd(X - xs, Lx);
      for (let j = 0; j < Ny; j++) {
        const q = j * Nx + i, ry = pd(j * dx - ys, Ly);
        if (mfx > 0) { ar[q] += -u[q] * mfx * cF; ai[q] += -v[q] * mfx * cF; }
        if (jet) {
          const rx = rxs / ln; if (rx * rx > 9) continue;
          const m = Math.exp(-rx * rx) * 0.5 * (1 - Math.tanh((Math.abs(ry) - hw) / edge));
          if (m < 1e-4) continue;
          ar[q] += (U - u[q]) * m * cS; ai[q] += -v[q] * m * cS;
        } else {
          const r = Math.hypot(rxs, ry); if (r > hw + 4 * edge) continue;
          const chi = 0.5 * (1 - Math.tanh((r - hw) / edge));
          ar[q] += -(u[q] + U) * chi * cS; ai[q] += -v[q] * chi * cS;
        }
      }
    }
  }

  ringNoise() {
    const { xr, xi, ring, neg } = this; xr.fill(0); xi.fill(0);
    const c = Math.sqrt(2 * this.p.eps / Math.max(1, this.ringM)) * this.N;
    for (const id of ring) {
      const p = neg[id];
      if (p < id) continue; // handle each ± pair once
      const k = Math.sqrt(this.k2[id]);
      const a = c * k / Math.SQRT2;
      const gr = gauss() * a, gi = gauss() * a;
      xr[id] = gr; xi[id] = gi;
      if (p !== id) { xr[p] = gr; xi[p] = -gi; } else { xi[id] = 0; }
    }
  }

  // physical-space forcing (mouse + constant stream) → vorticity source in spectral space (already × dt)
  forceSource(dt) {
    const m = this.mouse, P = this.p;
    const { Nx, Ny, dx, N, ar, ai, br, bi, neg, kx, ky, mask } = this;
    const mouseOn = !!m && (m.push > 0 || m.heat > 0 || m.calm > 0);
    if (!mouseOn && !P.stream) return false;
    ar.fill(0); ai.fill(0); br.fill(0); bi.fill(0);
    let hasScalar = false;
    if (P.stream) this.streamForce(dt);
    if (mouseOn) {
    const R = m.R, r2max = 9 * R * R, ext = Math.ceil(3 * R / dx);
    const ci = Math.round(m.x / dx), cj = Math.round(m.y / dx);
    const tau = Math.max(m.tau, 2.5 * dt);
    let needNoise = m.heat > 0;
    if (needNoise) { // physical band-limited noise ξ(x) from a fresh ring draw
      this.ringNoise(); // overwrites xr/xi; fine — global noise is drawn after this
      for (let q = 0; q < N; q++) { this.cr[q] = this.xr[q]; this.ci[q] = this.xi[q]; }
      this.fft2(this.cr, this.ci, 1);
    }
    // normalise ξ so σ_m has the same meaning as global σ at the cursor
    const noiseScale = needNoise ? Math.sqrt(dt) * m.heat : 0;
    const U0 = P.stream === 3 ? P.U : 0;
    hasScalar = m.calm > 0 || needNoise;
    for (let dj = -ext; dj <= ext; dj++) for (let di = -ext; di <= ext; di++) {
      const i = ((ci + di) % Nx + Nx) % Nx, j = ((cj + dj) % Ny + Ny) % Ny;
      const rx = di * dx + (ci * dx - m.x), ry = dj * dx + (cj * dx - m.y);
      const r2 = rx * rx + ry * ry; if (r2 > r2max) continue;
      const g = Math.exp(-r2 / (R * R)), q = j * Nx + i;
      if (m.push > 0) {
        const f = m.push * g / tau * dt;
        ar[q] += (m.vx - this.u[q] - U0) * f; ai[q] += (m.vy - this.v[q]) * f;
      }
      let s = 0;
      if (m.calm > 0) s += -Math.min(0.9, m.calm * dt) * g * this.w[q];
      if (needNoise) s += noiseScale * g * this.cr[q];
      br[q] = s;
    }
    }
    this.fft2(ar, ai, -1); if (hasScalar) this.fft2(br, bi, -1);
    const sr = this.swr, si = this.swi;
    for (let q = 0; q < N; q++) {
      if (!mask[q]) { sr[q] = si[q] = 0; continue; }
      const p = neg[q], zr = ar[q], zi = ai[q], cr_ = ar[p], ci_ = -ai[p];
      const Fxr = 0.5 * (zr + cr_), Fxi = 0.5 * (zi + ci_);
      const Fyr = 0.5 * (zi - ci_), Fyi = -0.5 * (zr - cr_);
      // curl = i kx Fy − i ky Fx
      sr[q] = -kx[q] * Fyi + ky[q] * Fxi + br[q];
      si[q] = kx[q] * Fyr - ky[q] * Fxr + bi[q];
    }
    return true;
  }

  // IMEX: variable-step AB2 for advection, implicit damping, Euler–Maruyama noise
  step() {
    const p = this.p, N = this.N;
    const dtPrev = this.dt;
    const dt = this.dt = Math.min(p.dtMax, p.cfl * this.dx / Math.max(1e-6, this.umax), dtPrev * 1.5);
    const { wr, wi, tr, ti, k2, Lw, Lt } = this;
    // swap N buffers: n1 = current, n2 = previous
    let t;
    t = this.n2wr; this.n2wr = this.n1wr; this.n1wr = t; t = this.n2wi; this.n2wi = this.n1wi; this.n1wi = t;
    t = this.n2tr; this.n2tr = this.n1tr; this.n1tr = t; t = this.n2ti; this.n2ti = this.n1ti; this.n1ti = t;
    const { n1wr, n1wi, n1tr, n1ti, n2wr, n2wi, n2tr, n2ti } = this;
    this.nonlinear(wr, wi, tr, ti, n1wr, n1wi, n1tr, n1ti, true);
    const hasMouse = this.forceSource(dt);
    const msr = this.swr, msi = this.swi;
    const r = this.havePrev ? dt / dtPrev : 0, c1 = 1 + 0.5 * r, c2 = -0.5 * r;
    this.havePrev = true;
    this.ringNoise();
    const sq = Math.sqrt(dt), xr = this.xr, xi = this.xi, kc2 = this.kc * this.kc, dye = this.dye;
    for (let q = 0; q < N; q++) {
      const kk = k2[q] / kc2, h2 = kk * kk, h = h2 * h2;
      const lw = 1 / (1 + dt * (p.alpha + p.nu * k2[q] + p.nuh * h));   // drag + Newtonian ν∇² + hyperviscosity
      let a = (wr[q] + dt * (c1 * n1wr[q] + c2 * n2wr[q])) * lw + sq * xr[q];
      let b = (wi[q] + dt * (c1 * n1wi[q] + c2 * n2wi[q])) * lw + sq * xi[q];
      if (hasMouse) { a += msr[q]; b += msi[q]; }
      wr[q] = a; wi[q] = b;
      if (dye) {
        const lt = 1 / (1 + dt * (p.nu * k2[q] + p.nuh * h));              // Schmidt number 1
        tr[q] = (tr[q] + dt * (c1 * n1tr[q] + c2 * n2tr[q])) * lt;
        ti[q] = (ti[q] + dt * (c1 * n1ti[q] + c2 * n2ti[q])) * lt;
      }
    }
    wr[0] = wi[0] = tr[0] = ti[0] = 0;
    this.t += dt;
  }

  // physical ω and θ for display (one packed inverse FFT)
  physical() {
    const { N, wr, wi, tr, ti, ar, ai } = this;
    for (let q = 0; q < N; q++) { ar[q] = wr[q] - ti[q]; ai[q] = wi[q] + tr[q]; }
    this.fft2(ar, ai, 1);
    let E = 0, Z = 0;
    for (let q = 0; q < N; q++) {
      this.w[q] = ar[q]; this.th[q] = ai[q];
      Z += ar[q] * ar[q]; E += this.u[q] * this.u[q] + this.v[q] * this.v[q];
    }
    this.stats.E = 0.5 * E / N; this.stats.Z = 0.5 * Z / N;
  }

  randomize(E0 = 1.2, k0 = 6, th0 = 0.6, kt = 9) {
    const { N, neg, k2, ik2, wr, wi, tr, ti } = this;
    wr.fill(0); wi.fill(0); tr.fill(0); ti.fill(0);
    for (let q = 1; q < N; q++) {
      const p = neg[q]; if (p < q || !this.mask[q]) continue;
      const k = Math.sqrt(k2[q]);
      const a = k * k * Math.exp(-(k / k0) * (k / k0)), b = k * Math.exp(-(k / kt) * (k / kt));
      const g1 = gauss() * a, g2 = gauss() * a, h1 = gauss() * b, h2 = gauss() * b;
      wr[q] = g1; wi[q] = g2; tr[q] = h1; ti[q] = h2;
      if (p !== q) { wr[p] = g1; wi[p] = -g2; tr[p] = h1; ti[p] = -h2; } else { wi[q] = ti[q] = 0; }
    }
    let E = 0, T = 0;
    for (let q = 1; q < N; q++) { E += 0.5 * (wr[q] * wr[q] + wi[q] * wi[q]) * ik2[q]; T += tr[q] * tr[q] + ti[q] * ti[q]; }
    E /= N * N; T = Math.sqrt(T) / N;
    const sw = Math.sqrt(E0 / E), st = th0 / T;
    for (let q = 0; q < N; q++) { wr[q] *= sw; wi[q] *= sw; tr[q] *= st; ti[q] *= st; }
    this.havePrev = false; this.dt = 0.002; this.umax = 1;
    this.nonlinear(wr, wi, tr, ti, this.n1wr, this.n1wi, this.n1tr, this.n1ti, true);
    this.physical();
  }

  spectrum(nb) {
    const out = new Float64Array(nb), { N, wr, wi, ik2, k2 } = this;
    const s = 1 / (N * N);
    for (let q = 1; q < N; q++) {
      const k = Math.sqrt(k2[q]); const b = Math.round(k); if (b >= nb) continue;
      out[b] += 0.5 * (wr[q] * wr[q] + wi[q] * wi[q]) * ik2[q] * s;
    }
    return out;
  }
}

// ───────── worker loop ─────────
let sim = null, paused = false, speed = 2, view = 'absw', want = false;
let mouse = null, acc = 0, last = performance.now(), stepCount = 0, spsT = performance.now(), sps = 0;
let simRate = 0.15, simT0 = 0, rateT0 = performance.now(), frameNo = 0;
const chan = new MessageChannel();
chan.port1.onmessage = loop;
let scheduled = false;
function schedule(delay) {
  if (scheduled) return; scheduled = true;
  if (delay) setTimeout(() => { scheduled = false; loop(); }, delay);
  else chan.port2.postMessage(0);
}
function loop() {
  scheduled = false;
  if (!sim) return;
  const now = performance.now();
  if (!paused) {
    acc += (now - last) / 1000 * speed * 60;
    acc = Math.min(acc, speed * 4);
    const t0 = performance.now();
    while (acc >= 1 && performance.now() - t0 < 12) {
      applyMouse();
      sim.step(); acc -= 1; stepCount++;
    }
  }
  last = now;
  if (now - spsT > 500) {
    sps = stepCount * 1000 / (now - spsT); stepCount = 0; spsT = now;
    const r = (sim.t - simT0) / ((now - rateT0) / 1000);
    if (r > 0) simRate = 0.7 * simRate + 0.3 * r;
    simT0 = sim.t; rateT0 = now;
  }
  if (want) { send(); want = false; }
  schedule(!paused && acc >= 1 ? 0 : 4);
}
function applyMouse() {
  if (!mouse) { sim.mouse = null; return; }
  // pointer velocity arrives in domain units per *real* second → convert to sim time
  const urms = Math.sqrt(2 * Math.max(1e-6, sim.stats.E));
  const cap = Math.max(3, 3 * urms);
  let vx = mouse.vx / Math.max(0.02, simRate), vy = mouse.vy / Math.max(0.02, simRate);
  const v = Math.hypot(vx, vy); if (v > cap) { vx *= cap / v; vy *= cap / v; }
  sim.mouse = { x: mouse.x, y: mouse.y, vx, vy, R: mouse.R, tau: 0.03, push: mouse.push, heat: mouse.heat, calm: mouse.calm };
}
function send() {
  sim.physical();
  const N = sim.N, f = new Float32Array(N);
  let s2 = 0;
  if (view === 'absw') for (let q = 0; q < N; q++) { const x = Math.abs(sim.w[q]); f[q] = x; s2 += x * x; }
  else if (view === 'w') for (let q = 0; q < N; q++) { const x = sim.w[q]; f[q] = x; s2 += x * x; }
  else if (view === 'dye') for (let q = 0; q < N; q++) { const x = sim.th[q]; f[q] = x; s2 += x * x; }
  else for (let q = 0; q < N; q++) { const x = Math.hypot(sim.u[q], sim.v[q]); f[q] = x; s2 += x * x; }
  const msg = { type: 'frame', field: f, Nx: sim.Nx, Ny: sim.Ny, rms: Math.sqrt(s2 / N), t: sim.t, dt: sim.dt,
    E: sim.stats.E, Z: sim.stats.Z, sps, kc: sim.kc, ring: sim.ringM };
  const tr = [f.buffer];
  if (frameNo++ % 6 === 0) { const sp = Float32Array.from(sim.spectrum(Math.ceil(sim.kc) + 1)); msg.spec = sp; tr.push(sp.buffer); }
  postMessage(msg, tr);
}
onmessage = (e) => {
  const m = e.data;
  if (m.type === 'init') {
    sim = new TurbulenceSDE(m.Nx, m.Ny); Object.assign(sim.p, m.p); sim.buildRing();
    view = m.view; sim.dye = view === 'dye'; speed = m.speed; paused = !!m.paused;
    sim.randomize(); acc = 0; last = performance.now(); simT0 = 0; rateT0 = last; schedule(0);
  } else if (m.type === 'params') {
    const kfOld = sim.p.kf; Object.assign(sim.p, m.p); if (sim.p.kf !== kfOld) sim.buildRing();
  } else if (m.type === 'view') { view = m.view; if (view === 'dye') sim.dye = true; }
  else if (m.type === 'speed') speed = m.speed;
  else if (m.type === 'pause') { paused = m.paused; last = performance.now(); schedule(0); }
  else if (m.type === 'reset') sim.randomize();
  else if (m.type === 'step') { applyMouse(); sim.step(); }
  else if (m.type === 'mouse') mouse = m.mouse;
  else if (m.type === 'frame') { want = true; schedule(0); }
};
